"""Tests of the job API, the token rules and a worker that runs a job end to end (fake driver)."""

from __future__ import annotations

import json
import os
import stat
import sys
import threading
import tomllib
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest
import qjobs
import qserver
import qworker
import ucmd_queue as q

TOKEN = "s3cret-token"

FAKE_DRIVER = r'''#!{python}
"""Stand-in for tools/study/ucmd_study.py: run / status / stop."""
import json, os, sys, time
from pathlib import Path
cmd, study = sys.argv[1], Path(sys.argv[2])
if os.environ.get("FAKE_ARGV"):
    with open(os.environ["FAKE_ARGV"], "a") as fh:
        fh.write(" ".join(sys.argv[1:]) + "\n")
only = sys.argv[sys.argv.index("--only") + 1:] if "--only" in sys.argv else None
plan = ["a/T1", "b/T1"]
def write(rid, state):
    d = study / "runs" / rid; d.mkdir(parents=True, exist_ok=True)
    (d / "status.json").write_text(json.dumps({{"id": rid, "state": state}}))
if cmd == "run":
    (study / "driver.pid").write_text(str(os.getpid()))
    for rid in plan:
        if only is None or rid in only:
            if os.environ.get("FAKE_HANG"):
                write(rid, "running"); time.sleep(60)
            write(rid, "done" if not os.environ.get("FAKE_FAIL") else "failed")
    (study / "driver.pid").unlink()
elif cmd == "status":
    runs = []
    for rid in plan:
        f = study / "runs" / rid / "status.json"
        runs.append({{"id": rid, "state": json.loads(f.read_text())["state"] if f.exists() else "pending"}})
    if "--json" in sys.argv:
        print(json.dumps({{"runs": runs}}))
    else:
        (study / "index.json").write_text(json.dumps({{"runs": runs}}))
elif cmd == "stop":
    pass
'''


@pytest.fixture
def env(tmp_path: Path, monkeypatch):
    repo = tmp_path / "repo"
    (repo / "tools/study").mkdir(parents=True)
    drv = repo / "tools/study/ucmd_study.py"
    drv.write_text(
        FAKE_DRIVER.replace("{python}", sys.executable).replace("{{", "{").replace("}}", "}")
    )
    drv.chmod(drv.stat().st_mode | stat.S_IXUSR)
    studies = tmp_path / "studies"
    (studies / "2026-01-01_s").mkdir(parents=True)
    (studies / "2026-01-01_s/study.toml").write_text('[study]\nquestion = "q"\n')
    spool = qjobs.Spool(tmp_path / "queue")
    collector = q.Collector({"node": {"name": "test", "studies_dir": str(studies)}})
    registry = qserver.Registry()
    cache = q.Cache(collector, [], 1000.0, spool, registry)
    cache.refresh()
    server = ThreadingHTTPServer(
        ("127.0.0.1", 0), qserver.make_handler(cache, b"<html></html>", spool, registry, TOKEN)
    )
    threading.Thread(target=server.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{server.server_address[1]}"
    yield {"repo": repo, "studies": studies, "spool": spool, "url": url, "cache": cache,
           "registry": registry, "tmp": tmp_path}  # fmt: skip
    server.shutdown()


def call(url, path, body=None, token=TOKEN, ctype="application/json", method=None):
    headers = {"Content-Type": ctype}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(url + path, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=5) as r:
            return r.status, json.load(r)
    except urllib.error.HTTPError as exc:
        return exc.code, json.load(exc)


def test_get_needs_no_token_from_this_machine_and_state_has_jobs(env) -> None:
    code, doc = call(env["url"], "/api/state", token=None)
    assert code == 200 and doc["node"] == "test" and doc["jobs"] == [] and doc["workers"] == []


@pytest.mark.parametrize(
    "token, ctype, code",
    [(None, "application/json", 401), ("wrong", "application/json", 401),
     (TOKEN, "text/plain", 415)],
)  # fmt: skip
def test_post_needs_the_token_and_json(env, token, ctype, code) -> None:
    got, _ = call(env["url"], "/api/jobs", {"kind": "study"}, token=token, ctype=ctype)
    assert got == code


def test_no_configured_token_refuses_every_post(tmp_path: Path) -> None:
    cache = q.Cache(q.Collector({"node": {"studies_dir": str(tmp_path)}}), [], 1000.0)
    cache.refresh()
    server = ThreadingHTTPServer(
        ("127.0.0.1", 0), qserver.make_handler(cache, b"x", None, qserver.Registry(), None)
    )
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        url = f"http://127.0.0.1:{server.server_address[1]}"
        assert call(url, "/api/jobs", {}, token="anything")[0] == 503
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(
                urllib.request.Request(url + "/api/jobs", method="DELETE"), timeout=5
            )
        assert exc.value.code == 405
    finally:
        server.shutdown()


def test_submit_claim_heartbeat_cancel_finish_over_http(env) -> None:
    url = env["url"]
    code, job = call(url, "/api/jobs", {"kind": "study", "needs": "cpu", "study": "2026-01-01_s"})
    assert code == 200 and job["state"] == "queued"
    worker = {"name": "w1", "provides": ["cpu"]}
    code, claim = call(url, "/api/claim", {"worker": worker})
    assert claim["job"]["id"] == job["id"]
    assert call(url, f"/api/jobs/{job['id']}/heartbeat", {"worker": worker})[1]["cancel"] is False
    call(url, f"/api/jobs/{job['id']}/cancel", {})
    assert call(url, f"/api/jobs/{job['id']}/heartbeat", {"worker": worker})[1]["cancel"] is True
    other = {"name": "w2", "provides": ["cpu"]}
    code, err = call(url, f"/api/jobs/{job['id']}/finish", {"worker": other, "state": "done"})
    assert code == 409 and "not held" in err["error"]
    code, done = call(
        url, f"/api/jobs/{job['id']}/finish", {"worker": worker, "state": "cancelled"}
    )
    assert done["state"] == "cancelled"
    env["cache"].refresh()
    snap = env["cache"].snapshot()
    assert [w["name"] for w in snap["workers"]] == ["w1", "w2"] and snap["workers"][0]["online"]


def test_a_bad_submission_is_a_409_not_a_crash(env) -> None:
    code, err = call(env["url"], "/api/jobs", {"kind": "shell", "needs": "cpu"})
    assert code == 409 and "kind" in err["error"]


def test_docs_are_served_with_the_server_address(env) -> None:
    (qserver.DOCS).mkdir(exist_ok=True)
    req = urllib.request.Request(env["url"] + "/docs/connect.md")
    with urllib.request.urlopen(req, timeout=5) as r:
        text = r.read().decode()
    assert "{{" not in text and "http://" in text


def make_worker(env, **cfg):
    cfg = {"name": "w1", "provides": ["cpu"], "nice": 0, **cfg}
    api = qworker.Api(env["url"], TOKEN)
    return qworker.Worker(
        cfg, api, env["repo"], env["studies"], env["tmp"] / "logs",
        guard=lambda: None, paused=lambda: None, progress=q.study_progress,
        log=lambda m: None,
    )  # fmt: skip


def test_worker_runs_a_study_job_and_reports_done(env, monkeypatch) -> None:
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    qjobs_job = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s", runs=["a/T1"])
    worker = make_worker(env)
    assert worker.step() is True
    job = env["spool"].get(qjobs_job["id"])
    assert job["state"] == "done", job
    assert not (env["studies"] / "2026-01-01_s/runs/b/T1").exists()  # only the named run ran
    assert worker.step() is False  # nothing left


def test_a_worker_that_does_not_write_the_index(env, monkeypatch) -> None:
    """write_index = false: the driver gets --no-index and the states come from status --json."""
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    argv = env["tmp"] / "argv.log"
    monkeypatch.setenv("FAKE_ARGV", str(argv))
    j = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s", runs=["a/T1"])
    assert make_worker(env, write_index=False).step() is True
    assert env["spool"].get(j["id"])["state"] == "done"
    assert not (env["studies"] / "2026-01-01_s/index.json").exists()
    run, status = argv.read_text().splitlines()
    assert run.startswith("run ") and run.endswith("--no-index")
    assert status.startswith("status ") and status.endswith("--json")


def test_worker_reports_failure_when_a_run_is_not_done(env, monkeypatch) -> None:
    monkeypatch.setenv("FAKE_FAIL", "1")
    j = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s")
    make_worker(env).step()
    job = env["spool"].get(j["id"])
    assert job["state"] == "failed" and "not done" in job["note"]


def test_worker_refuses_command_jobs_unless_allowed(env) -> None:
    j = env["spool"].submit(kind="command", needs="cpu", argv=[sys.executable, "-c", "pass"])
    assert make_worker(env).step() is False  # the server never hands it over
    assert env["spool"].get(j["id"])["state"] == "queued"
    worker = make_worker(env, allow_command=True)
    assert worker.step() is True
    assert env["spool"].get(j["id"])["state"] == "done"


def test_a_failing_command_is_failed_with_its_exit_code(env) -> None:
    j = env["spool"].submit(
        kind="command", needs="cpu", argv=[sys.executable, "-c", "raise SystemExit(3)"]
    )
    make_worker(env, allow_command=True).step()
    job = env["spool"].get(j["id"])
    assert job["state"] == "failed" and job["exit"] == 3


def test_a_busy_guard_keeps_the_worker_from_taking_a_job(env) -> None:
    j = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s")
    worker = make_worker(env)
    worker.guard = lambda: "2 containers of ucmd-openmm are running"
    assert worker.step() is False
    assert env["spool"].get(j["id"])["state"] == "queued"
    env["cache"].refresh()
    (w,) = env["cache"].snapshot()["workers"]
    assert w["info"]["waiting"].startswith("2 containers")


def test_cancel_stops_a_running_job_and_it_is_reported_cancelled(env, monkeypatch) -> None:
    monkeypatch.setenv("FAKE_HANG", "1")
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    j = env["spool"].submit(kind="command", needs="cpu",
                            argv=[sys.executable, "-c", "import time; time.sleep(30)"])  # fmt: skip
    worker = make_worker(env, allow_command=True)

    def cancel_soon():
        import time

        for _ in range(100):
            if env["spool"].get(j["id"])["state"] == "running":
                env["spool"].cancel(j["id"])
                return
            time.sleep(0.1)

    threading.Thread(target=cancel_soon, daemon=True).start()
    worker.step()
    assert env["spool"].get(j["id"])["state"] == "cancelled"


def test_a_running_run_with_a_worker_driver_is_not_an_orphan(env) -> None:
    study = env["studies"] / "2026-01-01_s"
    d = study / "runs/a/T1"
    d.mkdir(parents=True)
    (d / "status.json").write_text(json.dumps({"id": "a/T1", "state": "running"}))
    (d / "run.toml").write_text("[run]\nsteps = 100\n")
    env["cache"].refresh()
    (run,) = env["cache"].snapshot()["running"]
    assert run["orphan"] is True
    job = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s")
    env["spool"].claim({"name": "far", "provides": ["cpu"]})
    env["cache"].refresh()
    (run,) = env["cache"].snapshot()["running"]
    assert run["orphan"] is False and run["worker"] == "far"
    assert job["id"]


def test_the_cli_submits_lists_and_cancels_in_the_local_spool(env, capsys, tmp_path) -> None:
    cfg = tmp_path / "queue.toml"
    cfg.write_text(f'[server]\nspool = "{env["spool"].root}"\n')
    base = ["--config", str(cfg)]
    assert q.main(base + ["submit", "study", "2026-01-01_s", "--needs", "cpu", "--first",
                          "--runs", "a/T1", "--as", "agent-x"]) == 0  # fmt: skip
    (job,) = env["spool"].jobs()
    assert job["submitted_by"] == "agent-x" and job["runs"] == ["a/T1"]
    assert q.main(base + ["jobs"]) == 0 and job["id"] in capsys.readouterr().out
    assert q.main(base + ["priority", job["id"], "7"]) == 0
    assert q.main(base + ["cancel", job["id"]]) == 0
    assert q.main(base + ["cancel", job["id"]]) == 1  # already cancelled: refused, not a traceback
    assert "already" in capsys.readouterr().err


def test_serve_refuses_to_listen_on_the_lan_without_a_token(tmp_path, capsys) -> None:
    cfg = tmp_path / "queue.toml"
    cfg.write_text(f'[server]\nspool = "{tmp_path / "queue"}"\n')
    os.environ.pop("UCMD_QUEUE_TOKEN", None)
    assert q.main(["--config", str(cfg), "serve", "--bind", "0.0.0.0", "--port", "0"]) == 2
    assert "token" in capsys.readouterr().err


def _alive(pid: int) -> bool:
    try:
        state = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0]
    except OSError:
        return False
    return state != "Z"


def test_cancelling_a_command_also_stops_what_the_command_started(env, monkeypatch) -> None:
    """A command job is often a script that starts the study driver or a container: stopping only
    the script would leave those running while the queue says the resource is free."""
    import time

    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    pidfile = env["tmp"] / "grandchild.pid"
    code = (
        "import subprocess, sys, time, pathlib;"
        "p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)']);"
        f"pathlib.Path({str(pidfile)!r}).write_text(str(p.pid));"
        "time.sleep(60)"
    )
    j = env["spool"].submit(kind="command", needs="cpu", argv=[sys.executable, "-c", code])
    worker = make_worker(env, allow_command=True)

    def cancel_when_started():
        for _ in range(200):
            if pidfile.exists() and pidfile.read_text():
                env["spool"].cancel(j["id"])
                return
            time.sleep(0.05)

    threading.Thread(target=cancel_when_started, daemon=True).start()
    worker.step()
    pid = int(pidfile.read_text())
    for _ in range(100):
        if not _alive(pid):
            break
        time.sleep(0.05)
    alive = _alive(pid)
    if alive:
        os.kill(pid, 9)
    assert not alive, "the grandchild survived the cancel"
    assert env["spool"].get(j["id"])["state"] == "cancelled"


def test_the_worker_leaves_the_study_lock_to_the_driver(env) -> None:
    """A live driver.pid may belong to a driver started outside the queue; the driver itself
    removes stale locks, so the worker never deletes one."""
    lock = env["studies"] / "2026-01-01_s/driver.pid"
    lock.write_text(f"{os.getpid()}\n")
    job = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s")
    make_worker(env).study_command(job)
    assert lock.exists()


# A stand-in for the study driver: logs the SIGTERMs it gets, writes a stop checkpoint and has a child
# of its own, like the engine. As the real driver, it takes signals less than a second apart as one
# request (SAME_REQUEST_S in tools/study/ucmd_study.py) and gives up its checkpoint at a later one.
COUNTER = """
import os, signal, subprocess, sys, time
from pathlib import Path
log, name = Path(sys.argv[1]), sys.argv[2]
got = []
def on_term(*_):
    got.append(time.monotonic())
    with log.open("a") as fh:
        fh.write(name + "\\n")
    if got[-1] - got[0] >= 1.0:
        os._exit(1)
signal.signal(signal.SIGTERM, on_term)
child = None
if name == "driver":
    child = subprocess.Popen([sys.executable, __file__, str(log), "engine"])
(log.parent / (name + ".pid")).write_text(str(os.getpid()))
t0 = time.time()
while time.time() - t0 < 30 and not got:
    time.sleep(0.05)
time.sleep(1.5)  # "writing the stop checkpoint": a second signal would arrive in here
(log.parent / (name + ".checkpoint")).write_text("complete")
if child is not None:
    child.send_signal(signal.SIGKILL)
    child.wait()
"""


@pytest.mark.parametrize(
    "script",
    [
        # a wrapper that forwards the signal and waits, like SC-3's run_cpu.sh
        '"$PY" "$C" "$LOG" driver & p=$!; trap \'kill -TERM $p\' TERM; wait $p; wait $p',
        # a wrapper without a trap: it dies, its driver is left behind
        '"$PY" "$C" "$LOG" driver; true',
        # exec: the driver itself is the job
        'exec "$PY" "$C" "$LOG" driver',
        # the driver under coreutils timeout, which moves itself and the driver into a process
        # group of their own (SC-2 run.sh, 2026-12-08: the engine ran on after the stop)
        'timeout 300 "$PY" "$C" "$LOG" driver; true',
    ],
    ids=["forwarding-wrapper", "plain-wrapper", "exec", "timeout-wrapper"],
)
def test_a_stop_reaches_the_driver_exactly_once_and_never_its_engine(
    env, monkeypatch, script
) -> None:
    import time

    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    counter = env["tmp"] / "counter.py"
    counter.write_text(COUNTER)
    log = env["tmp"] / "signals.log"
    line = f'PY="{sys.executable}"; C="{counter}"; LOG="{log}"; {script}'
    j = env["spool"].submit(kind="command", needs="cpu", argv=["bash", "-c", line])
    worker = make_worker(env, allow_command=True)

    def cancel_when_started():
        for _ in range(200):
            if (env["tmp"] / "engine.pid").exists() and (env["tmp"] / "driver.pid").exists():
                time.sleep(0.2)
                env["spool"].cancel(j["id"])
                return
            time.sleep(0.05)

    threading.Thread(target=cancel_when_started, daemon=True).start()
    worker.step()
    for name in ("driver", "engine"):
        pid = int((env["tmp"] / f"{name}.pid").read_text())
        assert not _alive(pid), f"{name} survived"
    assert (env["tmp"] / "driver.checkpoint").exists(), "stopped before its checkpoint was written"
    got = log.read_text().split()
    if script.startswith("timeout"):
        # timeout passes a signal it gets on to its child and then to its whole group, engine
        # included: the same as when its own limit runs out. The worker signals only timeout, but
        # the driver can see one signal or two, so the clean stop above counts, not their number
        # (author's decision of 2026-12-27, UnitcellMD#157).
        assert "driver" in got and got.count("engine") <= 1, got
    else:
        assert got == ["driver"]
    assert env["spool"].get(j["id"])["state"] == "cancelled"


@pytest.mark.parametrize("answered", ["/api/claim", "/api/workers/hello"])
def test_a_worker_stopped_while_it_claims_gives_the_job_back(env, monkeypatch, answered) -> None:
    """SIGTERM while the server answers: the job used to start, never heard of the stop and was
    killed after STOP_WAIT_S (UnitcellMD#156)."""
    started = env["tmp"] / "started"
    j = env["spool"].submit(kind="command", needs="cpu", argv=["touch", str(started)])
    worker = make_worker(env, allow_command=True)
    post = worker.api.post

    def stopped_meanwhile(path, body):
        answer = post(path, body)
        if path == answered:
            worker.request_stop()
        return answer

    monkeypatch.setattr(worker.api, "post", stopped_meanwhile)
    worker.step()
    assert not started.exists()
    job = env["spool"].get(j["id"])
    assert (job["state"], job["claimed_by"]) == ("queued", None)


def test_a_worker_stopped_while_the_job_starts_passes_the_stop_on(env, monkeypatch) -> None:
    """The signal can also come between the start of the process and its registration."""
    line = "trap 'exit 0' TERM; while :; do sleep 0.05; done"
    j = env["spool"].submit(kind="command", needs="cpu", argv=["bash", "-c", line])
    worker = make_worker(env, allow_command=True)
    popen = qworker.subprocess.Popen

    def start_then_signal(*args, **kwargs):
        child = popen(*args, **kwargs)
        worker.request_stop()  # worker.child is not set yet
        return child

    monkeypatch.setattr(qworker.subprocess, "Popen", start_then_signal)
    monkeypatch.setattr(qworker, "STOP_WAIT_S", 20.0)
    messages = []
    worker.log = messages.append
    worker.step()
    assert not any("killing" in m for m in messages), messages
    assert env["spool"].get(j["id"])["state"] == "queued"


def test_heartbeats_go_on_while_a_stopped_job_ends(env, monkeypatch) -> None:
    """A job may take longer to stop than the server waits for a heartbeat (UnitcellMD#156)."""
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.2)
    line = "trap 'sleep 2; exit 0' TERM; while :; do sleep 0.05; done"
    j = env["spool"].submit(kind="command", needs="cpu", argv=["bash", "-c", line])
    worker = make_worker(env, allow_command=True)
    post, beats = worker.api.post, []

    def counted(path, body):
        if path.endswith("/heartbeat") and worker.stopping:
            beats.append(path)
        return post(path, body)

    monkeypatch.setattr(worker.api, "post", counted)
    _when_running(env, j["id"], lambda: env["spool"].cancel(j["id"]))
    worker.step()
    assert len(beats) >= 4
    assert env["spool"].get(j["id"])["state"] == "cancelled"


def test_a_stop_leaves_processes_of_another_session_alone(env, monkeypatch) -> None:
    """A job may leave a daemon in a session of its own on purpose, like the container reaper of
    ucmd-openmm-docker.sh: it is not part of the job, and the stop neither signals nor waits for it."""
    import time

    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    pidfile = env["tmp"] / "daemon.pid"
    line = f'setsid sleep 30 < /dev/null > /dev/null 2>&1 & echo $! > "{pidfile}"; sleep 60'
    j = env["spool"].submit(kind="command", needs="cpu", argv=["bash", "-c", line])
    worker = make_worker(env, allow_command=True)

    def cancel_when_started():
        for _ in range(200):
            if pidfile.exists() and pidfile.read_text().strip():
                time.sleep(0.2)
                env["spool"].cancel(j["id"])
                return
            time.sleep(0.05)

    threading.Thread(target=cancel_when_started, daemon=True).start()
    t0 = time.time()
    worker.step()
    pid = int(pidfile.read_text())
    alive = _alive(pid)
    if alive:
        os.kill(pid, 9)
    assert alive, "the stop reached a process of another session"
    assert time.time() - t0 < 20, "the stop waited for a process of another session"
    assert env["spool"].get(j["id"])["state"] == "cancelled"


# --- stop / continue / free the computer, end to end ------------------------------------------


def test_stop_continue_and_worker_control_over_http(env) -> None:
    url = env["url"]
    job = call(url, "/api/jobs", {"kind": "study", "needs": "cpu", "study": "2026-01-01_s"})[1]
    assert call(url, f"/api/jobs/{job['id']}/hold", {})[1]["held"] is True
    worker = {"name": "pc", "provides": ["cpu"], "info": {"cores": 12}}
    assert call(url, "/api/claim", {"worker": worker})[1]["job"] is None
    call(url, f"/api/jobs/{job['id']}/resume", {})
    got = call(url, "/api/workers/pc/control", {"paused": True, "threads": 6})[1]
    assert got == {"paused": True, "threads": 6}
    claim = call(url, "/api/claim", {"worker": worker})[1]
    assert claim["job"] is None and claim["control"] == {"paused": True, "threads": 6}
    assert call(url, "/api/workers/hello", {"worker": worker})[1]["control"]["paused"] is True
    env["cache"].refresh()
    (w,) = env["cache"].snapshot()["workers"]
    assert w["control"] == {"paused": True, "threads": 6}
    assert call(url, "/api/workers/pc/control", {"paused": True}, token=None)[0] == 401


def _later(fn) -> None:
    threading.Thread(target=fn, daemon=True).start()


def _when_running(env, job_id: str, action) -> None:
    import time

    def wait():
        for _ in range(200):
            if env["spool"].get(job_id)["state"] == "running":
                action()
                return
            time.sleep(0.05)

    _later(wait)


SLEEP = [sys.executable, "-c", "import time; time.sleep(30)"]


def test_stop_releases_a_running_job_and_it_waits_for_continue(env, monkeypatch) -> None:
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    j = env["spool"].submit(kind="command", needs="cpu", argv=SLEEP)
    worker = make_worker(env, allow_command=True)
    _when_running(env, j["id"], lambda: env["spool"].hold(j["id"]))
    worker.step()
    job = env["spool"].get(j["id"])
    assert job["state"] == "queued" and job["held"] is True, job
    assert worker.step() is False


def test_freeing_the_computer_stops_the_job_and_takes_no_new_one(env, monkeypatch) -> None:
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    j = env["spool"].submit(kind="command", needs="gpu-x", argv=SLEEP)
    worker = make_worker(env, allow_command=True, provides=["gpu-x"])
    _when_running(env, j["id"], lambda: env["spool"].set_control("w1", paused=True))
    worker.step()
    job = env["spool"].get(j["id"])
    assert job["state"] == "queued" and job["held"] is False and "freed" in job["note"], job
    assert worker.step() is False  # still paused


# A CPU command job counts to 40 in 0.1 s steps; frozen, its count must stand still.
def _counter(path) -> list[str]:
    code = (
        "import pathlib, time;"
        f"p = pathlib.Path({str(path)!r});"
        "[(p.write_text(str(i)), time.sleep(0.1)) for i in range(40)]"
    )
    return [sys.executable, "-c", code]


def _wait(cond, seconds: float = 15.0) -> bool:
    import time

    end = time.time() + seconds
    while time.time() < end:
        if cond():
            return True
        time.sleep(0.05)
    return False


def test_freeing_the_computer_freezes_a_cpu_command_and_unpausing_continues_it(env, monkeypatch) -> None:
    import time

    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    count = env["tmp"] / "count.txt"
    j = env["spool"].submit(kind="command", needs="cpu", argv=_counter(count))
    worker = make_worker(env, allow_command=True)
    monkeypatch.setattr(worker, "job_containers", lambda jid: [])
    seen = {}

    def scenario():
        assert _wait(lambda: count.exists() and count.read_text() not in ("", "0"))
        env["spool"].set_control("w1", paused=True)
        assert _wait(lambda: (env["spool"].get(j["id"]).get("progress") or {}).get("frozen"))
        first = count.read_text()
        time.sleep(0.8)
        seen["frozen"] = (first, count.read_text())
        seen["state"] = env["spool"].get(j["id"])["state"]
        env["spool"].set_control("w1", paused=False)

    _later(scenario)
    assert worker.step() is True
    job = env["spool"].get(j["id"])
    assert seen["frozen"][0] == seen["frozen"][1], seen  # nothing moved while frozen
    assert seen["state"] == "running"  # frozen, not released: it keeps its place
    assert job["state"] == "done" and count.read_text() == "39", job  # and it finished
    assert not job["progress"].get("frozen")


def test_a_frozen_job_can_still_be_cancelled(env, monkeypatch) -> None:
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    j = env["spool"].submit(kind="command", needs="cpu", argv=SLEEP)
    worker = make_worker(env, allow_command=True)
    monkeypatch.setattr(worker, "job_containers", lambda jid: [])

    def scenario():
        assert _wait(lambda: env["spool"].get(j["id"])["state"] == "running")
        env["spool"].set_control("w1", paused=True)
        assert _wait(lambda: (env["spool"].get(j["id"]).get("progress") or {}).get("frozen"))
        env["spool"].cancel(j["id"])

    _later(scenario)
    worker.step()
    assert env["spool"].get(j["id"])["state"] == "cancelled"


def test_a_tag_can_ask_for_stop_instead_of_freeze(env, monkeypatch) -> None:
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    j = env["spool"].submit(kind="command", needs="cpu", argv=SLEEP)
    worker = make_worker(env, allow_command=True, tags={"cpu": {"on_pause": "stop"}})
    _when_running(env, j["id"], lambda: env["spool"].set_control("w1", paused=True))
    worker.step()
    job = env["spool"].get(j["id"])
    assert job["state"] == "queued" and "freed" in job["note"], job


def test_a_changed_thread_count_restarts_the_job_with_the_new_one(env, monkeypatch) -> None:
    monkeypatch.setattr(qworker, "HEARTBEAT_S", 0.0)
    out = env["tmp"] / "profile-seen.txt"
    code = (
        "import os, pathlib, time;"
        f"p = pathlib.Path({str(out)!r});"
        "t = open(os.environ['UCMD_MACHINE_PROFILE']).read();"
        "first = not p.exists(); p.open('a').write(t + '---\\n');"
        "time.sleep(30 if first else 0)"
    )
    base = env["tmp"] / "machine.toml"
    base.write_text('threads = 8\n[executables]\nucmd = "/x/ucmd"\n')
    j = env["spool"].submit(kind="command", needs="cpu", argv=[sys.executable, "-c", code])
    worker = make_worker(env, allow_command=True, threads=3, tags={"cpu": {"profile": str(base)}})
    _when_running(env, j["id"], lambda: env["spool"].set_control("w1", threads=6))
    worker.step()
    assert env["spool"].get(j["id"])["state"] == "queued"  # released to start again
    assert worker.step() is True
    assert env["spool"].get(j["id"])["state"] == "done"
    first, second = out.read_text().split("---\n")[:2]
    assert tomllib.loads(first)["threads"] == 3 and tomllib.loads(second)["threads"] == 6
    assert tomllib.loads(second)["executables"]["ucmd"] == "/x/ucmd"  # the rest is kept


@pytest.mark.parametrize(
    "text",
    ["threads = 8\n[a]\nthreads = 1\n", "# c\n[a]\nthreads = 1\n", "scratch = 'x'\n"],
)
def test_profile_with_threads_sets_only_the_top_level_key(text) -> None:
    new = qworker.with_threads(text, 4)
    doc = tomllib.loads(new)
    assert doc["threads"] == 4
    old = tomllib.loads(text)
    old.pop("threads", None)
    doc.pop("threads")
    assert doc == old


def test_the_cli_stops_continues_and_controls_a_worker(env, capsys, tmp_path) -> None:
    cfg = tmp_path / "queue.toml"
    cfg.write_text(f'[server]\nspool = "{env["spool"].root}"\n')
    base = ["--config", str(cfg)]
    j = env["spool"].submit(kind="study", needs="cpu", study="2026-01-01_s")
    assert q.main(base + ["stop", j["id"]]) == 0
    assert env["spool"].get(j["id"])["held"] is True
    assert "stopped" in capsys.readouterr().out
    assert q.main(base + ["continue", j["id"]]) == 0
    assert env["spool"].get(j["id"])["held"] is False
    assert q.main(base + ["worker", "pc", "--free", "--threads", "6"]) == 0
    assert env["spool"].control("pc") == {"paused": True, "threads": 6}
    assert q.main(base + ["worker", "pc", "--use"]) == 0
    assert env["spool"].control("pc") == {"paused": False, "threads": 6}


def test_a_command_job_cannot_be_submitted_over_http_even_with_the_token(env) -> None:
    """Command jobs are argv lists that this machine's workers run: whoever could post one could
    run anything here. The token is also held by other computers, so only the local spool (the CLI
    on the server) takes them."""
    code, err = call(
        env["url"], "/api/jobs", {"kind": "command", "needs": "cpu", "argv": ["echo", "x"]}
    )
    assert code == 409 and "command" in err["error"]
    assert env["spool"].jobs() == []


def test_a_second_process_for_the_same_worker_name_is_refused(tmp_path, capsys) -> None:
    """Two processes serving one [[worker]] would both claim jobs under one name: on the GPU
    worker that is two jobs on one GPU. A bare `work` serves the first [[worker]], so it must
    collide with `work --worker <that name>` (a systemd unit and a copy started by hand)."""
    cfg = tmp_path / "queue.toml"
    cfg.write_text(
        f'[server]\nspool = "{tmp_path / "queue"}"\ntoken = "t"\n'
        '[[worker]]\nname = "gpu"\n[[worker]]\nname = "cpu"\n'
    )
    held = q.hold_worker_lock(tmp_path / "queue", "gpu")
    assert held is not None
    # the bare form resolves to the first entry, "gpu", and is refused before it serves
    assert q.main(["--config", str(cfg), "work"]) == 3
    assert "gpu" in capsys.readouterr().err
    assert q.main(["--config", str(cfg), "work", "--worker", "gpu"]) == 3
    # another name is another lock
    other = q.hold_worker_lock(tmp_path / "queue", "cpu")
    assert other is not None
    held.close()
    again = q.hold_worker_lock(tmp_path / "queue", "gpu")
    assert again is not None
    again.close()
    other.close()
