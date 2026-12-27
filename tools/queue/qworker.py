"""The worker (client) of the queue: takes jobs from a server, runs them with local tools.

    ucmd_queue.py work [--worker NAME] [--config FILE]

A worker with `write_index = false` writes only a study's `runs/`, `systems/` and `logs/` (the
study driver's `--no-index`) and reads run states without writing the index: for a studies folder
that is shared with it read-only apart from those folders. The server machine rebuilds the index.

One job at a time. The worker asks the server for the best job it can do; it never receives a
command to execute, only data: a `study` job runs this clone's `tools/study/ucmd_study.py` on a
study folder (`--only` the named runs), a `command` job (only if this worker is set to allow it)
runs an argv list in the repo. Machine settings (engine, machine profile per resource tag, the
studies folder, what pauses the GPU) come from the worker's own config, never from the job.

The studies folder must be the server's: on the server machine itself it is `studies/`; on another
computer mount the server's folder (docs: Connect a computer). Results then land in place.
"""

from __future__ import annotations

import json
import os
import re
import signal
import subprocess
import sys
import time
import urllib.error
import urllib.request
from collections.abc import Callable
from pathlib import Path

POLL_S = 15.0
HEARTBEAT_S = 15.0
STOP_WAIT_S = 180.0
DOCKER_TIMEOUT_S = 60.0


class ServerError(RuntimeError):
    """The server answered with an error (code, message) or did not answer."""

    def __init__(self, code: int, message: str) -> None:
        super().__init__(f"server {code}: {message}")
        self.code = code


class Api:
    def __init__(self, url: str, token: str, timeout: float = 20.0) -> None:
        self.url, self.token, self.timeout = url.rstrip("/"), token, timeout

    def get(self, path: str) -> dict:
        return self._call(urllib.request.Request(self.url + path, headers=self._headers()))

    def _headers(self) -> dict:
        return {"Content-Type": "application/json", "Authorization": f"Bearer {self.token}"}

    def post(self, path: str, body: dict) -> dict:
        req = urllib.request.Request(
            self.url + path, data=json.dumps(body).encode(), method="POST", headers=self._headers()
        )
        return self._call(req)

    def _call(self, req: urllib.request.Request) -> dict:
        try:
            with urllib.request.urlopen(req, timeout=self.timeout) as r:
                return json.load(r)
        except urllib.error.HTTPError as exc:
            try:
                message = json.load(exc).get("error", "")
            except ValueError:
                message = exc.reason
            raise ServerError(exc.code, str(message)) from None
        except (OSError, ValueError) as exc:
            raise ServerError(0, f"no answer from {self.url}: {exc}") from None


def session_members(sid: int) -> dict[int, tuple[int, int]]:
    """Living processes of a session: pid -> (parent pid, process group). The worker starts each
    job in a session of its own, so this is everything the job started, also what moved to a
    process group of its own (coreutils `timeout` does) and what lost its parent. A process that
    started a new session (`setsid`, like the container reaper) has left the job on purpose."""
    members: dict[int, tuple[int, int]] = {}
    for stat in Path("/proc").glob("[0-9]*/stat"):
        try:
            fields = stat.read_text().rsplit(")", 1)[1].split()
        except OSError:
            continue
        if fields[0] != "Z" and int(fields[3]) == sid:
            members[int(stat.parent.name)] = (int(fields[1]), int(fields[2]))
    return members


def session_roots(sid: int) -> list[int]:
    """The top process of each process group in the session: members whose parent is not in
    their own group. The process the job started as, and any group it left behind or split off."""
    members = session_members(sid)
    return sorted(
        pid
        for pid, (parent, pgid) in members.items()
        if parent not in members or members[parent][1] != pgid
    )


def signal_session(sid: int, sig: int) -> bool:
    """Send `sig` (0: only probe) to every process group of a session; False if it is empty."""
    groups = {pgid for _, pgid in session_members(sid).values()}
    for pgid in groups:
        try:
            os.killpg(pgid, sig)
        except ProcessLookupError:
            pass
    return bool(groups)


def with_threads(profile: str, threads: int) -> str:
    """A machine profile (TOML text) with its top-level `threads` set; the rest unchanged."""
    lines = profile.splitlines()
    first_table = next((i for i, ln in enumerate(lines) if ln.lstrip().startswith("[")), len(lines))
    top = [ln for ln in lines[:first_table] if not re.match(r"\s*threads\s*=", ln)]
    return "\n".join([f"threads = {threads}", *top, *lines[first_table:]]) + "\n"


class Worker:
    def __init__(
        self,
        cfg: dict,
        api: Api,
        repo: Path,
        studies_dir: Path,
        spool_logs: Path,
        guard: Callable[[], str | None],
        paused: Callable[[], str | None],
        progress: Callable[[Path], dict | None],
        log: Callable[[str], None] = print,
    ) -> None:
        self.cfg, self.api, self.repo, self.studies_dir = cfg, api, repo, studies_dir
        self.logs = spool_logs
        self.guard, self.paused, self.progress, self.log = guard, paused, progress, log
        self.name = cfg["name"]
        self.stop_requested = False
        self.stopping = False
        self.signalled: set[int] = set()
        self.child: subprocess.Popen | None = None
        self.study_in_progress: Path | None = None
        self.control: dict = {"paused": False, "threads": None}
        self.job_threads: int | None = None
        self.frozen: dict | None = None  # while a paused job is frozen: why, since, its id

    def freezes(self, job: dict) -> bool:
        """On a pause, is this job frozen in place (True) or stopped and released (False)?

        A frozen job is suspended where it is: SIGSTOP to every process of its session and `docker pause` for
        the containers labelled with its id (tools/qm/run_psi4.sh). The CPU is free at once, its
        memory stays in use, and on unpause it continues without losing anything. That is the way
        for work that has no checkpoint (a Psi4 calculation). Default: command jobs on a CPU tag.
        Study jobs and GPU tags are stopped as before: the engine writes a checkpoint, and a
        suspended GPU job would still hold the device memory. A tag can choose with
        `on_pause = "freeze"` or `"stop"` in the worker config."""
        mode = self.tag_settings(job["needs"]).get("on_pause")
        if mode in ("freeze", "stop"):
            return mode == "freeze" and job["kind"] == "command"
        return job["kind"] == "command" and job["needs"].startswith("cpu")

    def job_containers(self, jid: str) -> list[str]:
        """Containers (running or paused) that a job started with the label ucmd.queue.job."""
        try:
            r = subprocess.run(
                ["docker", "ps", "-q", "--filter", f"label=ucmd.queue.job={jid}"],
                capture_output=True, text=True, timeout=DOCKER_TIMEOUT_S, check=False,
            )  # fmt: skip
        except (OSError, subprocess.TimeoutExpired):
            return []
        return r.stdout.split() if r.returncode == 0 else []

    def docker(self, verb: str, ids: list[str]) -> None:
        if not ids:
            return
        try:
            subprocess.run(
                ["docker", verb, *ids], capture_output=True, timeout=DOCKER_TIMEOUT_S, check=False
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            self.log(f"worker {self.name}: docker {verb} failed: {exc}")

    def freeze(self, jid: str, why: str) -> None:
        """Suspend the running job: first its processes (so that it starts nothing new), then
        its containers."""
        if self.child is None or self.child.poll() is not None or self.frozen:
            return
        signal_session(self.child.pid, signal.SIGSTOP)
        ids = self.job_containers(jid)
        self.docker("pause", ids)
        since = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        self.frozen = {"frozen": why, "since": since, "containers": len(ids), "job": jid}
        self.log(f"worker {self.name}: froze {jid} ({why}; {len(ids)} container(s))")

    def thaw(self) -> None:
        """Let a frozen job go on: its containers first, then its processes."""
        if not self.frozen:
            return
        jid = self.frozen["job"]
        self.docker("unpause", self.job_containers(jid))
        if self.child is not None:
            signal_session(self.child.pid, signal.SIGCONT)
        self.frozen = None
        self.log(f"worker {self.name}: thawed {jid}")

    def threads(self) -> int | None:
        """CPU threads for the next job: the dashboard's choice, else this config's, else None
        (what the machine profile says)."""
        return self.control.get("threads") or self.cfg.get("threads")

    # -- identity ----------------------------------------------------------------------------
    def identity(self) -> dict:
        load = os.getloadavg()[0]
        return {
            "name": self.name,
            "provides": list(self.cfg.get("provides", [])),
            "allow_command": bool(self.cfg.get("allow_command", False)),
            "info": {
                "cores": os.cpu_count(),
                "load1": round(load, 1),
                "host": os.uname().nodename,
                "threads": self.threads(),
            },
        }

    # -- main loop ---------------------------------------------------------------------------
    def request_stop(self, *_: object) -> None:
        self.stop_requested = True
        self.stop_child()

    def stop_child(self) -> None:
        """Graceful: a study driver checkpoints the engine; a command gets one SIGTERM and passes
        it on itself (see signal_orphans for what it leaves behind)."""
        if self.child is None or self.child.poll() is not None or self.stopping:
            return  # nothing to stop, or already asked: a second request would kill the engine
        self.thaw()  # a suspended process cannot act on SIGTERM, a paused container gets nothing
        self.stopping = True
        if self.study_in_progress is not None:
            subprocess.run(
                [sys.executable, str(self.repo / "tools/study/ucmd_study.py"), "stop",
                 str(self.study_in_progress)],
                check=False, capture_output=True,
            )  # fmt: skip
        else:
            self.signalled = set()
            self.signal_orphans()

    def serve(self, once: bool = False) -> None:
        signal.signal(signal.SIGTERM, self.request_stop)
        signal.signal(signal.SIGINT, self.request_stop)
        self.log(f"worker {self.name}: serving {self.api.url}")
        while not self.stop_requested:
            try:
                took = self.step()
            except ServerError as exc:
                self.log(f"worker {self.name}: {exc}")
                took = False
            if once:
                return
            if not took:
                for _ in range(int(POLL_S)):
                    if self.stop_requested:
                        break
                    time.sleep(1.0)

    def step(self) -> bool:
        """One poll: announce, and take a job if nothing local stands in the way."""
        busy = self.guard() or self.paused()
        if busy:
            me = self.identity()
            me["info"]["waiting"] = busy
            self.control = self.api.post("/api/workers/hello", {"worker": me}).get(
                "control", self.control
            )
            return False
        # the controls first, so that the claim already reports the thread count it will use
        self.control = self.api.post("/api/workers/hello", {"worker": self.identity()}).get(
            "control", self.control
        )
        if self.control.get("paused"):
            return False
        answer = self.api.post("/api/claim", {"worker": self.identity()})
        self.control = answer.get("control", self.control)
        job = answer["job"]
        if job is None:
            return False
        if self.stop_requested:  # the stop came while the server answered: do not start it
            self.report(job, None, cancelled=False, released=None)
            return False
        self.log(f"worker {self.name}: took {job['id']} ({job['kind']}: {job['title']})")
        self.run_job(job)
        return True

    # -- running a job -----------------------------------------------------------------------
    def tag_settings(self, needs: str) -> dict:
        return dict(self.cfg.get("tags", {}).get(needs, {}))

    def run_job(self, job: dict) -> None:
        jid = job["id"]
        self.job_threads = self.threads()
        if job["kind"] == "study":
            built = self.study_command(job)
        else:
            built = self.command_command(job)
        if isinstance(built, str):
            self.finish(jid, "failed", None, built)
            return
        cmd, env, cwd, logfile, study_dir = built
        self.logs.mkdir(parents=True, exist_ok=True)
        released = None
        with logfile.open("ab") as out:
            self.stopping = False
            # a session of its own, so that a stop reaches everything the job started
            self.child = subprocess.Popen(
                cmd, env=env, cwd=cwd, stdout=out, stderr=subprocess.STDOUT, start_new_session=True
            )
            self.study_in_progress = study_dir
            cancelled = False
            last = 0.0
            freeze_ok = self.freezes(job)
            thawed = False
            while self.child.poll() is None:
                time.sleep(1.0)
                if self.stop_requested:
                    self.stop_child()  # does nothing if the signal handler has done it
                    break
                if time.time() - last < HEARTBEAT_S:
                    continue
                last = time.time()
                why = self.paused()
                if why and not freeze_ok:
                    released = why
                    self.stop_child()
                    break
                try:
                    if self.frozen:
                        prog = {k: v for k, v in self.frozen.items() if k != "job"}
                    elif thawed:
                        prog, thawed = {}, False  # clears the "frozen" mark of the job record
                    else:
                        prog = self.progress(study_dir) if study_dir else None
                    answer = self.api.post(
                        f"/api/jobs/{jid}/heartbeat", {"worker": self.identity(), "progress": prog}
                    )
                except ServerError as exc:
                    if exc.code == 409:  # the server no longer holds this job for us
                        self.log(f"worker {self.name}: lost {jid}: {exc}")
                        self.stop_child()
                        break
                    continue  # a missed heartbeat is not fatal; the timeout is two minutes
                self.control = answer.get("control", self.control)
                if answer.get("cancel"):
                    cancelled = True
                    self.stop_child()
                    break
                if answer.get("hold"):
                    released = "stopped by request"
                elif self.control.get("paused") and not freeze_ok:
                    released = "the computer was freed"
                elif self.threads() != self.job_threads:
                    released = f"to continue with {self.threads()} threads"
                if released:
                    self.stop_child()
                    break
                if freeze_ok:
                    pause = why or ("the computer was freed" if self.control.get("paused") else None)
                    if pause and not self.frozen:
                        self.freeze(jid, pause)
                        last = 0.0  # report the freeze with the next heartbeat, in a second
                    elif not pause and self.frozen:
                        self.thaw()
                        thawed, last = True, 0.0
            self.wait_child(jid)
        code = self.child.returncode
        self.child, self.study_in_progress, self.frozen = None, None, None
        self.report(job, code, cancelled, released)

    def signal_orphans(self) -> None:
        """SIGTERM, once each, to the roots of the job's process groups. Never a whole group: a
        study driver takes a second SIGTERM as "kill the engine now" (no stop checkpoint), and an
        engine must only hear from its driver."""
        for pid in session_roots(self.child.pid):
            if pid not in self.signalled:
                self.signalled.add(pid)
                try:
                    os.kill(pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass

    def wait_child(self, jid: str) -> None:
        """Wait for the job to end; after a stop, for everything in its session. The heartbeats go
        on: the wait may take longer than the server's timeout, and a job that the server takes
        back meanwhile would start again next to this one."""
        deadline = time.time() + STOP_WAIT_S
        last = time.time()
        while self.child.poll() is None or (self.stopping and signal_session(self.child.pid, 0)):
            if self.stopping and self.study_in_progress is None:
                self.child.poll()  # reap, so that what it left behind shows up as orphaned
                self.signal_orphans()
            if time.time() > deadline:
                self.log(f"worker {self.name}: the job does not stop; killing it")
                signal_session(self.child.pid, signal.SIGKILL)
                break
            if time.time() - last >= HEARTBEAT_S:
                last = time.time()
                try:
                    self.api.post(f"/api/jobs/{jid}/heartbeat", {"worker": self.identity()})
                except ServerError:
                    pass  # the stop goes on; `report` tells what became of the job
            time.sleep(0.1)
        self.child.wait()

    def environment(self, needs: str) -> dict:
        """The job's environment: the machine profile of its tag, with the thread count if one
        is set (a copy of the profile; results do not depend on it, ADR 0010)."""
        env = dict(os.environ)
        profile = self.tag_settings(needs).get("profile")
        base = Path(os.path.expanduser(profile)) if profile else None
        threads = self.job_threads
        if threads:
            current = base or env.get("UCMD_MACHINE_PROFILE")
            current = Path(current) if current else Path.home() / ".config/ucmd/machine.toml"
            text = current.read_text() if current.is_file() else ""
            self.logs.mkdir(parents=True, exist_ok=True)
            base = self.logs / f"profile-{self.name}-{needs}.toml"
            base.write_text(with_threads(text, threads))
        if base:
            env["UCMD_MACHINE_PROFILE"] = str(base)
        return env

    def study_command(self, job: dict):
        study = self.studies_dir / job["study"]
        if not (study / "study.toml").is_file():
            return f"no study {job['study']} under {self.studies_dir} (mount the server's studies folder)"
        settings = self.tag_settings(job["needs"])
        env = self.environment(job["needs"])
        cmd = [
            sys.executable, str(self.repo / "tools/study/ucmd_study.py"), "run", str(study),
            "--retry-failed", "--stall-minutes", str(self.cfg.get("stall_minutes", 10)),
            "--nice", str(self.cfg.get("nice", 10)),
        ]  # fmt: skip
        if settings.get("ucmd"):
            cmd += ["--ucmd", os.path.expanduser(settings["ucmd"])]
        if job.get("runs"):
            cmd += ["--only", *job["runs"]]
        if not self.writes_index():
            cmd += ["--no-index"]
        (study / "logs").mkdir(exist_ok=True)
        return cmd, env, self.repo, study / "logs" / f"worker-{job['id']}.log", study

    def command_command(self, job: dict):
        if not self.cfg.get("allow_command"):
            return "this worker does not run command jobs"
        env = self.environment(job["needs"])
        env["UCMD_QUEUE_JOB"] = job["id"]  # tools/qm/run_psi4.sh labels its container with it (freeze)
        return list(job["argv"]), env, self.repo, self.logs / f"{job['id']}.log", None

    # -- reporting ---------------------------------------------------------------------------
    def finish(self, jid: str, state: str, code: int | None, note: str) -> None:
        try:
            self.api.post(
                f"/api/jobs/{jid}/finish",
                {"worker": self.identity(), "state": state, "exit": code, "note": note[:500]},
            )
        except ServerError as exc:
            self.log(f"worker {self.name}: could not report {jid}: {exc}")

    def report(self, job: dict, code: int | None, cancelled: bool, released: str | None) -> None:
        jid = job["id"]
        if released or (self.stop_requested and not cancelled):
            note = f"released: {released or 'worker stopped'}"
            try:
                self.api.post(f"/api/jobs/{jid}/release", {"worker": self.identity(), "note": note})
            except ServerError as exc:
                self.log(f"worker {self.name}: could not release {jid}: {exc}")
            return
        if cancelled:
            return self.finish(jid, "cancelled", code, "stopped by request")
        if job["kind"] == "study":
            states = self.run_states(self.studies_dir / job["study"], job.get("runs"))
            bad = {k: v for k, v in states.items() if v != "done"}
            if code == 0 and not bad:
                return self.finish(jid, "done", 0, f"{len(states)} run(s) done")
            return self.finish(jid, "failed", code, f"exit {code}; not done: {bad or 'none run'}")
        self.finish(jid, "done" if code == 0 else "failed", code, f"exit {code}")

    def writes_index(self) -> bool:
        """False for a studies folder shared read-only apart from runs/, systems/ and logs/."""
        return bool(self.cfg.get("write_index", True))

    def run_states(self, study: Path, runs: list[str] | None) -> dict[str, str]:
        """State of each requested run (all of the plan if none are named), from a fresh index
        (printed instead of written if this worker does not write the index)."""
        driver = str(self.repo / "tools/study/ucmd_study.py")
        status = [sys.executable, driver, "status", str(study)]
        try:
            if self.writes_index():
                subprocess.run(status, check=False, capture_output=True)
                listed = json.loads((study / "index.json").read_text())["runs"]
            else:
                out = subprocess.run(
                    [*status, "--json"], check=False, capture_output=True, text=True
                ).stdout
                listed = json.loads(out)["runs"]
        except (OSError, ValueError, KeyError):
            return {r: "unknown" for r in runs or ["(index unreadable)"]}
        out = {r["id"]: r["state"] for r in listed if runs is None or r["id"] in runs}
        for rid in runs or []:
            out.setdefault(rid, "missing")
        return out
