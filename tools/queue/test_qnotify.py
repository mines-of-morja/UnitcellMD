"""Tests of the notification mails: PDFs, forecast, what is mailed when, the HTTP side. The mail
server is a small fake on this machine; no mail leaves it."""

from __future__ import annotations

import email
import email.policy
import json
import re
import socketserver
import threading
import time
import zlib
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest
import qjobs
import qnotify
import qreport
import qserver
from test_qserver import call, env  # noqa: F401  # env is a fixture

GPU = {"name": "gpu-a", "provides": ["gpu-hip-mixed"], "allow_command": True}
CPU = {"name": "cpu-a", "provides": ["cpu"], "allow_command": True}


class FakeSmtp(socketserver.ThreadingTCPServer):
    """Takes mails (no TLS, no login) and keeps them; refuses the next `refuse` ones."""

    allow_reuse_address = daemon_threads = True

    def __init__(self) -> None:
        self.mails: list = []
        self.refuse = 0
        super().__init__(("127.0.0.1", 0), self.Handler)

    class Handler(socketserver.StreamRequestHandler):
        def handle(self) -> None:
            def say(text: str) -> None:
                self.wfile.write(text.encode() + b"\r\n")

            say("220 fake")
            for line in self.rfile:
                verb = line.split()[0].upper() if line.split() else b""
                if verb == b"DATA":
                    if self.server.refuse:
                        self.server.refuse -= 1
                        say("451 try later")
                        continue
                    say("354 go on")
                    data = b""
                    while (row := self.rfile.readline()) != b".\r\n":
                        data += row[1:] if row.startswith(b"..") else row
                    self.server.mails.append(
                        email.message_from_bytes(data, policy=email.policy.default)
                    )
                    say("250 ok")
                elif verb == b"QUIT":
                    return say("221 bye")
                else:
                    say("250 ok")


@pytest.fixture
def mailbox():
    server = FakeSmtp()
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield server
    server.shutdown()
    server.server_close()


@pytest.fixture
def setup(tmp_path: Path, mailbox):
    spool = qjobs.Spool(tmp_path / "queue")
    smtp = tmp_path / "smtp.toml"
    smtp.write_text(
        f'host = "127.0.0.1"\nport = {mailbox.server_address[1]}\nsecurity = "none"\n'
        'from = "queue@example.org"\n'
    )
    workers = [{**w, "online": True, "control": {}} for w in (GPU, CPU)]
    state = {"node": "test", "workers": workers, "running": [], "errors": []}
    reporter = qnotify.Reporter(spool, tmp_path / "studies", lambda: state, lambda study: [])
    return spool, qnotify.Notifier(spool, smtp, reporter), state


def ended(spool, worker, title, state="done", argv=("true",), **kw) -> dict:
    job = spool.submit(kind="command", needs=worker["provides"][0], title=title, argv=list(argv),
                       first=True, **kw)  # fmt: skip
    assert spool.claim(worker)["id"] == job["id"]
    return spool.finish(job["id"], worker["name"], state, 0 if state == "done" else 1, "a note")


def shift(spool, job: dict, seconds: float, run_s: float = 0.0) -> None:
    """Moves the end of a finished job by `seconds`, and its start to `run_s` before that."""
    stamp = lambda t: time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))
    t = time.time() + seconds
    spool._write({**spool.get(job["id"]), "finished": stamp(t), "claimed_at": stamp(t - run_s)})


def pdf_text(data: bytes) -> str:
    assert data.startswith(b"%PDF-1.4") and data.endswith(b"%%EOF\n")
    streams = re.findall(rb"stream\n(.*?)\nendstream", data, re.DOTALL)
    ops = b"\n".join(zlib.decompress(s) for s in streams).decode("latin-1")
    text = " ".join(re.findall(r"Td \((.*)\) Tj", ops))
    return text.replace(r"\(", "(").replace(r"\)", ")").replace("\\\\", "\\")


# --- PDF -------------------------------------------------------------------------------------


def test_latin_keeps_meaning_and_never_fails():
    assert (
        qreport.latin("Li⁺ −3 °C η₀ LiPF₆ → ü \x1b[31mred\x1b[0m")
        == "Li+ -3 °C eta0 LiPF6 -> ü red"
    )
    assert qreport.latin("中\x00") == "?"


def test_pdf_breaks_lines_and_pages_and_its_xref_is_right():
    pdf = qreport.Pdf("a (title) \\")
    for n in range(200):
        pdf.text(f"line {n} (with) \\ " + "x" * 150)
    data = pdf.bytes()
    assert data.count(b"/Type /Page ") == len(pdf.pages) > 1
    text = pdf_text(data)
    assert "line 0 (with) \\" in text and "line 199" in text
    xref = int(re.search(rb"startxref\n(\d+)", data).group(1))
    offsets = [int(o) for o in re.findall(rb"(\d{10}) 00000 n", data[xref:])]
    for n, o in enumerate(offsets, 1):
        assert data[o:].startswith(b"%d 0 obj" % n)


def test_wrapped_lines_fit_and_lose_nothing():
    text = "a word " + "y" * 300 + " end"
    lines = qreport.wrap(text, 100, 9)
    assert all(qreport.text_width(x, 9) <= 100 for x in lines)
    assert "".join(lines).replace(" ", "") == text.replace(" ", "")


# --- forecast --------------------------------------------------------------------------------


def outlook(spool, state, work=lambda study, runs: []):
    return qreport.forecast(spool.jobs(), state["workers"], state, work, time.time())


def test_forecast_follows_priority_after_and_resources(setup):
    spool, _, state = setup
    shift(spool, ended(spool, CPU, "old", argv=["bash", "a.sh"]), -9000, run_s=1200)
    low = spool.submit(kind="command", needs="cpu", title="low", argv=["bash", "a.sh", "1"])
    high = spool.submit(kind="command", needs="cpu", title="high", argv=["bash", "a.sh", "2"],
                        priority=5)  # fmt: skip
    gpu = spool.submit(kind="command", needs="gpu-hip-mixed", title="gpu", argv=["bash", "a.sh"],
                       after=[low["id"]])  # fmt: skip
    lanes, waiting = outlook(spool, state)
    by = {ln["worker"]["name"]: ln["items"] for ln in lanes}
    assert [i["job"]["id"] for i in by["cpu-a"]] == [high["id"], low["id"]] and not waiting
    assert by["cpu-a"][0]["end"] - by["cpu-a"][0]["start"] == pytest.approx(1200, abs=2)
    assert by["gpu-a"][0]["job"]["id"] == gpu["id"]
    assert by["gpu-a"][0]["start"] == by["cpu-a"][1]["end"]  # waited for "low"


def test_jobs_that_cannot_start_are_named(setup):
    spool, _, state = setup
    bad = ended(spool, CPU, "broken", state="failed")
    spool.submit(kind="command", needs="cpu", title="child", argv=["x"], after=[bad["id"]])
    spool.hold(spool.submit(kind="command", needs="cpu", title="held", argv=["x"])["id"])
    spool.submit(kind="command", needs="cuda", title="other", argv=["x"])
    lanes, waiting = outlook(spool, state)
    why = {j["title"]: w for j, w in waiting}
    assert not any(ln["items"] for ln in lanes)
    assert "broken (failed)" in why["child"] and "Continue" in why["held"]
    assert "cuda" in why["other"]


def test_a_freed_or_silent_computer_gets_no_new_job(setup):
    spool, _, state = setup
    spool.submit(kind="command", needs="cpu", title="c", argv=["x"])
    state["workers"][1]["control"] = {"paused": True}
    lanes, waiting = outlook(spool, state)
    assert "freed" in waiting[0][1] and not lanes[1]["items"]


def test_running_study_uses_its_present_speed_for_all_its_runs(setup):
    spool, _, state = setup
    spool.submit(kind="study", needs="gpu-hip-mixed", study="s", runs=["a/T1", "b/T1"])
    spool.claim(GPU)
    state["running"] = [{"study": "s", "run": "a/T1", "step": 500, "steps": 1000, "eta_s": 5000.0}]
    runs = [{"id": "a/T1", "state": "running", "step": 500, "steps": 1000},
            {"id": "b/T1", "state": "pending", "step": None, "steps": 1000}]  # fmt: skip
    lanes, _ = outlook(spool, state, lambda study, wanted: runs)
    assert lanes[0]["free_at"] - time.time() == pytest.approx(15000, abs=5)


def test_queued_study_uses_the_speed_of_earlier_studies(setup):
    spool, _, state = setup
    spool.submit(kind="study", needs="gpu-hip-mixed", study="old")
    spool.finish(spool.claim(GPU)["id"], "gpu-a", "done", 0, "")
    spool.submit(kind="study", needs="gpu-hip-mixed", study="new")
    work = {"old": [{"id": "a/T1", "state": "done", "steps": 1000, "wall_s": 500.0}],
            "new": [{"id": "a/T1", "state": "pending", "steps": 4000}]}  # fmt: skip
    lanes, _ = outlook(spool, state, lambda study, wanted: work[study])
    assert lanes[0]["free_at"] - time.time() == pytest.approx(2000, abs=5)


def test_a_command_that_runs_long_is_compared_with_longer_ones(setup):
    spool, _, state = setup
    for run_s in (600, 7200):
        shift(spool, ended(spool, CPU, "old", argv=["bash", f"{run_s}.sh"]), -20000, run_s=run_s)
    job = spool.submit(kind="command", needs="cpu", argv=["bash", "new.sh"])
    spool.claim(CPU)
    shift(spool, job, 0, run_s=3600)  # started an hour ago
    left, basis = qreport.estimate(spool.get(job["id"]), spool.jobs(), state, lambda *_: [], time.time())  # fmt: skip
    assert left == pytest.approx(3600, abs=5) and "guess" in basis


@pytest.mark.parametrize(
    "title, seconds",
    [
        ("D3 SAPT2+/aDZ, next EMC pair (7 of 12, ~4 h)", 4 * 3600),
        ("D3 SAPT0, 11 EMC pairs (about 20 min)", 20 * 60),
        ("D3 SAPT2+/aDZ, 11 EMC pairs (up to 43 h)", 43 * 3600),
        ("MP2 geometry (under 1 h)", 3600),
        ("long run (about 2-3 days)", 3 * 86400),
        ("screening blocks 1-4 (about 60-100 points)", None),
        ("M1 control A1: nvt 25 2", None),
    ],
)
def test_a_title_can_state_the_duration(title, seconds):
    assert qreport.title_duration(title) == seconds


def test_the_same_script_from_another_worktree_is_the_same_command():
    a = {"argv": ["bash", "../UnitcellMD-wtff/tools/qm/run_psi4.sh", "studies/s/pairs.py", "1"]}
    b = {"argv": ["bash", "/home/x/wt/tools/qm/run_psi4.sh", "studies/s/pairs.py", "1"]}
    assert qreport.similarity(a, b) == 1.0


def pairs_job(level: str, pair: int, wt: str = "wtff") -> list[str]:
    return ["bash", f"../UnitcellMD-{wt}/tools/qm/run_psi4.sh", "studies/s/pairs_qm.py", "qm",
            "--pairs", "studies/s/out/pairs.json", "--level", level, "--pair", str(pair),
            "--threads", "12"]  # fmt: skip


def test_a_series_is_timed_by_its_finished_members_before_its_title(setup):
    spool, _, state = setup
    for pair in (1, 2):
        job = ended(spool, CPU, "pair (~4 h)", argv=pairs_job("sapt2+", pair))
        shift(spool, job, -20000, run_s=7200)
    shift(spool, ended(spool, CPU, "short", argv=["bash", "x.sh"]), -30000, run_s=300)
    job = spool.submit(kind="command", needs="cpu", title="pair 3 (~4 h)",
                       argv=pairs_job("sapt2+", 3, wt="wtsetb"))  # fmt: skip
    left, basis = qreport.estimate(job, spool.jobs(), state, lambda *_: [], time.time())
    assert left == pytest.approx(7200) and "nearly the same command" in basis


def test_without_a_sibling_the_title_counts_then_a_similar_command(setup):
    spool, _, state = setup
    shift(spool, ended(spool, CPU, "d3", argv=pairs_job("sapt2+", 1)), -20000, run_s=7200)
    shift(spool, ended(spool, CPU, "other", argv=["bash", "x.sh"]), -30000, run_s=300)
    other = ["bash", "tools/qm/run_psi4.sh", "studies/b/pairs_setb.py", "qm", "--pairs",
             "studies/b/out/pairs_dmc.json", "--level", "sapt2+", "--pair", "5", "--threads", "12"]  # fmt: skip
    assert (
        qreport.LIKE
        <= qreport.similarity({"argv": other}, {"argv": pairs_job("sapt2+", 1)})
        < qreport.NEAR
    )
    titled = spool.submit(kind="command", needs="cpu", title="set B (about 3 h)", argv=other)
    left, basis = qreport.estimate(titled, spool.jobs(), state, lambda *_: [], time.time())
    assert left == pytest.approx(3 * 3600) and "title" in basis
    plain = spool.submit(kind="command", needs="cpu", title="set B", argv=other)
    left, basis = qreport.estimate(plain, spool.jobs(), state, lambda *_: [], time.time())
    assert left == pytest.approx(7200) and "similar" in basis


def test_a_job_past_its_stated_duration_falls_back_to_earlier_jobs(setup):
    spool, _, state = setup
    shift(spool, ended(spool, CPU, "old", argv=["bash", "a.sh"]), -20000, run_s=7200)
    job = spool.submit(kind="command", needs="cpu", title="quick (about 10 min)", argv=["b.sh"])
    spool.claim(CPU)
    shift(spool, job, 0, run_s=3600)
    left, basis = qreport.estimate(spool.get(job["id"]), spool.jobs(), state, lambda *_: [], time.time())  # fmt: skip
    assert left == pytest.approx(3600, abs=5) and "finished cpu" in basis


def test_the_outlook_says_how_many_jobs_are_only_guessed(setup):
    spool, _, state = setup
    shift(spool, ended(spool, CPU, "old", argv=["bash", "a.sh"]), -9000, run_s=1200)
    spool.submit(kind="command", needs="cpu", title="known (about 2 h)", argv=["bash", "k.sh"])
    spool.submit(kind="command", needs="cpu", title="unknown", argv=["bash", "u.sh"])
    lanes, _ = outlook(spool, state)
    cpu = next(lane for lane in lanes if lane["worker"]["name"] == "cpu-a")
    assert "1 of 2 jobs have no comparable earlier job" in qreport.lane_line(cpu, time.time())


# --- what is mailed, and when ----------------------------------------------------------------


def test_one_mail_per_job_with_two_pdfs(setup, mailbox):
    spool, notifier, _ = setup
    shift(spool, ended(spool, CPU, "before"), -100)
    notifier.configure("me@example.org", True)
    assert not notifier.tick()  # nothing ended since the switch
    job = ended(spool, GPU, "NVT η run")
    (spool.root / "logs").mkdir()
    (spool.root / "logs" / f"{job['id']}.log").write_text("first\nthe last line\n")
    assert notifier.tick() and not notifier.tick()
    (mail,) = mailbox.mails
    assert (
        mail["To"] == "me@example.org" and mail["Subject"] == "[UnitcellMD queue] done: NVT η run"
    )
    pdfs = {a.get_filename(): a.get_content() for a in mail.iter_attachments()}
    assert list(pdfs) == ["finished-jobs.pdf", "queue-outlook.pdf"]
    report = pdf_text(pdfs["finished-jobs.pdf"])
    assert "NVT eta run: done" in report and "the last line" in report and "before" not in report
    assert "Queue outlook" in pdf_text(pdfs["queue-outlook.pdf"])


def test_failed_jobs_are_mailed_and_cancelled_ones_are_not(setup, mailbox):
    spool, notifier, _ = setup
    notifier.configure("me@example.org", True)
    job = ended(spool, CPU, "broke", state="failed")
    spool.submit(kind="command", needs="cpu", title="child", argv=["x"], after=[job["id"]])
    spool.cancel(spool.submit(kind="command", needs="cpu", title="unwanted", argv=["x"])["id"])
    assert notifier.tick()
    (mail,) = mailbox.mails
    assert "failed: broke" in mail["Subject"]
    report = next(mail.iter_attachments()).get_content()
    assert "can no longer start: child" in pdf_text(report) and "unwanted" not in pdf_text(report)


def test_a_failed_mail_is_kept_and_sent_later_with_the_next_job(setup, mailbox, monkeypatch):
    spool, notifier, _ = setup
    notifier.configure("me@example.org", True)
    ended(spool, CPU, "one")
    mailbox.refuse = 1
    naps = []

    def nap(seconds):
        naps.append(seconds)
        raise KeyboardInterrupt  # leave the endless loop after one look

    monkeypatch.setattr(qnotify.time, "sleep", nap)
    with pytest.raises(KeyboardInterrupt):
        notifier.loop(log=lambda m: None)
    view = notifier.view()
    assert (
        view["waiting"] == 1 and "451" in view["error"] and view["next_try_ts"] > time.time() + 200
    )
    assert not notifier.tick()  # not before its time
    ended(spool, GPU, "two")
    notifier.next_try = 0.0
    assert notifier.tick()
    (mail,) = mailbox.mails
    body = mail.get_body().get_content()
    assert "2 jobs finished" in mail["Subject"] and "one" in body and "two" in body
    assert notifier.view()["waiting"] == 0 and notifier.view()["error"] is None


def test_what_was_sent_survives_a_restart_of_the_server(setup, mailbox):
    spool, notifier, _ = setup
    notifier.configure("me@example.org", True)
    ended(spool, CPU, "one")
    notifier.tick()
    assert not qnotify.Notifier(spool, notifier.smtp, notifier.reporter).tick()
    ended(spool, CPU, "two")
    assert qnotify.Notifier(spool, notifier.smtp, notifier.reporter).tick()
    assert len(mailbox.mails) == 2


def test_switched_off_sends_nothing_and_on_again_starts_afresh(setup, mailbox):
    spool, notifier, _ = setup
    notifier.configure("me@example.org", True)
    notifier.configure(enabled=False)
    job = ended(spool, CPU, "while off")
    assert not notifier.tick()
    shift(spool, job, -100)
    notifier.configure(enabled=True)
    assert not notifier.tick() and not mailbox.mails


def test_test_mail_reports_the_last_gpu_and_cpu_job(setup, mailbox):
    spool, notifier, _ = setup
    notifier.configure("me@example.org")
    with pytest.raises(qnotify.NotifyError, match="no job has finished"):
        notifier.send_test()
    shift(spool, ended(spool, CPU, "old cpu"), -100)
    ended(spool, CPU, "new cpu")
    ended(spool, GPU, "new gpu")
    assert notifier.send_test()["jobs"] == ["new gpu", "new cpu"]
    (mail,) = mailbox.mails
    text = pdf_text(next(mail.iter_attachments()).get_content())
    assert "new gpu" in text and "new cpu" in text and "old cpu" not in text


@pytest.mark.parametrize(
    "bad", ["nobody", "a@b", "a b@c.de", "a@b.de\nBcc: x@y.z", "a@b.de,c@d.e", 5]
)
def test_bad_addresses_are_refused(setup, bad):
    with pytest.raises(qnotify.NotifyError):
        setup[1].configure(bad)


def test_the_switch_needs_an_address(setup):
    with pytest.raises(qnotify.NotifyError, match="address first"):
        setup[1].configure("", True)
    assert not setup[1].view()["enabled"]


def test_missing_account_is_explained(setup, tmp_path):
    spool, notifier, _ = setup
    notifier.smtp = tmp_path / "none.toml"
    notifier.configure("me@example.org")
    ended(spool, CPU, "one")
    assert "notify setup" in notifier.view()["account_problem"]
    with pytest.raises(qnotify.NotifyError, match="notify setup"):
        notifier.send_test()


def test_setup_saves_a_private_file_and_only_after_a_login(tmp_path, monkeypatch, mailbox):
    path = tmp_path / "conf" / "smtp.toml"
    answers = iter(["me@gmail.com", "", ""] * 2)
    monkeypatch.setattr("builtins.input", lambda prompt: next(answers))
    monkeypatch.setattr(qnotify.getpass, "getpass", lambda prompt: 'abcd efgh"\\ ijkl')

    def refuse(acc):
        raise OSError("no")

    monkeypatch.setattr(qnotify, "connect", refuse)
    assert qnotify.setup(path) == 1 and not path.exists()
    seen = []
    monkeypatch.setattr(qnotify, "connect", lambda acc: (seen.append(acc), mailbox.socket.dup())[1])
    assert qnotify.setup(path) == 0
    assert path.stat().st_mode & 0o777 == 0o600
    acc = qnotify.load_smtp(path)
    assert (acc["host"], acc["port"], acc["password"]) == ("smtp.gmail.com", 587, 'abcdefgh"\\ijkl')


# --- over HTTP -------------------------------------------------------------------------------


def test_http_needs_the_token_and_never_shows_the_password(env, setup, mailbox):  # noqa: F811
    spool, notifier, _ = setup
    notifier.smtp.write_text(notifier.smtp.read_text() + 'password = "pssst"\n')
    ended(spool, CPU, "one")
    server = ThreadingHTTPServer(
        ("127.0.0.1", 0),
        qserver.make_handler(env["cache"], b"", spool, env["registry"], "s3cret-token", notifier),
    )
    threading.Thread(target=server.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{server.server_address[1]}"
    new = {"email": "me@example.org", "enabled": True}
    assert call(url, "/api/notifications", new, token=None)[0] == 401
    assert call(url, "/api/notifications/test", {}, token=None)[0] == 401
    assert call(url, "/api/notifications", {"email": "nonsense"})[0] == 409
    code, doc = call(url, "/api/notifications", new)
    assert code == 200 and doc["enabled"] and doc["account"] == "queue@example.org"
    code, doc = call(url, "/api/notifications")
    assert code == 200 and "pssst" not in json.dumps(doc)
    assert call(url, "/api/notifications/test", {})[0] == 200 and len(mailbox.mails) == 1
    server.shutdown()
