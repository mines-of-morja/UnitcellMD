"""Tests of the job spool: ordering, claims, cancellation, stale workers."""

from __future__ import annotations

import time
from pathlib import Path

import pytest
import qjobs as qj

GPU = {"name": "gpu-a", "provides": ["gpu-hip-mixed"], "allow_command": False}
LOCAL = {"name": "ws", "provides": ["gpu-hip-mixed", "cpu"], "allow_command": True}


@pytest.fixture
def spool(tmp_path: Path) -> qj.Spool:
    return qj.Spool(tmp_path / "queue")


def study_job(spool, study="2026-01-01_a", **kw):
    return spool.submit(kind="study", needs="gpu-hip-mixed", study=study, **kw)


def test_priority_then_submit_order(spool) -> None:
    a = study_job(spool, "s_a")
    b = study_job(spool, "s_b", priority=5)
    c = study_job(spool, "s_c", priority=5)
    order = []
    for _ in range(3):
        job = spool.claim(GPU)
        order.append(job["study"])
        spool.finish(job["id"], "gpu-a", "done", 0, "")
    assert order == ["s_b", "s_c", "s_a"]
    assert {a["id"], b["id"], c["id"]} == {j["id"] for j in spool.jobs()}


def test_first_goes_before_everything_queued(spool) -> None:
    study_job(spool, "s_a", priority=9)
    urgent = study_job(spool, "s_b", first=True)
    assert urgent["priority"] == 10
    assert spool.claim(GPU)["study"] == "s_b"


def test_a_worker_only_gets_what_it_provides_and_may_run(spool) -> None:
    spool.submit(kind="study", needs="cpu", study="s_cpu")
    spool.submit(kind="command", needs="gpu-hip-mixed", argv=["echo", "hi"])
    assert spool.claim(GPU) is None  # no cpu tag; commands need allow_command
    assert spool.claim(LOCAL)["kind"] == "study"  # submit order
    assert spool.claim(LOCAL)["kind"] == "command"  # the worker that may run commands takes it


def test_one_driver_per_study(spool) -> None:
    study_job(spool, "s_a", runs=["x/T1"])
    study_job(spool, "s_a", runs=["y/T1"])
    first = spool.claim(GPU)
    assert first["runs"] == ["x/T1"]
    assert spool.claim({**GPU, "name": "gpu-b"}) is None  # same study is busy
    spool.finish(first["id"], "gpu-a", "done", 0, "")
    assert spool.claim({**GPU, "name": "gpu-b"})["runs"] == ["y/T1"]


def test_after_waits_for_done_not_for_failed(spool) -> None:
    first = study_job(spool, "s_a")
    second = study_job(spool, "s_b", after=[first["id"]])
    job = spool.claim(GPU)
    assert job["id"] == first["id"]
    assert spool.claim(GPU) is None
    spool.finish(job["id"], "gpu-a", "failed", 1, "x")
    assert spool.claim(GPU) is None  # a failed predecessor never releases the job
    assert spool.get(second["id"])["state"] == "queued"


def test_cancel_queued_and_running(spool) -> None:
    a = study_job(spool, "s_a")
    spool.cancel(a["id"])
    assert spool.get(a["id"])["state"] == "cancelled"
    b = study_job(spool, "s_b")
    job = spool.claim(GPU)
    assert job["id"] == b["id"]
    assert spool.heartbeat(b["id"], "gpu-a") == {"cancel": False, "hold": False}
    spool.cancel(b["id"])
    assert spool.heartbeat(b["id"], "gpu-a") == {"cancel": True, "hold": False}
    spool.finish(b["id"], "gpu-a", "cancelled", None, "stopped by request")
    with pytest.raises(qj.JobError, match="already"):
        spool.cancel(b["id"])


def test_only_the_holder_may_report(spool) -> None:
    j = study_job(spool)
    spool.claim(GPU)
    with pytest.raises(qj.JobError, match="not held"):
        spool.finish(j["id"], "someone-else", "done", 0, "")
    with pytest.raises(qj.JobError, match="not held"):
        spool.heartbeat(j["id"], "someone-else")


def test_a_silent_worker_loses_the_job_which_keeps_its_place(spool) -> None:
    j = study_job(spool, priority=3)
    spool.claim(GPU)
    spool.heartbeat(j["id"], "gpu-a")
    assert spool.requeue_stale(timeout_s=3600) == []
    time.sleep(0.01)
    assert spool.requeue_stale(timeout_s=0.001) == [j["id"]]
    again = spool.get(j["id"])
    assert again["state"] == "queued" and again["priority"] == 3 and again["requeued"] == 1
    assert "stopped answering" in again["note"]


def test_a_cancel_survives_a_silent_worker_and_a_release(spool) -> None:
    """Both used to clear the request, and the cancelled job ran again (UnitcellMD#156)."""
    silent = study_job(spool)
    spool.claim(GPU)
    spool.cancel(silent["id"])
    time.sleep(0.01)
    assert spool.requeue_stale(timeout_s=0.001) == []
    job = spool.get(silent["id"])
    assert job["state"] == "cancelled" and job["finished"] and "stopped answering" in job["note"]

    released = study_job(spool)
    spool.claim(GPU)
    spool.cancel(released["id"])
    spool.release(released["id"], "gpu-a", "released: the GPU is needed elsewhere")
    job = spool.get(released["id"])
    assert job["state"] == "cancelled" and job["finished"] and "needed elsewhere" in job["note"]
    assert spool.claim(GPU) is None


def test_release_returns_the_job(spool) -> None:
    j = study_job(spool)
    spool.claim(GPU)
    spool.release(j["id"], "gpu-a", "the GPU is needed elsewhere")
    assert spool.get(j["id"])["state"] == "queued"
    assert spool.claim(GPU)["id"] == j["id"]


@pytest.mark.parametrize(
    "kw, message",
    [
        ({"kind": "shell", "needs": "cpu"}, "kind"),
        ({"kind": "study", "needs": "cpu"}, "study folder"),
        ({"kind": "study", "needs": "cpu", "study": "../x"}, "study folder"),
        ({"kind": "study", "needs": "cpu", "study": "s", "runs": ["no-slash"]}, "runs"),
        ({"kind": "study", "needs": "bad tag", "study": "s"}, "needs"),
        ({"kind": "command", "needs": "cpu", "argv": []}, "argv"),
        ({"kind": "study", "needs": "cpu", "study": "s", "priority": "high"}, "priority"),
        ({"kind": "study", "needs": "cpu", "study": "s", "after": ["nope"]}, "unknown job"),
    ],
)
def test_bad_submissions_are_refused(spool, kw, message) -> None:
    with pytest.raises(qj.JobError, match=message):
        spool.submit(**kw)


def test_job_ids_cannot_escape_the_spool(spool) -> None:
    with pytest.raises(qj.JobError):
        spool.get("../../etc/passwd")


# --- stop / continue, and the controls of a worker --------------------------------------------


def test_a_held_job_is_not_claimed_until_continued(spool) -> None:
    j = study_job(spool)
    assert spool.hold(j["id"])["held"] is True
    assert spool.claim(GPU) is None
    spool.resume(j["id"])
    assert spool.claim(GPU)["id"] == j["id"]


def test_stopping_a_running_job_asks_the_worker_and_keeps_it_held_after_release(spool) -> None:
    j = study_job(spool)
    spool.claim(GPU)
    spool.hold(j["id"])
    assert spool.heartbeat(j["id"], "gpu-a") == {"cancel": False, "hold": True}
    spool.release(j["id"], "gpu-a", "stopped by request")
    job = spool.get(j["id"])
    assert job["state"] == "queued" and job["held"] is True and job["hold_requested"] is False
    assert spool.claim(GPU) is None


def test_continue_before_the_worker_reacted_withdraws_the_stop(spool) -> None:
    j = study_job(spool)
    spool.claim(GPU)
    spool.hold(j["id"])
    spool.resume(j["id"])
    assert spool.heartbeat(j["id"], "gpu-a")["hold"] is False


def test_a_finished_job_cannot_be_stopped(spool) -> None:
    j = study_job(spool)
    spool.cancel(j["id"])
    with pytest.raises(qj.JobError, match="already"):
        spool.hold(j["id"])


def test_a_paused_worker_gets_nothing_and_others_still_do(spool) -> None:
    study_job(spool)
    spool.set_control("gpu-a", paused=True)
    assert spool.claim(GPU) is None
    assert spool.claim({**GPU, "name": "gpu-b"}) is not None
    assert spool.control("gpu-a") == {"paused": True, "threads": None}
    spool.set_control("gpu-a", paused=False)
    assert spool.control("gpu-a")["paused"] is False


def test_thread_control_is_kept_and_can_be_taken_back(spool) -> None:
    spool.set_control("pc", threads=6)
    spool.set_control("pc", paused=True)  # the other setting stays
    assert spool.control("pc") == {"paused": True, "threads": 6}
    spool.set_control("pc", threads=None)
    assert spool.control("pc") == {"paused": True, "threads": None}


@pytest.mark.parametrize("kw", [{"threads": 0}, {"threads": "6"}, {"threads": True}, {"paused": 1}])
def test_bad_worker_controls_are_refused(spool, kw) -> None:
    with pytest.raises(qj.JobError):
        spool.set_control("pc", **kw)


def test_worker_names_cannot_escape_the_spool(spool) -> None:
    with pytest.raises(qj.JobError):
        spool.set_control("../x", paused=True)


# --- failed jobs wait for a decision -----------------------------------------------------------


def failed_job(s: qj.Spool, title: str = "bad") -> dict:
    job = s.submit(kind="study", needs="gpu-hip-mixed", study="s", title=title, first=True)
    assert s.claim(GPU)["id"] == job["id"]
    return s.finish(job["id"], "gpu-a", "failed", 1, "exit 1")


def test_a_failed_job_is_listed_until_decided_and_only_once(tmp_path):
    s = qj.Spool(tmp_path)
    job = failed_job(s)
    assert [j["id"] for j in s.failed()] == [job["id"]]
    with pytest.raises(qj.JobError, match="say why"):
        s.triage(job["id"], "close", "  ")
    s.triage(job["id"], "close", "not needed", by="me")
    assert s.failed() == [] and s.get(job["id"])["triage"]["by"] == "me"
    with pytest.raises(qj.JobError, match="already decided"):
        s.triage(job["id"], "requeue", "again")


def test_ok_releases_the_jobs_that_wait_and_close_does_not(tmp_path):
    s = qj.Spool(tmp_path)
    a, b = failed_job(s, "a"), failed_job(s, "b")
    child = s.submit(kind="study", needs="gpu-hip-mixed", study="c", after=[a["id"], b["id"]])
    s.triage(a["id"], "ok", "output complete")
    s.triage(b["id"], "close", "no")
    assert s.get(child["id"])["after"] == [b["id"]] and s.claim(GPU) is None
    c = failed_job(s, "c")
    child2 = s.submit(kind="study", needs="gpu-hip-mixed", study="d", after=[c["id"]])
    s.triage(c["id"], "ok", "output complete")
    assert s.claim(GPU)["id"] == child2["id"]


def test_requeue_makes_a_fresh_copy_that_waiting_jobs_wait_for(tmp_path):
    s = qj.Spool(tmp_path)
    job = failed_job(s)
    child = s.submit(kind="study", needs="gpu-hip-mixed", study="c", after=[job["id"]])
    new = s.get(s.triage(job["id"], "requeue", "power cut", by="me")["triage"]["successor"])
    assert new["state"] == "queued" and new["retry_of"] == job["id"] and new["attempt"] == 2
    assert new["study"] == "s" and new["exit"] is None and new["triage"] is None
    assert s.get(child["id"])["after"] == [new["id"]]
    assert s.claim(GPU)["id"] == new["id"]
    s.finish(new["id"], "gpu-a", "done", 0, "")
    assert s.claim(GPU)["id"] == child["id"]


def test_requeue_ends_after_three_attempts(tmp_path):
    s = qj.Spool(tmp_path)
    job = failed_job(s)
    for _ in range(2):
        new = s.triage(job["id"], "requeue", "again")["triage"]["successor"]
        s.claim(GPU)
        job = s.finish(new, "gpu-a", "failed", 1, "")
    with pytest.raises(qj.JobError, match="open an issue"):
        s.triage(job["id"], "requeue", "again")
    with pytest.raises(qj.JobError, match="link"):
        s.triage(job["id"], "issue", "broken")
    s.triage(job["id"], "issue", "broken", issue="https://example.org/1")
    assert s.failed() == []
    fixed = s.submit(kind="study", needs="gpu-hip-mixed", study="s2")
    s.triage(job["id"], "requeue", "fixed", successor=fixed["id"])  # an issue can be decided again


def test_only_failed_jobs_are_triaged(tmp_path):
    s = qj.Spool(tmp_path)
    job = s.submit(kind="study", needs="cpu", study="s")
    with pytest.raises(qj.JobError, match="not failed"):
        s.triage(job["id"], "ok", "x")
    with pytest.raises(qj.JobError, match="verdict"):
        s.triage(job["id"], "maybe", "x")
