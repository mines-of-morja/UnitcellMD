"""Notification mails of the queue: one mail per finished job, with two PDFs (docs: notifications.md).

    ucmd_queue.py notify setup            # asks for the mail account, tests the login, saves it
    ucmd_queue.py notify report [--out D] # writes the two PDFs into a folder, sends nothing

The server runs a `Notifier`: it looks at the job spool every `PERIOD_S` and mails the jobs that
ended since notifications were switched on. Jobs that end between two looks, or while the mail
server was out of reach, share one mail. A mail that fails is tried again later, never dropped.

Two files, kept apart on purpose:
  - `<spool>/notify.json`: address, switch, what was sent. Set on the dashboard.
  - `~/.config/ucmd/smtp.toml` (mode 600): the account the mails are sent from, with its
    password. Only `notify setup` writes it; the dashboard and the HTTP API never see it.

Standard library only.
"""

from __future__ import annotations

import getpass
import json
import os
import re
import smtplib
import ssl
import threading
import time
import tomllib
from collections.abc import Callable
from email.message import EmailMessage
from email.utils import formatdate, make_msgid
from pathlib import Path

import qreport
from qjobs import JobError, Spool

NOTIFY_STATES = ("done", "failed")  # a cancelled job was ended by a person, who knows
PERIOD_S = 20.0
RETRY_S = (300.0, 900.0, 1800.0, 3600.0)  # after the 1st, 2nd, ... failure in a row
TIMEOUT_S = 30.0
EMAIL = re.compile(r"[^@\s<>,;\"]+@[A-Za-z0-9.-]+\.[A-Za-z0-9-]+")
SECURITY = ("starttls", "ssl", "none")  # none: only for a mail server on this machine
HOSTS = {  # mail address domain -> server, port (all with STARTTLS)
    "gmail.com": ("smtp.gmail.com", 587),
    "googlemail.com": ("smtp.gmail.com", 587),
    "gmx.de": ("mail.gmx.net", 587),
    "gmx.net": ("mail.gmx.net", 587),
    "web.de": ("smtp.web.de", 587),
    "posteo.de": ("posteo.de", 587),
}


class NotifyError(JobError):
    """Notifications cannot do what was asked; the message is for the user."""


# --- the mail account -----------------------------------------------------------------------


def load_smtp(path: Path) -> dict:
    try:
        doc = tomllib.loads(path.read_text())
    except FileNotFoundError:
        raise NotifyError(
            "no mail account yet: run `python3 tools/queue/ucmd_queue.py notify setup`"
        ) from None
    except (OSError, tomllib.TOMLDecodeError) as exc:
        raise NotifyError(f"{path.name} cannot be read: {exc}") from None
    doc = {"port": 587, "security": "starttls", "user": "", "password": "", **doc}
    doc.setdefault("from", doc["user"])
    if not doc.get("host") or not EMAIL.fullmatch(str(doc["from"])):
        raise NotifyError(f"{path.name} needs `host` and an address in `from` (or `user`)")
    if doc["security"] not in SECURITY:
        raise NotifyError(f"{path.name}: security must be one of {SECURITY}")
    return doc


def connect(acc: dict) -> smtplib.SMTP:
    """A logged-in connection. TLS certificates are checked."""
    tls = ssl.create_default_context()
    if acc["security"] == "ssl":
        smtp = smtplib.SMTP_SSL(acc["host"], acc["port"], timeout=TIMEOUT_S, context=tls)
    else:
        smtp = smtplib.SMTP(acc["host"], acc["port"], timeout=TIMEOUT_S)
    try:
        if acc["security"] == "starttls":
            smtp.starttls(context=tls)
        if acc["user"]:
            smtp.login(acc["user"], acc["password"])
    except BaseException:
        smtp.close()
        raise
    return smtp


def explain(exc: Exception, acc: dict) -> str:
    if isinstance(exc, smtplib.SMTPAuthenticationError):
        hint = (
            " (Gmail needs an app password, not the normal one)" if "gmail" in acc["host"] else ""
        )
        return f"{acc['host']} refused the login of {acc['user']}{hint}"
    if isinstance(exc, smtplib.SMTPRecipientsRefused):
        return f"{acc['host']} refused the recipient address"
    return f"{acc['host']}: {type(exc).__name__}: {exc}"


def send(path: Path, to: str, subject: str, body: str, pdfs: dict[str, bytes]) -> None:
    acc = load_smtp(path)
    msg = EmailMessage()
    msg["Subject"], msg["From"], msg["To"] = " ".join(subject.split())[:150], acc["from"], to
    msg["Date"], msg["Message-ID"] = formatdate(localtime=True), make_msgid(domain="ucmd-queue")
    msg.set_content(body)
    for name, data in pdfs.items():
        msg.add_attachment(data, maintype="application", subtype="pdf", filename=name)
    try:
        smtp = connect(acc)
    except (OSError, smtplib.SMTPException) as exc:
        raise NotifyError(explain(exc, acc)) from None
    try:
        smtp.send_message(msg)
    except (OSError, smtplib.SMTPException) as exc:
        raise NotifyError(explain(exc, acc)) from None
    finally:
        smtp.close()


# --- what the mails say ---------------------------------------------------------------------


def last_finished(jobs: list[dict], kind: str) -> dict | None:
    """The last finished job on a `gpu...` or `cpu...` resource tag."""
    ended = [j for j in jobs if j["state"] in NOTIFY_STATES and j["needs"].split("-")[0] == kind]
    return max(ended, key=lambda j: j["finished"], default=None)


class Reporter:
    """Makes the mail (subject, text, PDFs) from the spool and the dashboard state."""

    def __init__(self, spool: Spool, studies: Path, state: Callable, work: Callable) -> None:
        self.spool, self.studies, self.state, self.work = spool, studies, state, work

    def mail(self, finished: list[dict], test: bool = False) -> tuple[str, str, dict[str, bytes]]:
        state, jobs, now = self.state(), self.spool.jobs(), time.time()
        node = state.get("node", "queue")
        cache: dict = {}

        def work(study: str, runs: list[str] | None) -> list[dict]:
            if study not in cache:
                cache[study] = self.work(self.studies / study)
            return [r for r in cache[study] if runs is None or r["id"] in runs]

        workers = sorted(  # the GPU first: it is what must not stand idle
            state.get("workers", []), key=lambda w: not any("gpu" in p for p in w["provides"])
        )
        lanes, waiting = qreport.forecast(jobs, workers, state, work, now)
        lines = [qreport.lane_line(lane, now) for lane in lanes] or ["no computer is connected"]
        failed = sum(j["state"] == "failed" for j in finished)
        if test:
            subject = "test mail"
        elif len(finished) == 1:
            subject = f"{finished[0]['state']}: {finished[0]['title']}"
        else:
            subject = f"{len(finished)} jobs finished" + (f", {failed} FAILED" if failed else "")
        body = []
        if test:
            body += ["This is a test: the last finished GPU job and the last finished CPU job.", ""]
        for j in finished:
            body.append(f"{j['state'].upper():7s} {j['title']}")
            body.append(
                f"        {j['needs']}, ended {qreport.local(qreport.epoch(j['finished']))}, "
                f"{qreport.dur(qreport.run_time(j))} after its last start; {j.get('note') or ''}"
            )
        body += ["", "How long the queue lasts (rough estimate):", *(f"  {ln}" for ln in lines)]
        if waiting:
            body += ["", "Queued, but will not start:"]
            body += [f"  {j['title']}: {why}" for j, why in waiting]
        open_failures = len(self.spool.failed())
        if open_failures:
            body += ["", f"Failed jobs nobody has looked at yet: {open_failures}"]
        body += [
            "",
            "Attached: the job report and the queue outlook.",
            f"-- UnitcellMD queue, {node}",
        ]
        pdfs = {
            "finished-jobs.pdf": qreport.jobs_pdf(
                finished, jobs, self.spool.root, self.studies, work, node
            ),
            "queue-outlook.pdf": qreport.queue_pdf(lanes, waiting, state, node, now),
        }
        return f"[UnitcellMD queue] {subject}", "\n".join(body) + "\n", pdfs


# --- the notifier ---------------------------------------------------------------------------


class Notifier:
    def __init__(self, spool: Spool, smtp: Path, reporter: Reporter) -> None:
        self.spool, self.smtp, self.reporter = spool, smtp, reporter
        self.path = spool.root / "notify.json"
        self.lock = threading.Lock()  # the file: read, change, write
        self.sending = threading.Lock()  # one mail at a time
        self.next_try = 0.0
        self.failures = 0
        self.error: str | None = None

    def settings(self) -> dict:
        doc = {"email": "", "enabled": False, "since_ts": None, "sent": [], "last_sent": None}
        try:
            doc.update(json.loads(self.path.read_text()))
        except FileNotFoundError:
            pass
        except (OSError, ValueError) as exc:  # never guess what was sent
            raise NotifyError(f"{self.path.name} cannot be read: {exc}") from None
        return doc

    def _save(self, doc: dict) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(doc, indent=2) + "\n")
        os.replace(tmp, self.path)

    def configure(self, email: str | None = None, enabled: bool | None = None) -> dict:
        """Sets address and switch. Switching on starts now: earlier jobs are not mailed."""
        with self.lock:
            doc = self.settings()
            if email is not None:
                email = email.strip() if isinstance(email, str) else "?"
                if email and not EMAIL.fullmatch(email):
                    raise NotifyError("this is not an email address")
                doc["email"] = email
            if enabled is not None:
                if not isinstance(enabled, bool):
                    raise NotifyError("enabled must be true or false")
                if enabled and not doc["enabled"]:
                    doc.update(since_ts=int(time.time()), sent=[])
                doc["enabled"] = enabled
            if doc["enabled"] and not doc["email"]:
                raise NotifyError("enter an email address first")
            self._save(doc)
            self.next_try, self.failures, self.error = 0.0, 0, None
        return self.view()

    def due(self, doc: dict) -> list[dict]:
        """Jobs that ended since the switch was set and were not mailed yet, oldest first."""
        if not doc["enabled"] or not doc["email"] or doc["since_ts"] is None:
            return []
        ended = [
            j
            for j in self.spool.jobs()
            if j["state"] in NOTIFY_STATES
            and j["id"] not in doc["sent"]
            and (qreport.epoch(j["finished"]) or 0) >= doc["since_ts"]
        ]
        return sorted(ended, key=lambda j: j["finished"])

    def view(self) -> dict:
        """What the dashboard shows; nothing secret."""
        doc = self.settings()
        try:
            account, problem = load_smtp(self.smtp)["from"], None
        except NotifyError as exc:
            account, problem = None, str(exc)
        return {
            "email": doc["email"],
            "enabled": doc["enabled"],
            "since_ts": doc["since_ts"],
            "last_sent": doc["last_sent"],
            "waiting": len(self.due(doc)),
            "account": account,
            "account_problem": problem,
            "error": self.error,
            "next_try_ts": self.next_try or None,
        }

    def _deliver(self, to: str, finished: list[dict], test: bool = False) -> str:
        subject, body, pdfs = self.reporter.mail(finished, test)
        send(self.smtp, to, subject, body, pdfs)
        return subject

    def send_test(self) -> dict:
        """The last finished GPU job and the last finished CPU job, to the saved address. Works
        with the switch off, and does not count as having reported these jobs."""
        doc = self.settings()
        if not doc["email"]:
            raise NotifyError("enter an email address first")
        jobs = self.spool.jobs()
        finished = [j for kind in ("gpu", "cpu") if (j := last_finished(jobs, kind))]
        if not finished:
            raise NotifyError("no job has finished yet, so there is nothing to report")
        with self.sending:
            self._deliver(doc["email"], finished, test=True)
        self.next_try, self.failures, self.error = 0.0, 0, None  # the account works: catch up now
        return {"ok": True, "to": doc["email"], "jobs": [j["title"] for j in finished]}

    def tick(self) -> bool:
        """One look: mails what is due. True if a mail went out."""
        if time.time() < self.next_try:
            return False
        with self.sending:
            doc = self.settings()
            finished = self.due(doc)
            if not finished:
                return False
            subject = self._deliver(doc["email"], finished)
            with self.lock:
                doc = self.settings()
                doc["sent"] += [j["id"] for j in finished]
                doc["last_sent"] = {"ts": time.time(), "subject": subject}
                self._save(doc)
            self.failures, self.error = 0, None
        return True

    def loop(self, log: Callable[[str], None] = print) -> None:
        while True:
            try:
                if self.tick():
                    log("notify: mail sent")
            except Exception as exc:  # noqa: BLE001  # reporting must outlive any single fault
                wait = RETRY_S[min(self.failures, len(RETRY_S) - 1)]
                self.failures += 1
                self.next_try = time.time() + wait
                self.error = str(exc) if isinstance(exc, NotifyError) else repr(exc)
                log(f"notify: {self.error}; next try in {wait / 60:.0f} min")
            time.sleep(PERIOD_S)


# --- set up the account ---------------------------------------------------------------------


def setup(path: Path) -> int:
    """Asks for the account, tests the login, writes `path` (mode 600). Sends no mail."""
    print("The account the queue sends its mails FROM (the address they go TO is set on the")
    print("dashboard, tab Notifications; it may be the same one).\n")
    user = input("Email address of the account: ").strip()
    if not EMAIL.fullmatch(user):
        print("this is not an email address")
        return 1
    host, port = HOSTS.get(user.rpartition("@")[2].lower(), ("", 587))
    host = input(f"SMTP server [{host}]: ").strip() or host
    port = int(input(f"Port [{port}]: ").strip() or port)
    if "gmail" in host:
        print(
            "\nGmail needs an app password (16 letters): https://myaccount.google.com/apppasswords"
        )
        print("(2-step verification must be on). It can be revoked there at any time.")
    password = getpass.getpass("Password (not shown): ")
    if "gmail" in host:
        password = password.replace(" ", "").replace("\xa0", "")  # shown in groups of four
    acc = {
        "host": host, "port": port, "security": "ssl" if port == 465 else "starttls",
        "user": user, "password": password, "from": user,
    }  # fmt: skip
    try:
        connect(acc).close()
    except (OSError, smtplib.SMTPException) as exc:
        print(f"\nThe login failed, nothing was saved: {explain(exc, acc)}")
        return 1
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.unlink(missing_ok=True)
    with os.fdopen(os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "w") as f:
        f.write(
            "# mail account of the queue notifications; written by `ucmd_queue.py notify setup`\n"
        )
        f.writelines(f"{k} = {json.dumps(v)}\n" for k, v in acc.items())  # JSON strings are TOML
    os.replace(tmp, path)
    print(f"\nThe login works. Saved in {path} (readable only by you).")
    print("Next: dashboard, tab Notifications: enter the address and press Send test mail.")
    return 0
