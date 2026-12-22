"""The PDF reports of the notification mails (docs: notifications.md): finished jobs, and how
long the queue keeps the computers busy.

    jobs_pdf(jobs, ...)   one short section per finished job: times, runs, end of its log
    queue_pdf(...)        per worker: what runs, what follows, until when (a rough estimate)

Pure functions of the job list and the dashboard state; nothing here changes a job or sends
anything. Standard library only, so the PDF is written by hand: the built-in fonts Helvetica and
Courier, which know Latin-1 only (see `latin`).

Units: s (durations), epoch s (points in time); shown in local time.
"""

from __future__ import annotations

import re
import statistics
import time
import unicodedata
import zlib
from collections.abc import Callable
from datetime import datetime
from pathlib import Path

from qjobs import ACTIVE

LOG_LINES = 25
FALLBACK_S = 3600.0  # a job without any earlier job to compare with
TRIVIAL_S = 60.0  # jobs shorter than this say nothing about an unknown job

# --- text -----------------------------------------------------------------------------------

GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "eps", "ζ": "zeta", "η": "eta",
    "θ": "theta", "κ": "kappa", "λ": "lambda", "μ": "mu", "ν": "nu", "ξ": "xi", "π": "pi",
    "ρ": "rho", "σ": "sigma", "τ": "tau", "φ": "phi", "χ": "chi", "ψ": "psi", "ω": "omega",
    "Δ": "Delta", "Σ": "Sigma", "Ω": "Omega",
}  # fmt: skip
PLAIN = {"−": "-", "–": "-", "—": "-", "‐": "-", "‑": "-", "→": "->", "≤": "<=", "≥": ">=",
         "≈": "~", "…": "...", "’": "'", "‘": "'", "“": '"', "”": '"', "⁻": "-", "⁺": "+",
         "₋": "-", "₊": "+", "\t": "    "}  # fmt: skip
ANSI = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]")


def latin(text: object) -> str:
    """`text` in the characters the built-in PDF fonts have: Li⁺ -> Li+, η -> eta, 中 -> ?"""
    out = []
    for c in ANSI.sub("", str(text)):
        c = PLAIN.get(c) or GREEK.get(c) or c
        if any(ord(x) > 255 for x in c):
            c = unicodedata.normalize("NFKD", c)
        out += [x if 32 <= ord(x) < 127 or 160 <= ord(x) < 256 else "?" for x in c
                if x >= " " and not unicodedata.combining(x)]  # fmt: skip
    return "".join(out)


def epoch(iso: str | None) -> float | None:
    if not iso:
        return None
    return datetime.fromisoformat(iso).timestamp()


def local(t: float | None) -> str:
    return datetime.fromtimestamp(t).strftime("%a %d %b %H:%M") if t is not None else "-"


def dur(s: float | None) -> str:
    if s is None:
        return "-"
    minutes = round(max(0.0, s) / 60)
    if s < 90:
        return f"{max(0, round(s))} s"
    if minutes < 60:
        return f"{minutes} min"
    if minutes < 48 * 60:
        return f"{minutes // 60} h {minutes % 60:02d} min"
    hours = round(minutes / 60)
    return f"{hours // 24} days {hours % 24} h"


# --- PDF ------------------------------------------------------------------------------------

# Helvetica, characters 32 to 126, in 1/1000 of the font size (Adobe font metrics)
_WIDTHS = [
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556,
    556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667,
    611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667,
    667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500,
    222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584,
]  # fmt: skip
FONTS = {"text": "F1", "bold": "F2", "mono": "F3"}
BLACK, GREY, RED, GREEN = (0.11, 0.14, 0.19), (0.40, 0.44, 0.49), (0.70, 0.15, 0.12), (0.1, 0.5, 0.3)  # fmt: skip


def text_width(text: str, size: float, font: str = "text") -> float:
    if font == "mono":
        return 0.6 * size * len(text)
    units = sum(_WIDTHS[ord(c) - 32] if 32 <= ord(c) < 127 else 556 for c in text)
    return units * size / 1000 * (1.07 if font == "bold" else 1.0)


def wrap(text: str, width: float, size: float, font: str = "text") -> list[str]:
    """Lines no wider than `width`; a word that is too long is broken."""
    lines, line = [], ""
    for word in re.findall(r"\s*\S+", text):
        if not line:
            word = word.lstrip() if lines else word
        if text_width(line + word, size, font) <= width:
            line += word
            continue
        if line:
            lines.append(line)
        line = word.lstrip() if lines else word
        while text_width(line, size, font) > width and len(line) > 1:
            n = len(line) - 1
            while n > 1 and text_width(line[:n], size, font) > width:
                n -= 1
            lines.append(line[:n])
            line = line[n:]
    return [*lines, line] if line or not lines else lines


def escaped(text: str) -> str:
    return text.replace("\\", r"\\").replace("(", r"\(").replace(")", r"\)")


def show(x: float, y: float, text: str, size: float, font: str, color) -> str:
    """The PDF operators that write one line of text at (x, y)."""
    r, g, b = color
    return f"{r} {g} {b} rg BT /{FONTS[font]} {size} Tf {x:.1f} {y:.1f} Td ({escaped(text)}) Tj ET"


class Pdf:
    """A4 pages of text, filled from the top; a new page starts when one is full."""

    W, H, M = 595.0, 842.0, 50.0

    def __init__(self, title: str) -> None:
        self.title = latin(title)
        self.pages: list[list[str]] = []
        self.new_page()

    def new_page(self) -> None:
        self.pages.append([])
        self.y = self.H - self.M

    def need(self, height: float) -> None:
        if self.y - height < self.M:
            self.new_page()

    def _put(self, x: float, y: float, text: str, size: float, font: str, color) -> None:
        self.pages[-1].append(show(x, y, text, size, font, color))

    def text(self, text: object, size=9.5, font="text", color=BLACK, after=2.0) -> None:
        for line in wrap(latin(text), self.W - 2 * self.M, size, font):
            self.need(size * 1.3)
            self.y -= size * 1.3
            self._put(self.M, self.y, line, size, font, color)
        self.y -= after

    def heading(self, text: object, size=12.5, color=BLACK, keep=60.0) -> None:
        if self.y < self.H - self.M:
            self.need(size * 1.3 + keep)  # not alone at the foot of a page
            if self.y < self.H - self.M:
                self.y -= 9
        self.text(text, size, "bold", color, after=3)

    def rule(self) -> None:
        self.y -= 4
        self.pages[-1].append(
            f"0.85 0.87 0.9 RG 0.7 w {self.M} {self.y:.1f} m {self.W - self.M} {self.y:.1f} l S"
        )
        self.y -= 4

    def table(self, widths: list[float], rows: list[list[object]], size=8.5, head=True) -> None:
        """`widths` as shares of the page; cells wrap. The first row is the header (if `head`)."""
        total = (self.W - 2 * self.M) / sum(widths)
        cols = [w * total for w in widths]
        for i, row in enumerate(rows):
            font = "bold" if head and i == 0 else "text"
            color = GREY if head and i == 0 else BLACK
            cells = [
                wrap(latin("" if c is None else c), w - 6, size, font)
                for c, w in zip(row, cols, strict=True)
            ]
            height = max(len(c) for c in cells) * size * 1.25 + 4
            self.need(height)
            x = self.M
            for lines, w in zip(cells, cols, strict=True):
                for k, line in enumerate(lines):
                    self._put(x, self.y - size * (1 + 1.25 * k), line, size, font, color)
                x += w
            self.y -= height
            self.pages[-1].append(
                f"0.87 0.89 0.91 RG 0.5 w {self.M} {self.y + 1:.1f} m "
                f"{self.W - self.M} {self.y + 1:.1f} l S"
            )
        self.y -= 4

    def bytes(self) -> bytes:
        objs: list[bytes] = [b"", b""]  # 1 catalog and 2 page tree, filled in below
        for base in ("Helvetica", "Helvetica-Bold", "Courier"):
            objs.append(
                f"<< /Type /Font /Subtype /Type1 /BaseFont /{base} "
                "/Encoding /WinAnsiEncoding >>".encode()
            )
        kids = []
        for n, page in enumerate(self.pages, 1):
            foot = f"{self.title}  -  page {n} of {len(self.pages)}"
            footer = show(self.M, 28, foot, 7.5, "text", GREY)
            data = zlib.compress("\n".join([*page, footer]).encode("latin-1"))
            objs.append(
                b"<< /Length %d /Filter /FlateDecode >>\nstream\n" % len(data)
                + data
                + b"\nendstream"
            )
            objs.append(
                f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {self.W:.0f} {self.H:.0f}] "
                f"/Contents {len(objs)} 0 R /Resources << /Font << /F1 3 0 R /F2 4 0 R "
                "/F3 5 0 R >> >> >>".encode()
            )
            kids.append(len(objs))
        objs[0] = b"<< /Type /Catalog /Pages 2 0 R >>"
        refs = " ".join(f"{k} 0 R" for k in kids)
        objs[1] = f"<< /Type /Pages /Kids [{refs}] /Count {len(kids)} >>".encode()
        objs.append(b"<< /Title (" + escaped(self.title).encode("latin-1") + b") >>")
        out, offsets = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n"), []
        for n, obj in enumerate(objs, 1):
            offsets.append(len(out))
            out += b"%d 0 obj\n" % n + obj + b"\nendobj\n"
        xref = len(out)
        out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objs) + 1)
        out += b"".join(b"%010d 00000 n \n" % o for o in offsets)
        out += b"trailer\n<< /Size %d /Root 1 0 R /Info %d 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (
            len(objs) + 1, len(objs), xref,
        )  # fmt: skip
        return bytes(out)


# --- finished jobs --------------------------------------------------------------------------


def run_time(job: dict) -> float | None:
    """Seconds from the (last) start to the end. A job that was given back to the queue in
    between (stop, reboot) counts from its last start only."""
    a, b = epoch(job.get("claimed_at")), epoch(job.get("finished"))
    return b - a if a is not None and b is not None else None


def what(job: dict) -> str:
    if job.get("study"):
        return f"study {job['study']}"
    return " ".join(job.get("argv") or [])


def log_path(job: dict, spool: Path, studies: Path) -> Path:
    if job.get("study"):
        return studies / job["study"] / "logs" / f"worker-{job['id']}.log"
    return spool / "logs" / f"{job['id']}.log"


def log_tail(path: Path, n: int = LOG_LINES) -> list[str]:
    """The last `n` lines of a log; a log that cannot be read is said so, not left out."""
    try:
        with path.open("rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 16384))
            text = f.read().decode("utf-8", "replace")
    except OSError as exc:
        return [f"(no log on this computer: {exc.strerror})"]
    lines = [ln.rstrip()[:400] for ln in text.splitlines() if ln.strip()]
    return lines[-n:] or ["(the log is empty)"]


def _num(value: object, digits: int) -> str:
    return f"{value:.{digits}f}" if isinstance(value, int | float) else "-"


def job_section(
    pdf: Pdf, job: dict, jobs: list[dict], spool: Path, studies: Path, work: Callable
) -> None:
    ok = job["state"] == "done"
    pdf.heading(f"{job['title']}: {job['state']}", color=GREEN if ok else RED)
    rows = [
        ["job", f"{job['id']}  ({job['kind']}, needs {job['needs']})"],
        ["what", what(job)[:500]],
        ["ran on", job.get("claimed_by") or "-"],
        ["started", local(epoch(job.get("claimed_at")))],
        [
            "finished",
            f"{local(epoch(job.get('finished')))}  ({dur(run_time(job))} after its last start)",
        ],
        ["result", job.get("note") or f"exit {job.get('exit')}"],
    ]
    if job.get("requeued"):
        rows.append(["requeued", f"{job['requeued']}x (its computer stopped answering)"])
    if not ok:
        stuck = [j["title"] for j in jobs if j["state"] == "queued" and job["id"] in j["after"]]
        if stuck:
            rows.append(["blocks", "can no longer start: " + "; ".join(stuck)])
    pdf.table([1, 6], rows, head=False)
    if job.get("study"):
        runs = work(job["study"], job.get("runs"))
        table = [["run", "state", "time / ns", "T / K", "p / bar", "density / g/cm3", "took"]]
        for r in runs[:30]:
            s = r.get("summary") or {}
            ps = s.get("last_time_ps", r.get("time_ps"))
            table.append(
                [
                    r["id"],
                    r["state"],
                    _num(ps / 1000 if ps is not None else None, 2),
                    _num((s.get("temperature_K") or {}).get("mean"), 1),
                    _num((s.get("pressure_bar") or {}).get("mean"), 0),
                    _num(r.get("density_g_cm3"), 4),
                    dur(r.get("wall_s")),
                ]
            )
        if runs:
            pdf.table([3.2, 0.9, 1, 0.8, 0.8, 1.5, 1.3], table)
            pdf.text(
                "T, p: mean over the second half of the run, not an analysis.", 7.5, color=GREY
            )
        if len(runs) > 30:
            pdf.text(f"... and {len(runs) - 30} more runs", 8, color=GREY)
    pdf.text("End of its log", 8.5, "bold", GREY, after=1)
    for line in log_tail(log_path(job, spool, studies)):
        pdf.text(line, 7, "mono", after=0)
    pdf.y -= 4


def jobs_pdf(
    finished: list[dict], jobs: list[dict], spool: Path, studies: Path, work: Callable, node: str
) -> bytes:
    pdf = Pdf(f"UnitcellMD queue: finished jobs, {local(time.time())}")
    pdf.text("Finished jobs", 17, "bold", after=2)
    pdf.text(f"{node}, {local(time.time())}", color=GREY)
    pdf.rule()
    for job in finished:
        job_section(pdf, job, jobs, spool, studies, work)
    return pdf.bytes()


# --- how long the queue lasts ---------------------------------------------------------------


# "~4 h", "about 20 min", "up to 43 h", "(under 1 h)", "2-3 days": what a submitter wrote into a
# title about the duration. A range counts with its upper end.
DURATION = re.compile(
    r"(?:~|≈|about|approx\.?|ca\.?|up to|under|<)\s*(\d+(?:\.\d+)?)"
    r"(?:\s*(?:-|–|to)\s*(\d+(?:\.\d+)?))?\s*(days?|d|hours?|h|minutes?|min)\b",
    re.IGNORECASE,
)
UNIT_S = {"d": 86400.0, "h": 3600.0, "m": 60.0}
NEAR, LIKE = 0.8, 0.5  # command similarity: nearly the same command, a similar one


def title_duration(title: str | None) -> float | None:
    """Seconds that a title states as the job's duration, or None."""
    m = DURATION.search(title or "")
    if not m:
        return None
    return float(m.group(2) or m.group(1)) * UNIT_S[m.group(3)[0].lower()]


def command_words(job: dict) -> set[str]:
    """The words of a command, with paths cut to their part from the repository's top folders, so
    that the same script run from another worktree (../UnitcellMD-x/tools/..., /home/.../studies/...)
    counts as the same."""
    words = set()
    for word in job.get("argv") or []:
        if "/" in word:
            cut = [word.find(r) for r in ("tools/", "studies/", "local/", "validation/")]
            cut = [i for i in cut if i >= 0]
            word = word[min(cut) :] if cut else word.rsplit("/", 1)[-1]
        words.add(word)
    return words


def similarity(a: dict, b: dict) -> float:
    """Share of command words two jobs have in common (0 to 1)."""
    wa, wb = command_words(a), command_words(b)
    return len(wa & wb) / len(wa | wb) if wa | wb else 0.0


def steps_per_s(job: dict, jobs: list[dict], work: Callable) -> tuple[float, str] | None:
    """MD steps per second from finished runs: of the same study, else of the last studies on
    the same resource tag (other box sizes: a factor of 2 or more is possible)."""

    def rates(study: str) -> list[float]:
        return [
            r["steps"] / r["wall_s"]
            for r in work(study, None)
            if r["state"] == "done" and r.get("steps") and (r.get("wall_s") or 0) > TRIVIAL_S
        ]

    own = rates(job["study"])
    if own:
        return statistics.median(own), "speed of this study's finished runs"
    others: list[str] = []
    for j in sorted(jobs, key=lambda j: j.get("finished") or "", reverse=True):
        same_tag = j["state"] == "done" and j.get("study") and j["needs"] == job["needs"]
        if same_tag and j["study"] not in others:
            others.append(j["study"])
    pool = [r for s in others[:4] for r in rates(s)]
    return (statistics.median(pool), "speed of the last studies") if pool else None


def estimate(
    job: dict, jobs: list[dict], state: dict, work: Callable, now: float
) -> tuple[float, str]:
    """(remaining seconds, what that is based on) of a queued or running job."""
    if job.get("study"):
        runs = [r for r in work(job["study"], job.get("runs")) if r["state"] != "done"]
        left = [max(0, r["steps"] - (r.get("step") or 0)) for r in runs if r.get("steps")]
        live = next((r for r in state.get("running", [])
                     if r["study"] == job["study"] and r.get("eta_s")), None)  # fmt: skip
        if live and live["steps"] > live["step"]:
            rate = (live["steps"] - live["step"]) / live["eta_s"], "its present speed"
        else:
            rate = steps_per_s(job, jobs, work)
        if left and len(left) == len(runs) and rate:
            return sum(left) / rate[0], rate[1]
    elapsed = 0.0
    if job["state"] in ACTIVE:
        elapsed = max(0.0, now - (epoch(job.get("claimed_at")) or now))
    done = [j for j in jobs if j["state"] == "done" and j["kind"] == job["kind"]]
    tag = job["needs"].split("-")[0]
    near: list[dict] = []
    like: list[dict] = []
    if not job.get("study"):
        # The finished commands most like this one: measured times of the same series first.
        scored = [(similarity(job, j), j) for j in done if j["needs"].split("-")[0] == tag]
        best = max((sc for sc, _ in scored), default=0.0)
        near = [j for sc, j in scored if sc >= NEAR and sc == best]
        like = [j for sc, j in scored if LIKE <= sc == best < NEAR]
    stated = title_duration(job.get("title"))
    pools = [
        (near, "earlier job(s) with nearly the same command", False),
        (None, "the duration in its title", False),
        (like, "similar earlier command(s)", True),
        ([j for j in done if j["needs"].split("-")[0] == tag], f"finished {tag} job(s)", True),
    ]
    for pool, name, skip_trivial in pools:
        if pool is None:
            if stated is not None and stated > elapsed:
                return stated - elapsed, f"guess: {name}"
            continue
        times = [t for j in pool if (t := run_time(j)) is not None]
        if skip_trivial:
            times = [t for t in times if t >= TRIVIAL_S]
        longer = [t for t in times if t > elapsed]
        if longer:
            return statistics.median(longer) - elapsed, f"guess: from {len(longer)} {name}"
    if elapsed:
        return elapsed / 2, "guess: longer than every earlier job"
    return FALLBACK_S, "guess: nothing to compare with"


def forecast(jobs: list[dict], workers: list[dict], state: dict, work: Callable, now: float):
    """Plays the queue forward with the workers' own rule (priority, then submit order; `after`;
    one driver per study). Returns (lanes, waiting): per worker the jobs with start, end and
    basis, and the queued jobs that never start, with the reason."""
    by_id = {j["id"]: j for j in jobs}
    end: dict[str, float] = {j["id"]: -1.0 for j in jobs if j["state"] == "done"}
    lanes = [{"worker": w, "items": [], "free_at": now} for w in workers]

    def start(lane: dict, job: dict, t: float) -> None:
        left, basis = estimate(job, jobs, state, work, now)
        left = max(left, 60.0)
        end[job["id"]] = lane["free_at"] = t + left
        began = epoch(job.get("claimed_at")) if job["state"] in ACTIVE else t
        lane["items"].append({"job": job, "start": began, "end": t + left, "basis": basis})

    for lane in lanes:
        for j in jobs:
            if j["state"] in ACTIVE and j["claimed_by"] == lane["worker"]["name"]:
                start(lane, j, now)
    queued = [j for j in jobs if j["state"] == "queued" and not j.get("held")]
    queued.sort(key=lambda j: (-j["priority"], j.get("submitted_ts", 0.0), j["id"]))

    def usable(w: dict) -> bool:
        return bool(w.get("online")) and not (w.get("control") or {}).get("paused")

    def takes(w: dict, j: dict) -> bool:
        return j["needs"] in w.get("provides", []) and (
            j["kind"] != "command" or bool(w.get("allow_command"))
        )

    t = now
    while True:
        for lane in lanes:
            if lane["free_at"] > t or not usable(lane["worker"]):
                continue
            busy = {i["job"]["study"] for ln in lanes for i in ln["items"]
                    if i["job"].get("study") and i["end"] > t}  # fmt: skip
            job = next(
                (
                    j
                    for j in queued
                    if takes(lane["worker"], j)
                    and all(end.get(a, float("inf")) <= t for a in j["after"])
                    and not (j.get("study") and j["study"] in busy)
                ),
                None,
            )
            if job:
                queued.remove(job)
                start(lane, job, t)
        later = [e for e in end.values() if e > t]
        if not later:
            break
        t = min(later)

    waiting = [(j, "stopped (waits for Continue)") for j in jobs
               if j["state"] == "queued" and j.get("held")]  # fmt: skip
    for j in queued:
        bad = [by_id[a] for a in j["after"] if a in by_id and by_id[a]["state"] in ("failed", "cancelled")]  # fmt: skip
        gone = [a for a in j["after"] if a not in by_id]
        if bad:
            why = "waits for a job that did not succeed: " + "; ".join(
                f"{b['title']} ({b['state']})" for b in bad
            )
        elif gone:
            why = "waits for an unknown job: " + ", ".join(gone)
        elif not any(takes(w, j) for w in workers):
            why = f"no connected computer provides {j['needs']}"
        elif not any(takes(w, j) and usable(w) for w in workers):
            why = "its computer is freed or does not answer"
        else:
            why = "waits for a job that does not start"
        waiting.append((j, why))
    return lanes, waiting


def lane_name(worker: dict) -> str:
    kinds = {p.split("-")[0].upper() for p in worker.get("provides", [])}
    return f"{'/'.join(sorted(kinds)) or '?'} ({worker['name']})"


def lane_line(lane: dict, now: float) -> str:
    w = lane["worker"]
    note = ""
    if not w.get("online"):
        note = "; DOES NOT ANSWER"
    elif (w.get("control") or {}).get("paused"):
        note = "; freed, takes no job"
    if not lane["items"]:
        return f"{lane_name(w)}: nothing to do{note}"
    until = lane["free_at"]
    weak = sum(unrelated(i["basis"]) for i in lane["items"])
    if weak:
        note += (f"; {weak} of {len(lane['items'])} jobs have no comparable earlier job and no "
                 "duration in their title, so this can be far off")  # fmt: skip
    return f"{lane_name(w)}: busy until about {local(until)} (another {dur(until - now)}){note}"


def unrelated(basis: str) -> bool:
    """True for an estimate that rests on nothing like the job itself (only the median of all
    finished jobs of the resource, or nothing at all)."""
    return bool(re.search(r"finished \w+ job\(s\)$|nothing to compare|longer than every", basis))


def queue_pdf(lanes: list[dict], waiting: list, state: dict, node: str, now: float) -> bytes:
    pdf = Pdf(f"UnitcellMD queue: outlook, {local(now)}")
    pdf.text("Queue outlook", 17, "bold", after=2)
    pdf.text(f"{node}, {local(now)}. Rough estimates from the present speed and from earlier jobs; "
             "a job marked 'guess' can easily take several times as long or as short.",
             color=GREY)  # fmt: skip
    pdf.rule()
    for lane in lanes:
        pdf.text(lane_line(lane, now), 11, "bold", after=3)
    if not lanes:
        pdf.text("No computer is connected to the queue.", 11, "bold", RED)
    for lane in lanes:
        if not lane["items"]:
            continue
        pdf.heading(lane_name(lane["worker"]))
        rows: list[list[object]] = [["job", "start", "end (about)", "left / takes", "based on"]]
        for i in lane["items"]:
            job, running = i["job"], i["job"]["state"] in ACTIVE
            left = i["end"] - (now if running else i["start"])
            p = job.get("progress") or {}
            share = f", {100 * p['step'] / p['steps']:.0f} % of {p['run']}" if (
                running and p.get("step") and p.get("steps")) else ""  # fmt: skip
            rows.append(
                [
                    job["title"] + (f" (running{share})" if running else ""),
                    local(i["start"]),
                    local(i["end"]),
                    dur(left),
                    i["basis"],
                ]
            )
        pdf.table([3.4, 1.4, 1.4, 1.3, 2.2], rows)
    if waiting:
        pdf.heading("Queued, but will not start")
        pdf.table([2, 3], [["job", "why"], *[[j["title"], why] for j, why in waiting]])
    for error in state.get("errors", []):
        pdf.text(f"dashboard: {error}", 8, color=RED)
    return pdf.bytes()
