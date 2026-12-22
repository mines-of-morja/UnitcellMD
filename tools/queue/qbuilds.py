"""Which engine build a queue job runs on, and whether it writes the outputs the job asks for (#117).

The bridge of a GPU run (the OpenMM backend) is the source tree next to the `ucmd-openmm` executable
that the machine profile names, so the bridge follows the profile, not the `ucmd` binary
(docs/agents.md). From ucmd-engine#9 on, a bridge holds the closed list of the outputs it writes
(`OUTPUT_KEYS` in `openmm_backend.py`) and refuses every other key before the run starts. An older
bridge has no list and ignores what it does not know: `velocities = true` ended with exit status 0
and no velocity group (#117). For such a bridge, the ucmd-engine commit that added an output tells
whether the tree writes it (LEGACY_OUTPUTS).

A study job takes its outputs from `[run_template.output]` of study.toml and its build from the
tag's profile and `ucmd`. A command job's script may choose another build (its own machine.toml),
so its outputs and build are not judged here. Reads files and asks git; changes nothing.
"""

from __future__ import annotations

import ast
import os
import subprocess
import tomllib
from dataclasses import dataclass
from pathlib import Path

# The keys every OpenMM bridge has written since E3.7; `directory` is the top-level key of [output].
BASE_OUTPUTS = frozenset(
    {
        "trajectory.file",
        "trajectory.every",
        "trajectory.precision",
        "thermo.file",
        "thermo.every",
        "checkpoint.file",
        "checkpoint.every",
    }
)
# A bridge without OUTPUT_KEYS writes these only if its history contains the ucmd-engine commit.
LEGACY_OUTPUTS = {
    "trajectory.velocities": "2a4cc49",  # bridge: write trajectory velocities and forces
    "trajectory.forces": "2a4cc49",
    "thermo.pressure_molecular": "f291a40",  # thermo: opt-in column pressure_molecular_bar
    "thermo.pressure_tensor": "331bab7",  # the bridge's pressure tensor (V-1)
}

OK, AT_RISK, REFUSED, UNKNOWN, SCRIPT = "ok", "at risk", "refused", "unknown", "script"


def requested_outputs(output: dict | None) -> list[str]:
    """`table.key` for every key of an [output] table that asks for something; a key set to false
    asks for nothing. `directory` is left out; any other top-level key is listed as it is."""
    out = []
    if not isinstance(output, dict):
        return out
    for table, value in output.items():
        if table == "directory":
            continue
        if isinstance(value, dict):
            out += [f"{table}.{key}" for key, v in value.items() if v is not False]
        else:
            out.append(table)
    return sorted(out)


def bridge_dir(executable: Path) -> Path | None:
    """The bridge folder (it holds src/ucmd_bridge) of a `ucmd-openmm` executable: a docker wrapper
    in bridge/docker, or the entry point of the bridge's venv in bridge/.venv/bin."""
    for parent in list(executable.parents)[:4]:
        if (parent / "src" / "ucmd_bridge" / "openmm_backend.py").is_file():
            return parent
    return None


def output_keys(backend_py: Path) -> dict[str, tuple[str, ...]] | None:
    """OUTPUT_KEYS of a bridge's openmm_backend.py, read without importing it (no OpenMM needed);
    None if the file has no such list (a bridge from before ucmd-engine#9)."""
    tree = ast.parse(backend_py.read_text(), filename=str(backend_py))
    for node in tree.body:
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            targets, value = [node.target], node.value
        else:
            continue
        if any(isinstance(t, ast.Name) and t.id == "OUTPUT_KEYS" for t in targets):
            keys = ast.literal_eval(value)
            return {str(table): tuple(str(k) for k in ks) for table, ks in keys.items()}
    return None


def git(tree: Path, *args: str) -> subprocess.CompletedProcess:
    """git in `tree`; return code -1 if git cannot be run or does not answer in time."""
    try:
        return subprocess.run(
            ["git", "-C", str(tree), *args], capture_output=True, text=True, timeout=30, check=False
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return subprocess.CompletedProcess(args, -1, "", str(exc))


def git_head(tree: Path) -> str | None:
    r = git(tree, "rev-parse", "--short", "HEAD")
    return r.stdout.strip() if r.returncode == 0 else None


def git_contains(tree: Path, commit: str) -> bool | None:
    """True if HEAD of `tree` contains `commit`, False if not, None if git cannot tell."""
    r = git(tree, "merge-base", "--is-ancestor", commit, "HEAD")
    return {0: True, 1: False}.get(r.returncode)


@dataclass(frozen=True)
class Build:
    """What a profile runs: the CPU engine, or an OpenMM bridge with the outputs it writes."""

    backend: str  # "cpu", "openmm" or "?"
    bridge: Path | None = None
    commit: str | None = None
    writes: frozenset[str] | None = None  # None: cannot tell
    refuses_unknown: bool = False  # True for the CPU engine and for a bridge with OUTPUT_KEYS
    problem: str = ""

    def label(self) -> str:
        if self.backend == "cpu":
            return "CPU engine"
        if self.bridge is None:
            return f"OpenMM bridge not found ({self.problem})"
        kind = "output list" if self.refuses_unknown else "no output list"
        return f"bridge {self.bridge} ({self.commit or 'no git'}, {kind})"


def build_of_profile(profile: Path | None, legacy: dict[str, str] | None = None) -> Build:
    """The build a machine profile runs. No profile: the CPU engine (spec/run-config.md §4).
    `legacy`: output -> commit for bridges without OUTPUT_KEYS (default LEGACY_OUTPUTS)."""
    legacy = LEGACY_OUTPUTS if legacy is None else legacy
    if profile is None:
        return Build("cpu", refuses_unknown=True)
    try:
        doc = tomllib.loads(profile.read_text())
    except (OSError, tomllib.TOMLDecodeError) as exc:
        return Build("?", problem=f"profile {profile}: {exc}")
    if doc.get("backend", {}).get("kind") != "openmm":
        return Build("cpu", refuses_unknown=True)  # the Rust config refuses unknown keys
    exe = doc.get("executables", {}).get("ucmd-openmm")
    if not exe:
        return Build("openmm", problem=f"{profile} names no [executables] ucmd-openmm")
    bridge = bridge_dir(Path(exe).expanduser())
    if bridge is None:
        return Build("openmm", problem=f"no bridge source next to {exe}")
    commit = git_head(bridge)
    try:
        keys = output_keys(bridge / "src" / "ucmd_bridge" / "openmm_backend.py")
    except (OSError, SyntaxError, ValueError) as exc:
        return Build("openmm", bridge, commit, None, problem=f"cannot read its output list: {exc}")
    if keys is not None:
        writes = frozenset(f"{t}.{k}" for t, ks in keys.items() for k in ks)
        return Build("openmm", bridge, commit, writes, refuses_unknown=True)
    writes = set(BASE_OUTPUTS)
    for key, needed in legacy.items():
        has = git_contains(bridge, needed)
        if has is None:
            return Build(
                "openmm", bridge, commit, None, problem="no output list and no git history"
            )
        if has:
            writes.add(key)
    return Build("openmm", bridge, commit, frozenset(writes))


def judge(requested: list[str], build: Build) -> tuple[str, list[str]]:
    """(verdict, the requested outputs the build does not write)."""
    if build.backend == "cpu":
        return OK, []
    if build.writes is None:
        return UNKNOWN, list(requested)
    missing = [k for k in requested if k not in build.writes]
    if not missing:
        return OK, []
    return (REFUSED if build.refuses_unknown else AT_RISK), missing


def explain(verdict: str, missing: list[str]) -> str:
    what = ", ".join(missing)
    return {
        OK: "ok: the build writes every output asked for",
        AT_RISK: f"AT RISK: not written by this build: {what} (an old bridge may end with exit 0 "
        "without it, #117)",
        REFUSED: f"REFUSED: the bridge stops before the run starts: {what}",
        UNKNOWN: f"unknown: cannot tell whether the build writes {what or 'the outputs'}",
    }[verdict]


def expand(path: str | None) -> Path | None:
    return Path(path).expanduser() if path else None


def profile_of(settings: dict) -> Path | None:
    """The machine profile a job of this tag runs with: the tag's, else what `ucmd` takes without
    one (UCMD_MACHINE_PROFILE, else ~/.config/ucmd/machine.toml if it exists; spec/run-config.md
    §4). None: no profile, the CPU engine."""
    if settings.get("profile"):
        return expand(settings["profile"])
    if os.environ.get("UCMD_MACHINE_PROFILE"):
        return expand(os.environ["UCMD_MACHINE_PROFILE"])
    default = Path.home() / ".config" / "ucmd" / "machine.toml"
    return default if default.is_file() else None


def workers_for(cfg: dict, tag: str) -> list[tuple[str, dict]]:
    """(worker name, its settings for `tag`) of every local [[worker]] that provides the tag."""
    return [
        (w.get("name", "worker"), dict(w.get("tags", {}).get(tag, {})))
        for w in cfg.get("worker", [])
        if tag in w.get("provides", [])
    ]


def study_outputs(studies_dir: Path, study: str) -> list[str] | str:
    """The outputs a study's runs ask for, or why they cannot be read."""
    path = studies_dir / study / "study.toml"
    try:
        doc = tomllib.loads(path.read_text())
    except (OSError, tomllib.TOMLDecodeError) as exc:
        return f"cannot read {path}: {exc}"
    return requested_outputs(doc.get("run_template", {}).get("output"))


def script_hint(repo: Path, argv: list[str]) -> str:
    """Whether a command job's script sets its own machine profile (it then picks its own build)."""
    for arg in argv:
        path = Path(arg) if Path(arg).is_absolute() else repo / arg
        if path.suffix in (".sh", ".py") and path.is_file():
            try:
                text = path.read_text(errors="replace")
            except OSError:
                return f"cannot read {arg}"
            if "UCMD_MACHINE_PROFILE" in text:
                return f"{arg} sets its own machine profile: it picks its build itself"
            return f"{arg} sets no machine profile: a ucmd run in it uses the tag's profile"
    return "its build depends on its command"


def preflight(cfg: dict, jobs: list[dict], studies_dir: Path, repo: Path) -> list[dict]:
    """One entry per open job and local worker that provides its tag."""
    out = []
    builds: dict[str, Build] = {}
    for job in jobs:
        entry = {"job": job["id"], "state": job["state"], "needs": job["needs"],
                 "kind": job["kind"], "what": job.get("study") or " ".join(job.get("argv") or []),
                 "workers": []}  # fmt: skip
        asks = study_outputs(studies_dir, job["study"]) if job["kind"] == "study" else None
        entry["asks"] = asks
        if job["kind"] != "study":
            entry["hint"] = script_hint(repo, job.get("argv") or [])
        for name, settings in workers_for(cfg, job["needs"]):
            profile = profile_of(settings)
            if str(profile) not in builds:
                builds[str(profile)] = build_of_profile(profile)
            build = builds[str(profile)]
            w = {"worker": name, "profile": str(profile) if profile else None, "build": build.label(),
                 "backend": build.backend, "commit": build.commit}  # fmt: skip
            if job["kind"] == "study":
                w["ucmd"] = settings.get("ucmd") or "the profile's or the study driver's default"
                if isinstance(asks, str):
                    w["verdict"], w["missing"] = UNKNOWN, []
                else:
                    w["verdict"], w["missing"] = judge(asks, build)
            else:
                w["verdict"], w["missing"] = SCRIPT, []
            entry["workers"].append(w)
        out.append(entry)
    return out


def only_cpu(entry: dict) -> bool:
    """True if every local worker runs this job's tag on the CPU engine: nothing to judge."""
    return bool(entry["workers"]) and all(w["backend"] == "cpu" for w in entry["workers"])


def format_preflight(entries: list[dict]) -> str:
    lines = []
    for e in entries:
        lines.append(
            f"{e['job']}  {e['state']:8s} {e['needs']:18s} {e['kind']:7s} {e['what'][:70]}"
        )
        if e["kind"] == "study":
            asks = e["asks"]
            if not isinstance(asks, str):
                asks = ", ".join(k for k in asks if k not in BASE_OUTPUTS) or "no optional output"
            lines.append(f"    asks: {asks}")
        else:
            lines.append(f"    command: {e['hint']}")
        if not e["workers"]:
            lines.append("    no worker on this machine provides this tag")
        for w in e["workers"]:
            of = " (the tag's profile)" if e["kind"] != "study" else ""
            lines.append(f"    {w['worker']}{of}: {w['build']}")
            if "ucmd" in w:
                lines.append(f"      ucmd: {w['ucmd']}")
            if w["verdict"] != SCRIPT:
                lines.append(f"      {explain(w['verdict'], w['missing'])}")
    return "\n".join(lines)


def warnings_for_study(cfg: dict, studies_dir: Path, study: str, tag: str) -> list[str]:
    """For `submit study`: a line per local worker whose build would not write what the study asks
    for. Empty if all is well or nothing can be told."""
    asks = study_outputs(studies_dir, study)
    if isinstance(asks, str):
        return []
    out = []
    for name, settings in workers_for(cfg, tag):
        build = build_of_profile(profile_of(settings))
        verdict, missing = judge(asks, build)
        if verdict in (AT_RISK, REFUSED):
            out.append(f"{name} runs {tag} with {build.label()}: {explain(verdict, missing)}")
    return out
