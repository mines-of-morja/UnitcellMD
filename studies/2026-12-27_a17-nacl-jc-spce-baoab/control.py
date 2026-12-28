"""A1.7 target 2 (README.md): inputs, stages and queue jobs. Standard library; run from the UnitcellMD root.

Step 0 is approved (author, 2026-12-27; design A1.7 §9.6 points 2 and 3): `submit-step0` once this study is merged.
The production runs (`submit-runs`) wait for the author's decision on the time step and the GPU time (§9.6 points 4, 5).

    control.py inputs [DIR]        every run.toml and machine.toml into DIR (default inputs/); runs nothing
    control.py prep                build and minimize the four packages (CPU)
    control.py step0               1 ns GPU pilot, 2000 water at 3 mol/kg (BAOAB, Monte Carlo barostat, 2 fs)
    control.py step0-cpu           60 ps on the CPU engine from the pilot's last frame (BAOAB, C-rescale)
    control.py step0-nhc           20 ps on the CPU engine, Nosé–Hoover chain (README §4.3; reported, never a gate;
                                   refuses a build without the thermostat order fix, ucmd-engine#28)
    control.py gate                Step 0's criteria (step0.py gate); exit 0 only on a pass
    control.py run SYSTEM          the production run, or its next 20 ns segment after `extension` asked for one
    control.py extension SYSTEM    the extension rule (README §5.3); on "extend" it raises the run's steps by 20 ns
                                   and submits `run` and `extension` again; when every run is complete, `verdict`
    control.py verdict             analyze.py verdict
    control.py submit-step0 --priority-step0 P --as SESSION [--after JOB...] [--dry-run]
                                   prep, step0, step0-cpu, step0-nhc and gate; records the job ids in jobs.json
    control.py submit-runs --priority-runs P --as SESSION [--dry-run]
                                   the four production runs and their extension checks, after the recorded gate job

The build (README §8): `ucmd` and the `ucmd-openmm` client of ucmd-engine/ by default, as M1 control A1 (they write
trajectory velocities and forces, which the gpu-hip-mixed tag's bridge c2cc427 drops, tools/queue/docs/agents.md).
A17_UCMD and A17_OPENMM_CLIENT name another build (machine paths stay in the environment, never in this file). The first
engine stage records the build in build.json; every later stage refuses another one, so one study runs one build.
A finished run is skipped, a stopped one continues from its checkpoint (tools/study/run_complete.py, rule 6).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

NAME = "2026-12-27_a17-nacl-jc-spce-baoab"
ROOT = Path.cwd()
STUDY = ROOT / "studies" / NAME
ENGINE = ROOT / "ucmd-engine"
UCMD = Path(os.environ.get("A17_UCMD", ENGINE / "target" / "release" / "ucmd"))
CLIENT = Path(os.environ.get("A17_OPENMM_CLIENT", ENGINE / "bridge" / "docker" / "ucmd-openmm-docker-hip.sh"))
PY = Path(os.environ.get("A17_ANALYSIS_PY", ROOT / "ucmd-analysis" / ".venv" / "bin" / "python"))
BUILDER = ROOT / "ucmd-builder" / ".venv" / "bin"
T0_K = 298.15
DT_FS = 2.0  # Mester's step (design §9.6 Q4, the author's); for 1 fs change only this line
SYSTEMS = ("nacl_m3_w4000", "nacl_m2_w4000", "nacl_m1_w4000", "nacl_m3_w2000")  # strongest test first; size check last
JUDGED = SYSTEMS[:3]
PILOT = "nacl_m3_w2000"
PRODUCTION_PS = 42_000.0  # 42 ns, the first 2 ns not analysed
SEGMENT_PS = 20_000.0
MAX_PS = 102_000.0
SEED = 20261227000


def steps_of(ps: float) -> int:
    """Steps for a time in ps at the study's one time step DT_FS."""
    n = ps * 1000.0 / DT_FS
    if abs(n - round(n)) > 1e-6:
        raise ValueError(f"{ps} ps is not a whole number of {DT_FS} fs steps")
    return round(n)


def seed(stage: int, index: int = 0) -> int:
    """One seed per run: stage 1 step0, 2 step0-cpu, 3 step0-nhc, 4 production (index = position in SYSTEMS)."""
    return SEED + 100 * stage + index


# Mester & Panagiotopoulos 2015, p. 044507-5: rigid SPC/E, LJ and Coulomb cut at 0.9 nm, potential-shift, PME 1e-6;
# no dispersion correction is mentioned, so none is used (an assumption, README §3).
PROVIDERS = """
[[providers]]
kind = "force-field"
cutoff_nm = 0.9
lj_cutoff_mode = "potential-shift"
coulomb = "pme"
ewald_tolerance = 1e-6
dispersion_correction = false
"""

# kind: (integrator, thermostat, barostat, trajectory every, forces, thermo every, checkpoint every, velocities from);
# the intervals in ps
KINDS = {
    "step0": ("langevin-baoab", "langevin", True, 1.0, True, 1.0, 200.0, "generate"),
    "step0-cpu": ("langevin-baoab", "langevin", True, 0.1, True, 0.1, 20.0, "package"),
    "step0-nhc": ("velocity-verlet", "nose-hoover-chain", False, 0.1, True, 0.1, 20.0, "package"),
    "production": ("langevin-baoab", "langevin", True, 5.0, False, 1.0, 1000.0, "generate"),
}
STEP0_APPROVED = "Step 0, approved by the author on 2026-12-27 (design A1.7 §9.6 points 2 and 3)"
APPROVAL = {  # the first line of every run.toml
    "step0": STEP0_APPROVED,
    "step0-cpu": STEP0_APPROVED,
    "step0-nhc": STEP0_APPROVED + "; reported arm kept on 2026-12-28 (README §4.3)",
    "production": "the time step and the GPU time are the author's (design A1.7 §9.6 points 4 and 5)",
}


def run_toml(kind: str, system: str, title: str, length_ps: float, seed_: int) -> str:
    integrator, thermostat, barostat, frame, forces, thermo, checkpoint, start = KINDS[kind]
    steps, frame, thermo, checkpoint = (steps_of(t) for t in (length_ps, frame, thermo, checkpoint))
    text = f"""# {NAME} (README.md), {kind}: {APPROVAL[kind]}
spec_version = "0.1.0"
system = "{system}"
title = "{title}"

[run]
integrator = "{integrator}"
timestep_fs = {DT_FS}
steps = {steps}
seed = {seed_}
"""
    if start == "generate":
        text += f'\n[velocities]\ngenerate = "maxwell-boltzmann"\ntemperature_K = {T0_K}\n'
    text += "\n[momentum]\nremove_com_every = 1000\n"
    if thermostat == "langevin":  # ADR 0020 item 1: statics with BAOAB, gamma = 1/ps
        text += f'\n[thermostat]\nkind = "langevin"\ntemperature_K = {T0_K}\nfriction_per_ps = 1.0\n'
    else:  # README §4.3: the Nosé–Hoover chain of ADR 0020 item 2 (tau 0.1 ps, chain 3), target T0
        text += f'\n[thermostat]\nkind = "nose-hoover-chain"\ntemperature_K = {T0_K}\ntau_ps = 0.1\nchain_length = 3\n'
    if barostat:  # Mester's 1 bar, 2 ps; on the GPU the bridge's Monte Carlo barostat (as the study of 2026-11-27)
        text += ('\n[barostat]\nkind = "c-rescale"\npressure_bar = 1.0\ntau_ps = 2.0\n'
                 "compressibility_per_bar = 4.5e-5\nevery = 25\n")  # fmt: skip
    text += PROVIDERS
    text += f"""
[output]
directory = "out"

[output.thermo]
file = "thermo.tsv"
every = {thermo}

[output.trajectory]
file = "trajectory.h5"
every = {frame}
precision = "float32"
velocities = true
"""
    if forces:
        text += "forces = true\n"
    text += f'\n[output.checkpoint]\nfile = "checkpoint.ucchk"\nevery = {checkpoint}\n'
    return text


def machine_toml(gpu: bool) -> str:
    if gpu:  # ADR 0012: mixed precision for thermostatted runs
        return (f'[executables]\nucmd-openmm = "{CLIENT}"\n\n[backend]\nkind = "openmm"\n'
                'platform = "HIP"\nprecision = "mixed"\n')  # fmt: skip
    return f"threads = {int(os.environ.get('UCMD_THREADS', '8'))}\n"


def only_steps_differ(old: str, new: str) -> bool:
    """An extension changes `steps` and nothing else (the engine leaves steps out of its restart fingerprint)."""
    a, b = tomllib.loads(old), tomllib.loads(new)
    a["run"].pop("steps")
    b["run"].pop("steps")
    return a == b


def length_ps(text: str) -> float:
    """The length of a run.toml in ps, from its own steps and time step."""
    run = tomllib.loads(text)["run"]
    return run["steps"] * run["timestep_fs"] / 1000.0


def extended(text: str) -> str | None:
    """run.toml with 20 ns more, or None at the cap of 102 ns."""
    run = tomllib.loads(text)["run"]
    new_ps = length_ps(text) + SEGMENT_PS
    if new_ps > MAX_PS + 1e-6:
        return None
    steps = round(new_ps * 1000.0 / run["timestep_fs"])
    out = re.sub(r"(?m)^steps = \d+$", f"steps = {steps}", text, count=1)
    assert only_steps_differ(text, out)
    return out


# -- the build ------------------------------------------------------------------------------------------------------


THERMOSTAT_ORDER_FIX = "b2611e2bf85471f43c4a5f0fdfa8747628922cdd"  # merge of ucmd-engine#28 (E2.5 §7), 2026-12-27


def ucmd_version() -> str:
    """`ucmd --version`: "ucmd VERSION (COMMIT)", COMMIT from git describe --always --dirty --abbrev=12 at build time."""
    try:
        r = subprocess.run([str(UCMD), "--version"], check=False, capture_output=True, text=True)
    except OSError:
        return ""
    return r.stdout.strip() if r.returncode == 0 else ""


def build_commit(version: str) -> str | None:
    """The commit the binary was built from; None for a dirty or unknown build, or no version at all."""
    found = re.fullmatch(r"ucmd \S+ \((.+)\)", version)
    if not found or found[1] == "unknown" or found[1].endswith("-dirty"):
        return None
    described = re.fullmatch(r"(?:.+-g)?([0-9a-f]{7,40})", found[1])
    return described[1] if described else found[1]  # otherwise a tag name, which git resolves


def has_thermostat_order_fix() -> bool | None:
    """Whether the binary UCMD was built from a commit that contains ucmd-engine#28 (not the checkout's HEAD, which
    may be newer than the build). None if that cannot be told: a dirty or unknown build, or a commit git does not know."""
    commit = build_commit(ucmd_version())
    if commit is None:
        return None
    for repo in dict.fromkeys((UCMD.parent, ENGINE)):
        r = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", THERMOSTAT_ORDER_FIX, commit],
                           check=False, capture_output=True, text=True)  # fmt: skip
        if r.returncode in (0, 1):
            return r.returncode == 0
    return None


def require_thermostat_order_fix() -> None:
    """README §4.3: the Nosé–Hoover arm's reading (T_on at T0) holds only on a build with ucmd-engine#28."""
    found = has_thermostat_order_fix()
    if found is not True:
        state = "was built before it" if found is False else "is dirty, unknown or not a commit of the engine repository"
        sys.exit(f"step0_nhc needs the thermostat order fix, ucmd-engine#28 ({THERMOSTAT_ORDER_FIX[:7]}); "
                 f"{UCMD} reports {ucmd_version()!r}, which {state}")  # fmt: skip


def git_head(path: Path) -> str | None:
    r = subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], check=False, capture_output=True, text=True)
    return r.stdout.strip() or None


def current_build() -> dict:
    return {
        "ucmd": str(UCMD), "ucmd_sha256": hashlib.sha256(UCMD.read_bytes()).hexdigest(), "ucmd_version": ucmd_version(),
        "ucmd_repo_head": git_head(UCMD.parent), "openmm_client": str(CLIENT),
        "bridge_head": git_head(CLIENT.parent),
    }  # fmt: skip


def check_build() -> None:
    """README §8: one build per study. The first engine stage records it; a later stage with another one stops."""
    dirty = subprocess.run(["git", "-C", str(ENGINE), "status", "--porcelain", "--", "bridge", "crates"],
                           check=False, capture_output=True, text=True).stdout  # fmt: skip
    if UCMD.is_relative_to(ENGINE) and dirty:
        sys.exit("ucmd-engine has uncommitted changes in bridge/ or crates/; refusing to run")
    record = STUDY / "build.json"
    now = current_build()
    if not record.exists():
        record.write_text(json.dumps(now, indent=1) + "\n")
        return
    then = json.loads(record.read_text())
    if then != now:
        sys.exit(f"the build differs from the one this study started with (build.json): {then} -> {now}")


# -- running the engine ---------------------------------------------------------------------------------------------


def run_complete():
    sys.path.insert(0, str(ROOT / "tools" / "study"))
    import run_complete as rc

    return rc


def engine_run(run: Path, text: str, gpu: bool) -> int:
    """Rule 6 of studies/README.md: write run.toml, skip a complete run, continue a stopped one, and exit with the
    shared check's code (0 complete, 3 continue, 1 failed)."""
    rc = run_complete()
    toml = run / "run.toml"
    if toml.exists() and toml.read_text() != text and not only_steps_differ(toml.read_text(), text):
        sys.exit(f"{run}: run.toml differs from the one that made its output; refusing to mix two protocols")
    run.mkdir(parents=True, exist_ok=True)
    if not toml.exists():
        toml.write_text(text)
    if rc.check(run, None)[0] == rc.COMPLETE:
        print(f"{run.name}: already complete", flush=True)
        return 0
    check_build()
    (run / "machine.toml").write_text(machine_toml(gpu))
    args = [str(UCMD), "run", "run.toml"]
    if (run / "out" / "checkpoint.ucchk").exists():
        args += ["--restart", "out/checkpoint.ucchk"]
    elif (run / "out").exists():  # stopped before its first checkpoint: start again, keep the pieces
        n = len(list(run.glob("out-aborted-*")))
        (run / "out").rename(run / f"out-aborted-{n + 1}")
    print(f"{run.relative_to(STUDY)}: {' '.join(args[1:])}", flush=True)
    with (run / "run.log").open("a") as log:
        code = subprocess.run(args, cwd=run, stdout=log, stderr=subprocess.STDOUT, check=False,
                              env={**os.environ, "UCMD_MACHINE_PROFILE": str(run / "machine.toml")}).returncode  # fmt: skip
    verdict, lines = rc.check(run, code)
    print("\n".join(lines), flush=True)
    return verdict


def rel(path: Path, start: Path) -> str:
    return os.path.relpath(path, start)


def package(name: str) -> Path:
    return STUDY / "packages" / f"{name}.ucsys"


def prep() -> int:
    """Build (builder main, set nacl-jc-spce) and minimize (FIRE with the constraints) the four packages."""
    check_build()
    for name in SYSTEMS:
        out = package(name)
        if out.exists():
            continue
        d = STUDY / "systems" / name
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy(STUDY / "recipes" / f"{name}.toml", d / "recipe.toml")
        subprocess.run([str(BUILDER / "ucmd-build"), "build", str(d / "recipe.toml"), "-o", str(d / "built.ucsys")],
                       check=True, env={**os.environ, "PATH": f"{BUILDER}:{os.environ['PATH']}"})  # fmt: skip
        mini = 'spec_version = "0.1.0"\nsystem = "built.ucsys"\n\n[run]\nintegrator = "velocity-verlet"\n'
        mini += f"timestep_fs = {DT_FS}\nsteps = 0\nseed = 1\n{PROVIDERS}"
        (d / "minimize.toml").write_text(mini)
        (d / "machine.toml").write_text(machine_toml(False))
        shutil.rmtree(d / "minimized.ucsys", ignore_errors=True)
        with (d / "minimize.log").open("w") as log:
            subprocess.run([str(UCMD), "minimize", "minimize.toml", "--out", "minimized.ucsys"], cwd=d, stdout=log,
                           stderr=subprocess.STDOUT, check=True,
                           env={**os.environ, "UCMD_MACHINE_PROFILE": str(d / "machine.toml")})  # fmt: skip
        out.parent.mkdir(exist_ok=True)
        shutil.copytree(d / "minimized.ucsys", out.with_suffix(".part"))
        out.with_suffix(".part").rename(out)
        print(out, flush=True)
    return 0


FRAME = """
import json, shutil, sys
from pathlib import Path
import h5py, numpy as np
base, traj, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
with h5py.File(traj, "r") as fh:
    g = fh["particles/all"]
    x = np.asarray(g["position/value"][-1], dtype=np.float64)
    v = np.asarray(g["velocity/value"][-1], dtype=np.float64)
    box = np.asarray(g["box/edges/value"][-1], dtype=np.float64)
    step = int(g["position/step"][-1])
    assert int(g["velocity/step"][-1]) == step
doc = json.loads((base / "system.json").read_text())
assert np.isfinite(x).all() and np.isfinite(v).all() and x.shape == (doc["atom_count"], 3)
shutil.copytree(base, out)
np.save(out / "positions.npy", x)
np.save(out / "velocities.npy", v)
doc["cell_nm"] = (box if box.ndim == 2 else np.diag(box)).tolist()
doc.setdefault("provenance", {})["notes"] = f"last frame (step {step}) of {traj}: positions, velocities, cell"
(out / "system.json").write_text(json.dumps(doc, indent=1))
"""


def package_from_last_frame(base: Path, run: Path, out: Path) -> None:
    """The pilot's end state for the CPU checks of Step 0: positions, velocities and cell of its last frame."""
    if out.exists():
        return
    part = out.with_suffix(".part")
    shutil.rmtree(part, ignore_errors=True)
    subprocess.run([str(PY), "-I", "-c", FRAME, str(base), str(run / "out" / "trajectory.h5"), str(part)], check=True,
                   env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip
    part.rename(out)


def stage_inputs() -> dict[str, tuple[str, bool]]:
    """Every engine run of the study: run folder name -> (run.toml text, on the GPU)."""
    runs = STUDY / "runs"
    start = STUDY / "packages" / "step0_end.ucsys"
    out = {
        "step0": (run_toml("step0", rel(package(PILOT), runs / "step0"), f"{NAME}: Step 0, GPU pilot",
                           1000.0, seed(1)), True),
        "step0_cpu": (run_toml("step0-cpu", rel(start, runs / "step0_cpu"), f"{NAME}: Step 0, CPU engine",
                               60.0, seed(2)), False),  # 60 ps: author, 2026-12-28 (README §4.1)
        "step0_nhc": (run_toml("step0-nhc", rel(start, runs / "step0_nhc"), f"{NAME}: Step 0, Nose-Hoover arm",
                               20.0, seed(3)), False),
    }  # fmt: skip
    for i, name in enumerate(SYSTEMS):
        out[name] = (run_toml("production", rel(package(name), runs / name), f"{NAME}: {name}", PRODUCTION_PS,
                              seed(4, i)), True)  # fmt: skip
    return out


def stage(name: str) -> int:
    if name == "step0_nhc":
        require_thermostat_order_fix()
    text, gpu = stage_inputs()[name]
    run = STUDY / "runs" / name
    toml = run / "run.toml"
    if name in SYSTEMS and toml.exists():  # an extension may have raised the steps; everything else must match
        text = toml.read_text() if only_steps_differ(toml.read_text(), text) else text
    if name in ("step0_cpu", "step0_nhc"):
        package_from_last_frame(package(PILOT), STUDY / "runs" / "step0", STUDY / "packages" / "step0_end.ucsys")
    code = engine_run(run, text, gpu)
    if code == 0 and name == "step0_nhc":
        subprocess.run([str(PY), "-I", str(STUDY / "step0.py"), "nhc"], check=True,
                       env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip
    if code == 0 and name not in JUDGED and name in SYSTEMS:  # the size check has no extension job
        return maybe_verdict()
    return code


def analysis(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([str(PY), "-I", *args], check=False, capture_output=True, text=True,
                          env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip


# -- queue ----------------------------------------------------------------------------------------------------------


def queue(args: list[str], dry: bool) -> str:
    cmd = ["python3", "tools/queue/ucmd_queue.py", "submit", "command", *args]
    if dry:
        print(" ".join(cmd))
        return f"j-dry-{len(args):04d}"
    text = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    found = re.search(r"j\d{8}-\d{6}-[0-9a-f]{4}", text)
    if not found:
        sys.exit(f"no job id in: {text}")
    return found.group()


def job(key: str, argv: list[str], needs: str, priority: int, after: list[str], session: str, title: str,
        dry: bool) -> str:  # fmt: skip
    script = f"studies/{NAME}/control.py"
    args = ["--needs", needs, "--priority", str(priority), "--title", f"A1.7 target 2: {title}",
            "--note", f"studies/{NAME}/README.md; ucmd-analysis#25", "--as", session,
            *(["--after", *after] if after else []), "--", "python3", script, *argv]  # fmt: skip
    jid = queue(args, dry)
    print(key, jid, flush=True)
    return jid


def plan_step0() -> list[tuple[str, list[str], str, str, list[str]]]:
    """(key, arguments, tag, title, keys it waits for), in the order of submission (README §8). Every engine job but
    the reported Nose-Hoover arm uses BAOAB; that arm needs ucmd-engine#28 and no job waits for it (README §4.3)."""
    return [
        ("prep", ["prep"], "cpu", "build and minimize the four packages (about 30 min)", []),
        ("step0", ["step0"], "gpu-hip-mixed", "Step 0, 1 ns GPU pilot (about 1 h)", ["prep"]),
        ("step0_cpu", ["step0-cpu"], "cpu", "Step 0, 60 ps on the CPU engine (about 1.5 h)", ["step0"]),
        ("step0_nhc", ["step0-nhc"], "cpu", "Step 0, Nose-Hoover arm on the fixed engine, reported (about 30 min)",
         ["step0"]),
        ("gate", ["gate"], "cpu", "Step 0 gate (minutes)", ["step0", "step0_cpu"]),
    ]


def plan_runs() -> list[tuple[str, list[str], str, str, list[str]]]:
    """The production runs and their extension checks; the runs wait for the gate (README §8)."""
    out = []
    for name in SYSTEMS:
        out.append((f"run_{name}", ["run", name], "gpu-hip-mixed", f"{name}, 42 ns", ["gate"]))
        if name in JUDGED:
            out.append((f"ext_{name}", ["extension", name], "cpu", f"{name}, extension rule (minutes)", [f"run_{name}"]))
    return out


def plan() -> list[tuple[str, list[str], str, str, list[str]]]:
    return plan_step0() + plan_runs()


PRIORITY = {"cpu": 1}


def priority(key: str, needs: str, p_gpu: int) -> int:
    return p_gpu if needs != "cpu" else 5 if key == "gate" else PRIORITY["cpu"]


def submit_step0(p_step0: int, session: str, after: list[str], dry: bool) -> int:
    """README §8: Step 0 only (approved, design A1.7 §9.6 points 2 and 3); the job ids go to jobs.json."""
    ids: dict[str, str] = {}
    known = STUDY / "jobs.json"
    if known.exists() and not dry:
        sys.exit(f"{known} exists: Step 0 was submitted before")
    for key, argv, needs, title, waits in plan_step0():
        deps = [ids[w] for w in waits] + (after if key == "prep" else [])
        ids[key] = job(key, argv, needs, priority(key, needs, p_step0), deps, session, title, dry)
    if not dry:
        known.write_text(json.dumps({"session": session, **ids}, indent=1) + "\n")
    return 0


def submit_runs(p_runs: int, session: str, dry: bool) -> int:
    """README §8: the production runs after the recorded gate job, and their extension checks. Only once the author
    has decided the time step and the GPU time (design A1.7 §9.6 points 4 and 5)."""
    known = STUDY / "jobs.json"
    if not known.exists():
        sys.exit(f"{known} is missing: Step 0 comes first (submit-step0)")
    jobs = json.loads(known.read_text())
    if any(k.startswith(("run_", "ext_")) for k in jobs):
        sys.exit(f"{known}: the production runs were submitted before")
    result = STUDY / "result" / "step0.json"
    if result.exists() and not json.loads(result.read_text())["passed"]:
        sys.exit(f"Step 0 failed ({result}); no production run is submitted")
    ids = {"gate": jobs["gate"]}
    for key, argv, needs, title, waits in plan_runs():
        ids[key] = job(key, argv, needs, priority(key, needs, p_runs), [ids[w] for w in waits], session, title, dry)
    if not dry:
        del ids["gate"]
        known.write_text(json.dumps({**jobs, "session": session, "priority_runs": p_runs, **ids}, indent=1) + "\n")
    return 0


def extension(name: str) -> int:
    """README §5.3. On "extend": 20 ns more for this run, and its `run` and `extension` jobs again."""
    r = analysis(str(STUDY / "analyze.py"), "extension", name)
    if r.returncode != 0:
        sys.exit(r.stderr)
    decision = r.stdout.strip().splitlines()[-1]
    print(decision, flush=True)
    if decision == "extend":
        toml = STUDY / "runs" / name / "run.toml"
        more = extended(toml.read_text())
        if more is None:
            sys.exit("extend asked beyond 102 ns; the rule and the cap disagree")
        toml.write_text(more)
        jobs = json.loads((STUDY / "jobs.json").read_text())
        session, prio = jobs["session"], jobs["priority_runs"]
        n = round(length_ps(more) / 1000.0)
        rid = job(f"run_{name}", ["run", name], "gpu-hip-mixed", prio, [], session, f"{name}, to {n} ns", False)
        job(f"ext_{name}", ["extension", name], "cpu", PRIORITY["cpu"], [rid], session,
            f"{name}, extension rule at {n} ns", False)  # fmt: skip
        return 0
    return maybe_verdict()


def settled(name: str) -> bool:
    """A judged run whose last extension check did not ask for more."""
    path = STUDY / "result" / f"extension_{name}.json"
    return path.exists() and json.loads(path.read_text())["checks"][-1]["decision"] != "extend"


def maybe_verdict() -> int:
    """The verdict once every run is complete and no extension is pending; otherwise nothing."""
    rc = run_complete()
    done = all((STUDY / "runs" / s / "run.toml").exists() and rc.check(STUDY / "runs" / s, None)[0] == rc.COMPLETE
               for s in SYSTEMS)  # fmt: skip
    return verdict() if done and all(settled(s) for s in JUDGED) else 0


def verdict() -> int:
    r = analysis(str(STUDY / "analyze.py"), "verdict")
    print(r.stdout, r.stderr, flush=True)
    return r.returncode


def write_inputs(target: Path) -> int:
    for name, (text, gpu) in stage_inputs().items():
        d = target / name
        d.mkdir(parents=True, exist_ok=True)
        (d / "run.toml").write_text(text)
        (d / "machine.toml").write_text(machine_toml(gpu))
        print(d / "run.toml")
    return 0


def main(argv: list[str]) -> int:
    match argv:
        case ["inputs"]:
            return write_inputs(STUDY / "inputs")
        case ["inputs", target]:
            return write_inputs(Path(target))
        case ["prep"]:
            return prep()
        case ["step0" | "step0-cpu" | "step0-nhc" as s]:
            return stage(s.replace("-", "_"))
        case ["gate"]:
            r = analysis(str(STUDY / "step0.py"), "gate")
            print(r.stdout, r.stderr, flush=True)
            return r.returncode
        case ["run", name] if name in SYSTEMS:
            return stage(name)
        case ["extension", name] if name in JUDGED:
            return extension(name)
        case ["verdict"]:
            return verdict()
        case ["submit-step0", "--priority-step0", p0, "--as", session, *rest]:
            dry = "--dry-run" in rest
            rest = [a for a in rest if a != "--dry-run"]
            after = rest[1:] if rest[:1] == ["--after"] else []
            return submit_step0(int(p0), session, after, dry)
        case ["submit-runs", "--priority-runs", p1, "--as", session, *rest] if set(rest) <= {"--dry-run"}:
            return submit_runs(int(p1), session, "--dry-run" in rest)
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
