"""M1 control on set A1 (README.md): inputs, stages and queue jobs. Standard library; run from the UnitcellMD root.

    control.py build | prep              build | build and minimize the three packings (CPU)
    control.py gate D1_STUDY D1_RUNS     exit 0 only on reading A of the engine check
    control.py npt T                     3 replicas NPT, their NVT packages, dT_half and T_set
    control.py nvt T REPLICA             30 ns NVT, and the two Green-Kubo start packages
    control.py gk T                      6 Green-Kubo runs
    control.py submit --d1 D1_STUDY D1_RUNS --after JOB...   the gate and all GPU jobs, chained

T is one of the keys of POINTS. A finished run is skipped, a stopped one continues from its checkpoint.
CONTROL_SMOKE=1: a few steps on OpenMM's CPU platform in smoke/ (plumbing only); CONTROL_SMOKE_START=PACKAGE replaces the
minimized packings at 25 C.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

NAME = "2026-12-21_gruber-m1-control-A1"
ROOT = Path.cwd()
STUDY = ROOT / "studies" / NAME
SMOKE = bool(os.environ.get("CONTROL_SMOKE"))
WORK = STUDY / "smoke" if SMOKE else STUDY
ENGINE = ROOT / "ucmd-engine"
UCMD = ENGINE / "target" / "release" / "ucmd"
PY = ROOT / "ucmd-analysis" / ".venv" / "bin" / "python"
RECIPES = ROOT / "studies" / "2026-12-12_gruber-campaign" / "recipes"
DTHALF = ROOT / "studies" / "2026-12-12_gruber-vc-Tscan-M1" / "chain" / "dthalf.py"
EC_ITP = "2026-11-20_ec-opls-test/external/ec-oplsaa-explicit.itp"
EC_IN_RECIPE = f"../../../{EC_ITP}"
REPLICAS = (1, 2, 3)
# T label: (T0 in K, start point of the NPT run, Green-Kubo length in ns); README §2, in the order of submission
POINTS = {
    "25": (298.15, None, 1),
    "45": (318.15, "25", 1),
    "10": (283.15, "25", 1),
    "-5": (268.15, "10", 2),
    "-20": (253.15, "-5", 2),
}
NPT_STEPS = 3_000_000
NVT_STEPS = 30_000_000
GK_STARTS_PS = {"a": 15000.0, "b": 30000.0}
SEED = 20261224000


def tag(t: str) -> str:
    return "T" + t.replace("-", "m")


def seed(stage: int, t: str, replica: int, part: int = 0) -> int:
    """One seed per run: stage 1 npt, 2 dT_half, 3 nvt, 4 gk."""
    return SEED + 100 * stage + 20 * list(POINTS).index(t) + 4 * replica + part


COMMON = """
[momentum]
remove_com_every = 100

[[providers]]
kind = "force-field"
cutoff_nm = 1.4
coulomb = "pme"
ewald_tolerance = 1e-5
dispersion_correction = true

[output]
directory = "out"
"""


def run_toml(stage: str, system: str, title: str, temperature: float, steps: int, seed_: int) -> str:
    integrator = "langevin-baoab" if stage == "npt" else "velocity-verlet"
    head = f"""spec_version = "0.1.{1 if stage == "gk" else 0}"
system = "{system}"
title = "{title}"

[run]
integrator = "{integrator}"
timestep_fs = 1.0
steps = {steps}
seed = {seed_}

[velocities]
generate = "maxwell-boltzmann"
temperature_K = {temperature!r}
"""
    if stage == "npt":
        bath = f"""
[thermostat]
kind = "langevin"
temperature_K = {temperature!r}
friction_per_ps = 1.0

[barostat]
kind = "c-rescale"
pressure_bar = 1.01325
tau_ps = 1.0
compressibility_per_bar = 4.5e-5
every = 50
"""
    else:
        bath = f"""
[thermostat]
kind = "nose-hoover-chain"
temperature_K = {temperature!r}
tau_ps = {1.0 if stage == "gk" else 0.1}
chain_length = 3
"""
    thermo, extra, frame, flags, checkpoint = {
        "npt": (1000, "", 2000, "", 100_000),
        "dthalf": (100, "", 100, "forces = true\n", 20_000),
        "nvt": (1000, "", 2000, "velocities = true\n", 500_000),
        "gk": (3, "pressure_tensor = true\n", 1000, "velocities = true\n", 30_000),
    }[stage]
    if SMOKE:
        thermo, frame, checkpoint = (3 if stage == "gk" else 1), 1, steps
    return f"""{head}{bath}{COMMON}
[output.thermo]
file = "thermo.tsv"
every = {thermo}
{extra}
[output.trajectory]
file = "trajectory.h5"
every = {frame}
precision = "float32"
{flags}
[output.checkpoint]
file = "checkpoint.ucchk"
every = {checkpoint}
"""


def machine_toml() -> str:
    if SMOKE:
        client, platform, precision = ENGINE / "bridge/.venv/bin/ucmd-openmm", "CPU", "double"
    else:
        client, platform, precision = ENGINE / "bridge/docker/ucmd-openmm-docker-hip.sh", "HIP", "mixed"
    return (
        f'[executables]\nucmd-openmm = "{client}"\n\n[backend]\nkind = "openmm"\n'
        f'platform = "{platform}"\nprecision = "{precision}"\n'
    )


def last_step(run: Path) -> int:
    """Step of the last complete thermo row, -1 without one."""
    path = run / "out" / "thermo.tsv"
    if not path.exists():
        return -1
    with path.open("rb") as fh:
        fh.seek(max(0, path.stat().st_size - 4096))
        lines = [ln for ln in fh.read().decode().split("\n")[:-1] if re.match(r"\d+\t", ln)]
    return int(lines[-1].split("\t")[0]) if lines else -1


def final_row(text: str) -> int:
    """The last thermo row of a complete run, from its run.toml: rows at multiples of `every` from 0, and the
    engine writes the end step too when it is one (#120): 999999 of 1000000 at every 3."""
    import tomllib

    doc = tomllib.loads(text)
    steps, every = doc["run"]["steps"], doc["output"]["thermo"]["every"]
    return steps // every * every


def engine_run(run: Path, text: str, stage: str, steps: int) -> None:
    done = final_row(text)
    toml = run / "run.toml"
    if (run / "out").exists() and toml.exists() and toml.read_text() != text:
        sys.exit(f"{run}: run.toml differs from the one that made its output; refusing to mix two protocols")
    if last_step(run) >= done:
        print(f"{run.name}: already done", flush=True)
        return
    dirty = subprocess.run(
        ["git", "-C", str(ENGINE), "status", "--porcelain", "--", "bridge", "crates"],
        capture_output=True, text=True, check=True).stdout  # fmt: skip
    if dirty:
        sys.exit("the engine has uncommitted changes in bridge/ or crates/; refusing to run")
    run.mkdir(parents=True, exist_ok=True)
    toml.write_text(text)
    (run / "machine.toml").write_text(machine_toml())
    commit = subprocess.run(
        ["git", "-C", str(ENGINE), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout  # fmt: skip
    with (run / "engine_commits.txt").open("a") as fh:
        fh.write(commit)
    args = [str(UCMD), "run", "run.toml"]
    if (run / "out" / "checkpoint.ucchk").exists():
        args += ["--restart", "out/checkpoint.ucchk"]
    elif (run / "out").exists():  # stopped before its first checkpoint: start again, keep the pieces
        n = len(list(run.glob("out-aborted-*")))
        (run / "out").rename(run / f"out-aborted-{n + 1}")
    print(f"{run.relative_to(WORK)}: {' '.join(args[1:])}", flush=True)
    with (run / "run.log").open("a") as log:
        code = subprocess.run(
            args, cwd=run, stdout=log, stderr=subprocess.STDOUT, check=False,
            env={**os.environ, "UCMD_MACHINE_PROFILE": str(run / "machine.toml")}).returncode  # fmt: skip
    if code != 0 or last_step(run) < done:  # both: a crash after the last row is not a finished run (#120)
        sys.exit(f"{run}: exit {code}, last step {last_step(run)} of {done}; see run.log")


def package_from_run(run: Path, out: Path, average_ps: float) -> None:
    if out.exists():
        return
    part = out.with_suffix(".part")
    shutil.rmtree(part, ignore_errors=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [str(PY), str(ROOT / "tools/study/package_from_run.py"), str(run), str(part), "--average-ps", str(average_ps)],
        check=True, env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip
    part.rename(out)


FRAME = """
import json, shutil, sys
from pathlib import Path
import h5py, numpy as np
base, traj, ps, out, tol = Path(sys.argv[1]), sys.argv[2], float(sys.argv[3]), Path(sys.argv[4]), float(sys.argv[5])
with h5py.File(traj, "r") as fh:
    g = fh["particles/all"]; t = g["position/time"][:]; k = int(np.argmin(abs(t - ps)))
    assert abs(t[k] - ps) <= tol, (t[k], ps)
    x = np.asarray(g["position/value"][k], dtype=np.float64); box = np.asarray(g["box/edges/value"][k], dtype=np.float64)
doc = json.loads((base / "system.json").read_text())
assert np.isfinite(x).all() and x.shape == (doc["atom_count"], 3) and np.allclose(box, doc["cell_nm"], atol=1e-5)
shutil.copytree(base, out); (out / "velocities.npy").unlink(missing_ok=True); np.save(out / "positions.npy", x)
doc.setdefault("provenance", {})["notes"] = f"frame at {t[k]:.1f} ps of {traj}, constant volume, not scaled"
(out / "system.json").write_text(json.dumps(doc, indent=1))
"""


def package_from_frame(base: Path, run: Path, ps: float, out: Path) -> None:
    if out.exists():
        return
    part = out.with_suffix(".part")
    shutil.rmtree(part, ignore_errors=True)
    subprocess.run(
        [str(PY), "-c", FRAME, str(base), str(run / "out" / "trajectory.h5"), str(ps), str(part), "1.1"],
        check=True, env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip
    part.rename(out)


def package(kind: str, t: str | None, replica: int, part: str = "") -> Path:
    """kind start (minimized packing), nvt (mean NPT volume) or gk (a frame of the NVT run)."""
    name = f"s{replica}" if t is None else f"{tag(t)}_s{replica}{part}"
    return (STUDY if kind == "start" else WORK) / "packages" / kind / f"{name}.ucsys"


def rel(path: Path, start: Path) -> str:
    return os.path.relpath(path, start)


def t_set(t: str) -> float:
    return json.loads((WORK / "temperatures" / f"{tag(t)}.json").read_text())["T_set_K"]


BUILDER = ROOT / "ucmd-builder" / ".venv" / "bin"


def build(r: int) -> Path:
    """The packing of replica r, built once from its campaign recipe (no minimization)."""
    d = STUDY / "systems" / f"s{r}"
    d.mkdir(parents=True, exist_ok=True)
    if not (d / "built.ucsys").exists():
        # the recipe's EC path counts from studies/<study>/systems/<system>; this folder is a link to another disk
        text = (RECIPES / f"m1_c100_n500_s{r}.toml").read_text()
        assert text.count(EC_IN_RECIPE) == 1
        text = text.replace(EC_IN_RECIPE, rel((ROOT / "studies" / EC_ITP).resolve(), d.resolve()))
        (d / "recipe.toml").write_text(text)
        subprocess.run(
            [str(BUILDER / "ucmd-build"), "build", str(d / "recipe.toml"), "-o", str(d / "built.ucsys")],
            check=True, env={**os.environ, "PATH": f"{BUILDER}:{os.environ['PATH']}"})  # fmt: skip
    return d / "built.ucsys"


def prep() -> None:
    """Build and minimize the packings; a CPU queue job (UCMD_THREADS threads, default 8)."""
    for r in REPLICAS:
        out = package("start", None, r)
        if out.exists():
            continue
        d = build(r).parent
        out.parent.mkdir(parents=True, exist_ok=True)
        text = run_toml("nvt", "built.ucsys", "minimize", 298.15, 0, 1)
        keep = text.split("[velocities]")[0] + COMMON.split("[momentum]\nremove_com_every = 100\n")[1].split("[output]")[0]
        (d / "minimize.toml").write_text(keep)
        (d / "machine.toml").write_text(f"threads = {int(os.environ.get('UCMD_THREADS', '8'))}\n")
        shutil.rmtree(d / "minimized.ucsys", ignore_errors=True)
        with (d / "minimize.log").open("w") as log:
            subprocess.run(
                [str(UCMD), "minimize", "minimize.toml", "--out", "minimized.ucsys"], cwd=d, stdout=log,
                stderr=subprocess.STDOUT, check=True,
                env={**os.environ, "UCMD_MACHINE_PROFILE": str(d / "machine.toml")})  # fmt: skip
        shutil.copytree(d / "minimized.ucsys", out.with_suffix(".part"))
        out.with_suffix(".part").rename(out)
        print(out, flush=True)


def gate(study: Path, runs: Path) -> None:
    result = WORK / "result" / "engine_check.json"
    result.parent.mkdir(parents=True, exist_ok=True)
    result.unlink(missing_ok=True)
    subprocess.run(
        [str(PY), str(study / "analyze.py"), "--root", ".", "--ref-runs", str(runs), "--out", str(result)],
        check=True, env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip
    out = json.loads(result.read_text())
    if not passes(out):
        sys.exit(f"engine check: valid {out['valid']}, reading {out['reading']}; the M1 control does not start")
    print("engine check: reading A; the M1 control starts")


def passes(out: dict) -> bool:
    return out.get("valid") is True and out.get("reading") == "A"


def npt(t: str) -> None:
    t0, before, _ = POINTS[t]
    steps = 6 if SMOKE else NPT_STEPS
    for r in REPLICAS:
        run = WORK / "runs" / "npt" / f"{tag(t)}_s{r}"
        start = package("start", None, r) if before is None else package("nvt", before, r)
        if SMOKE and before is None and os.environ.get("CONTROL_SMOKE_START"):
            start = Path(os.environ["CONTROL_SMOKE_START"]).resolve()  # plumbing only: any minimized M1 package
        engine_run(run, run_toml("npt", rel(start, run), f"{NAME}: NPT {t} C, replica {r}", t0, steps, seed(1, t, r)),
                   "npt", steps)  # fmt: skip
        package_from_run(run, package("nvt", t, r), 2000)
    run = WORK / "runs" / "dthalf" / tag(t)
    steps = 6 if SMOKE else 20_000
    engine_run(run, run_toml("dthalf", rel(package("nvt", t, 1), run), f"{NAME}: dT_half {t} C", t0, steps, seed(2, t, 1)),
               "dthalf", steps)  # fmt: skip
    text = subprocess.run(
        [str(PY), str(DTHALF), "1.0", "0" if SMOKE else "5", str(run / "out" / "trajectory.h5")],
        check=True, capture_output=True, text=True, env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"}).stdout  # fmt: skip
    dt = json.loads(text)["dT_half_K"]
    out = WORK / "temperatures" / f"{tag(t)}.json"
    out.parent.mkdir(exist_ok=True)
    if not out.exists():  # fixed once: the NVT inputs depend on it
        out.write_text(json.dumps({"T0_K": t0, "dT_half_K": dt, "T_set_K": t0 - 2.0 / 3.0 * dt}, indent=1) + "\n")
    print(out.read_text(), flush=True)


def nvt(t: str, r: int) -> None:
    run = WORK / "runs" / "nvt" / f"{tag(t)}_s{r}"
    steps = 6 if SMOKE else NVT_STEPS
    base = package("nvt", t, r)
    engine_run(run, run_toml("nvt", rel(base, run), f"{NAME}: NVT {t} C, replica {r}", t_set(t), steps, seed(3, t, r)),
               "nvt", steps)  # fmt: skip
    package("gk", t, r).parent.mkdir(parents=True, exist_ok=True)
    for part, ps in GK_STARTS_PS.items():
        package_from_frame(base, run, ps * 2e-7 if SMOKE else ps, package("gk", t, r, part))


def gk(t: str) -> None:
    steps = 7 if SMOKE else POINTS[t][2] * 1_000_000
    for r in REPLICAS:
        for i, part in enumerate(GK_STARTS_PS):
            run = WORK / "runs" / "gk" / f"{tag(t)}_s{r}{part}"
            text = run_toml("gk", rel(package("gk", t, r, part), run), f"{NAME}: Green-Kubo {t} C, {r}{part}", t_set(t),
                            steps, seed(4, t, r, i))  # fmt: skip
            engine_run(run, text, "gk", steps)


def jobs() -> list[tuple[str, list[str], list[str]]]:
    """(key, arguments, keys it waits for), in the order of submission."""
    out = []
    for t, (_, before, _) in POINTS.items():
        out.append((f"npt{t}", ["npt", t], [f"npt{before}" if before else "gate"]))
        out += [(f"nvt{t}s{r}", ["nvt", t, str(r)], [f"npt{t}"]) for r in REPLICAS]
        out.append((f"gk{t}", ["gk", t], [f"nvt{t}s{r}" for r in REPLICAS]))
    return out


def submit(after: list[str], d1_study: str, d1_runs: str) -> None:
    script = f"studies/{NAME}/control.py"
    ids: dict[str, str] = {}

    def one(key: str, args: list[str], waits: list[str], needs: str, priority: int) -> None:
        cmd = ["python3", "tools/queue/ucmd_queue.py", "submit", "command", "--needs", needs, "--priority", str(priority),
               "--title", f"M1 control A1: {'gate, engine check reads A' if key == 'gate' else ' '.join(args[:3])}",
               "--note", f"studies/{NAME}/README.md; author's go 2026-12-21", "--as", "holiday-queue-261221",
               *(["--after", *waits] if waits else []), "--", "python3", script, *args]  # fmt: skip
        text = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
        found = re.search(r"j\d{8}-\d{6}-[0-9a-f]{4}", text)
        if not found:
            sys.exit(f"no job id in: {text}")
        ids[key] = found.group()
        print(key, ids[key], flush=True)

    known = STUDY / "jobs.json"
    ids.update(json.loads(known.read_text()) if known.exists() else {})
    if "prep" not in ids:
        one("prep", ["prep"], [], "cpu", 1)
    one("gate", ["gate", d1_study, d1_runs], [*after, ids["prep"]], "cpu", 5)
    for key, args, waits in jobs():
        one(key, args, [ids[w] for w in waits], "gpu-hip-mixed", -1)
    (STUDY / "jobs.json").write_text(json.dumps(ids, indent=1) + "\n")


def main(argv: list[str]) -> int:
    match argv:
        case ["prep"]:
            prep()
        case ["build"]:
            for r in REPLICAS:
                print(build(r), flush=True)
        case ["gate", study, runs]:
            gate(Path(study), Path(runs).expanduser())
        case ["npt" | "gk" as stage, t] if t in POINTS:
            {"npt": npt, "gk": gk}[stage](t)
        case ["nvt", t, r] if t in POINTS and int(r) in REPLICAS:
            nvt(t, int(r))
        case ["submit", "--d1", study, runs, "--after", *after] if after:
            submit(after, study, runs)
        case _:
            print(__doc__, file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
