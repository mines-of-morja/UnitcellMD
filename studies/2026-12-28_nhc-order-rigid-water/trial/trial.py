"""The small-box trial of README.md, "Trial": both engines from one start, 6 ps each. Run from the UnitcellMD root.

    trial.py build ucmd-build   recipe.toml -> runs/trial/built.ucsys (needs Packmol)
    trial.py run OLD FIXED      minimize, 6 ps of Langevin, then Nosé–Hoover with both binaries at once (3 threads each)
    trial.py read               -> trial/result.json

A17_ANALYSIS_PY as in the target-2 study; `read` runs in that Python.
"""

import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from os import environ
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import old_engine

RUNS = HERE.parent / "runs" / "trial"
control = old_engine.load("control")


def minimize_text() -> str:
    return ('spec_version = "0.1.0"\nsystem = "../built.ucsys"\n\n[run]\nintegrator = "velocity-verlet"\n'
            f"timestep_fs = 2.0\nsteps = 0\nseed = 1\n{control.PROVIDERS}")  # fmt: skip


def equilibration_text() -> str:
    """Step 0's CPU arm at constant volume, with a stronger friction."""
    text = control.run_toml("step0-cpu", "../min/min.ucsys", "equilibration", 6.0, 11)
    text = re.sub(r"\[barostat\][^\[]*", "", text)
    return text.replace("friction_per_ps = 1.0", "friction_per_ps = 5.0")


def nhc_text() -> str:
    """old_engine.py's run with 6 ps instead of 20."""
    text = old_engine.run_text(control, "../start.ucsys")
    return text.replace("steps = 10000", "steps = 3000").replace("every = 10000", "every = 3000")


def go(name: str, text: str, ucmd: str, threads: int, *args: str) -> None:
    folder = RUNS / name
    folder.mkdir(parents=True)
    (folder / "run.toml").write_text(text)
    (folder / "machine.toml").write_text(f"threads = {threads}\n")
    with (folder / "log").open("w") as log:
        subprocess.run([ucmd, *(args or ("run", "run.toml"))], cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                       check=True, env={**environ, "UCMD_MACHINE_PROFILE": str(folder / "machine.toml")})  # fmt: skip


def run(old: str, fixed: str) -> None:
    old, fixed = str(Path(old).resolve()), str(Path(fixed).resolve())
    go("min", minimize_text(), old, 4, "minimize", "run.toml", "--out", "min.ucsys")
    go("eq", equilibration_text(), old, 4)
    control.package_from_last_frame(RUNS / "min" / "min.ucsys", RUNS / "eq", RUNS / "start.ucsys")
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(lambda job: go(job[0], nhc_text(), job[1], 3), [("old", old), ("fixed", fixed)]))


def read() -> None:
    step0 = old_engine.load("step0")
    step0.HERE = HERE.parent
    old, fixed = (step0.stats(f"trial/{name}", step0.SKIP_CPU_PS) for name in ("old", "fixed"))
    out = old_engine.reading(old, fixed, step0)
    out["fixed"]["T_com_K"] = step0.mean_se(fixed["T_com_K"])
    step0.dump(HERE / "result.json", out)


if __name__ == "__main__":
    match sys.argv[1:]:
        case ["build", ucmd_build]:
            RUNS.mkdir(parents=True)
            recipe, out = HERE / "recipe.toml", RUNS / "built.ucsys"
            subprocess.run([ucmd_build, "build", str(recipe), "-o", str(out)], check=True)
        case ["run", old, fixed]:
            run(old, fixed)
        case ["read"]:
            read()
        case _:
            sys.exit(__doc__)
