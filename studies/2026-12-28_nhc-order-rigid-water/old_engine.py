"""The Nosé–Hoover arm of A1.7 target 2 on the engine from before the thermostat fix (README.md). Run from the
UnitcellMD root.

    old_engine.py build     clone ucmd-engine at 6d00bc2 into ~/.cache/ucmd-old-6d00bc2 and build it (about 10 min)
    old_engine.py run       20 ps from the target-2 study's Step 0 end state, then the reading (about 30 min)
    old_engine.py read      only the reading -> result/result.json

Everything about the run comes from the target-2 study (control.py, step0.py, rigid.py), so its `step0_nhc` on the
fixed engine is the same run with one change: ucmd-engine#28. OLD_UCMD names another binary of the same commit.
Standard library; the reading needs the ucmd-analysis venv (A17_ANALYSIS_PY, as in the target-2 study).
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET2 = HERE.parent / "2026-12-27_a17-nacl-jc-spce-baoab"
OLD = "6d00bc2"  # ucmd-engine main directly before the merge of #28 (b2611e2)
SOURCE = Path.home() / ".cache" / f"ucmd-old-{OLD}"
REPO = "https://github.com/mines-of-morja/ucmd-engine"
LENGTH_PS = 20.0  # as step0_nhc


def load(name: str):
    """A module of the target-2 study."""
    spec = importlib.util.spec_from_file_location(f"target2_{name}", TARGET2 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def binary() -> Path:
    return Path(os.environ.get("OLD_UCMD", SOURCE / "target" / "release" / "ucmd"))


def build() -> int:
    if not SOURCE.exists():
        subprocess.run(["git", "clone", "-q", REPO, str(SOURCE)], check=True)
    subprocess.run(["git", "-C", str(SOURCE), "checkout", "-q", "--detach", OLD], check=True)
    path = f"{Path.home() / '.cargo' / 'bin'}:{os.environ['PATH']}"  # a login shell may not have loaded cargo's env
    subprocess.run(["cargo", "build", "--release", "-p", "ucmd-cli"], cwd=SOURCE, check=True,
                   env={**os.environ, "PATH": path})  # fmt: skip
    print(subprocess.run([str(binary()), "--version"], check=True, capture_output=True, text=True).stdout.strip())
    return 0


def require_old(version: str, commit: str | None) -> None:
    """Only a clean build of 6d00bc2: any other one would answer another question."""
    if commit is None or not commit.startswith(OLD):
        sys.exit(f"{binary()} reports {version!r}; this study needs a clean build of {OLD} (old_engine.py build)")


def run_text(control, start: str) -> str:
    """step0_nhc's run.toml, with this study's first line and title."""
    text = control.run_toml("step0-nhc", start, f"{HERE.name}: Nose-Hoover on {OLD}", LENGTH_PS, control.seed(3))
    return f"# {HERE.name} (README.md): step0_nhc of the target-2 study on ucmd-engine {OLD}\n" + text.split("\n", 1)[1]


def run() -> int:
    control = load("control")
    control.UCMD, control.STUDY = binary(), HERE
    version = control.ucmd_version()
    require_old(version, control.build_commit(version))
    start = TARGET2 / "packages" / "step0_end.ucsys"
    if not start.exists():  # step0_cpu or step0_nhc of the target-2 study makes it from the pilot's last frame
        control.package_from_last_frame(TARGET2 / "packages" / f"{control.PILOT}.ucsys", TARGET2 / "runs" / "step0", start)
    folder = HERE / "runs" / "old_nhc"
    code = control.engine_run(folder, run_text(control, os.path.relpath(start, folder)), gpu=False)
    if code == 0:
        subprocess.run([str(control.PY), "-I", str(HERE / "old_engine.py"), "read"], check=True,
                       env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"})  # fmt: skip
    return code


def allowance(size_K: float, se_K: float) -> float:
    """The larger of 0.5 K, 2 SE and 10 % of the deficit (README, "Reading")."""
    return max(0.5, 2.0 * se_K, 0.1 * size_K)


def reading(old: dict, fixed: dict | None, step0) -> dict:
    """README, "Reading": both questions were fixed before the run. `old` and `fixed` hold per-frame arrays."""
    t0 = step0.T0_K
    t_on, se_on = step0.mean_se(old["T_on_K"])
    half, se_half = step0.mean_se(old["half_T_c_K"])
    rest, se_rest = step0.mean_se(old["T_on_K"] - (t0 - old["half_T_c_K"]))  # per frame: the errors are correlated
    deficit, cancelled = t0 - t_on, t0 - step0.CANCELLED_T_ON_K
    out = {
        "old": {"T_on_K": [t_on, se_on], "T_com_K": step0.mean_se(old["T_com_K"]), "deficit_K": deficit},
        "1_order_explains_this_run": {"half_T_c_K": [half, se_half], "rest_K": [rest, se_rest],
                                      "allowance_K": allowance(half, se_rest),
                                      "answer": "yes" if abs(rest) <= allowance(half, se_rest) else "no"},
        "2_size_of_the_cancelled_run": {"cancelled_deficit_K": cancelled, "difference_K": cancelled - deficit,
                                        "allowance_K": allowance(cancelled, se_on),
                                        "answer": "yes" if abs(cancelled - deficit) <= allowance(cancelled, se_on)
                                        else "no"},
    }  # fmt: skip
    if fixed is not None:
        f_on, f_se = step0.mean_se(fixed["T_on_K"])
        out["fixed"] = {"T_on_K": [f_on, f_se], "deficit_K": t0 - f_on}
    return out


def read() -> int:
    step0 = load("step0")
    fixed_run = TARGET2 / "runs" / "step0_nhc"
    fixed = step0.stats("step0_nhc", step0.SKIP_CPU_PS) if (fixed_run / "out" / "trajectory.h5").exists() else None
    step0.HERE = HERE
    out = reading(step0.stats("old_nhc", step0.SKIP_CPU_PS), fixed, step0)
    step0.dump(HERE / "result" / "result.json", out)
    print(json.dumps(out, indent=1, default=float))
    return 0


def main(argv: list[str]) -> int:
    commands = {"build": build, "run": run, "read": read}
    if len(argv) != 1 or argv[0] not in commands:
        print(__doc__, file=sys.stderr)
        return 2
    return commands[argv[0]]()


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
