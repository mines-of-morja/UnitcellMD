"""Neat DMC: diffusion and viscosity of one arm, with the protocol of the M1 control (README.md). Standard library.

    pipeline.py PLAN ARM STAGE [PART]      from the UnitcellMD root; PLAN is the plan.toml of a study folder

STAGE  start    the arm's package at its volume, then the 20 ps run that gives the thermostat target (ADR 0020)
       nvt      3 runs, Nose-Hoover tau 0.1 ps, a frame every 2 ps; the Green-Kubo start packages
       gk a|b   3 runs, Nose-Hoover tau 1 ps, pressure tensor every 3 fs
       dry      write every run.toml of the arm that can be written, start nothing

Inputs, start and restart of the runs are those of studies/2026-12-21_gruber-m1-control-A1/control.py, which is imported.
A finished run is skipped, a stopped one continues from its checkpoint. Data: $NEAT_DMC_DATA or ~/ucmd-runs/<study>.
CONTROL_SMOKE=1: a few steps on OpenMM's CPU platform (plumbing only).
"""

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
STAGE_SEED = {"dthalf": 1, "nvt": 2, "gk": 3}


def load_control():
    path = REPO / "studies/2026-12-21_gruber-m1-control-A1/control.py"
    spec = importlib.util.spec_from_file_location("m1_control", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Arm:
    def __init__(self, plan: Path, name: str):
        self.doc = tomllib.loads(plan.read_text())
        self.study = plan.resolve().parent
        self.name = name
        self.arm = self.doc["arms"][name]
        self.c = load_control()
        self.smoke = self.c.SMOKE
        self.data = self.folder(self.study.name, name)
        self.c.WORK = self.data
        # the bridge container sees $PWD and the folder above the engine; the data folder is elsewhere
        os.environ["UCMD_OPENMM_MOUNTS"] = str(self.data)

    def folder(self, study: str, arm: str) -> Path:
        top = Path(os.environ.get("NEAT_DMC_DATA", Path.home() / "ucmd-runs")) / study
        return top / "smoke" / arm if self.smoke else top / arm

    def seed(self, stage: str, replica: int = 1, part: int = 0) -> int:
        arm = list(self.doc["arms"]).index(self.name)
        return self.doc["seed"] + 1000 * arm + 100 * STAGE_SEED[stage] + 10 * replica + part

    def package(self, kind: str, replica: int = 0, part: str = "") -> Path:
        return self.data / "packages" / (f"{kind}_s{replica}{part}.ucsys" if replica else f"{kind}.ucsys")

    def run(self, stage: str, replica: int = 1, part: str = "") -> Path:
        return self.data / "runs" / stage / f"s{replica}{part}"

    def toml(self, stage: str, system: Path, replica: int, part: str = "") -> tuple[str, int]:
        p = self.doc["protocol"]
        steps = {"dthalf": 20_000, "nvt": p["nvt_steps"], "gk": p["gk_steps"]}[stage]
        if self.smoke:
            steps = 7 if stage == "gk" else 6
        temperature = p["T0_K"] if stage == "dthalf" else self.t_set()
        run = self.run(stage, replica, part)
        title = f"{self.study.name}: {self.name}, {stage} s{replica}{part}"
        seed = self.seed(stage, replica, "ab".index(part) if part else 0)
        rel = os.path.relpath(system, run)
        return self.c.run_toml(stage, rel, title, temperature, steps, seed), steps

    def t_set(self) -> float:
        return json.loads((self.data / "temperature.json").read_text())["T_set_K"]

    def base(self) -> Path:
        """The arm's package: from a finished NPT run, or made from another package by make_package.py."""
        out = self.package("nvt")
        if out.exists():
            return out
        src = self.arm["from"]
        out.parent.mkdir(parents=True, exist_ok=True)
        if "npt_run" in src:
            run = Path(os.path.expandvars(src["npt_run"])).expanduser()
            if self.smoke and os.environ.get("NEAT_DMC_SMOKE_NPT"):
                run = Path(os.environ["NEAT_DMC_SMOKE_NPT"])  # plumbing only: any finished NPT run
            check = [sys.executable, str(REPO / "tools/study/run_complete.py"), str(run)]
            if subprocess.run(check, check=False).returncode != 0:
                sys.exit(f"{run} is not complete; nothing started")
            self.c.package_from_run(run, out, self.doc["protocol"]["npt_average_ps"])
        else:
            other = self.folder(src["study"], src["arm"]) / "packages/nvt.ucsys"
            if not other.exists():
                sys.exit(f"{other} is missing: run the arm it belongs to first")
            maker = REPO / "studies/2026-12-31_m1-dmc-sensitivity/make_package.py"
            change = [f"--{k.replace('_', '-')}={v}" for k, v in self.arm["change"].items()]
            subprocess.run([str(self.c.PY), str(maker), str(other), str(out), *change], check=True)
        return out

    def start(self) -> None:
        base = self.base()
        text, steps = self.toml("dthalf", base, 1)
        run = self.run("dthalf")
        self.c.engine_run(run, text, "dthalf", steps)
        out = self.data / "temperature.json"
        if not out.exists():  # fixed once: the other inputs depend on it
            h5 = run / "out/trajectory.h5"
            skip = "0" if self.smoke else "5"
            done = subprocess.run(
                [str(self.c.PY), str(self.c.DTHALF), "1.0", skip, str(h5)],
                check=True, capture_output=True, text=True,
                env={**os.environ, "HDF5_USE_FILE_LOCKING": "FALSE"},
            )  # fmt: skip
            dt, t0 = json.loads(done.stdout)["dT_half_K"], self.doc["protocol"]["T0_K"]
            row = {"T0_K": t0, "dT_half_K": dt, "T_set_K": t0 - 2.0 / 3.0 * dt}
            out.write_text(json.dumps(row, indent=1) + "\n")
        print(out.read_text(), flush=True)

    def nvt(self) -> None:
        starts = self.doc["protocol"]["gk_starts_ps"]
        for r in self.c.REPLICAS:
            text, steps = self.toml("nvt", self.package("nvt"), r)
            run = self.run("nvt", r)
            self.c.engine_run(run, text, "nvt", steps)
            for part, ps in starts.items():
                at = ps * 2e-6 if self.smoke else ps
                self.c.package_from_frame(self.package("nvt"), run, at, self.package("gk", r, part))

    def gk(self, part: str) -> None:
        for r in self.c.REPLICAS:
            text, steps = self.toml("gk", self.package("gk", r, part), r, part)
            self.c.engine_run(self.run("gk", r, part), text, "gk", steps)

    def dry(self) -> None:
        """Every input file, with 294 K in place of a target that does not exist yet; starts nothing."""
        if not (self.data / "temperature.json").exists():
            self.t_set = lambda: 294.0
        jobs = [("dthalf", 1, "")]
        jobs += [("nvt", r, "") for r in self.c.REPLICAS]
        jobs += [("gk", r, p) for p in "ab" for r in self.c.REPLICAS]
        for stage, r, part in jobs:
            system = self.package("gk", r, part) if stage == "gk" else self.package("nvt")
            text, steps = self.toml(stage, system, r, part)
            doc = tomllib.loads(text)
            digest = hashlib.sha256(text.encode()).hexdigest()[:8]
            print(f"{self.name} {stage} s{r}{part}: {steps} steps, seed {doc['run']['seed']}, "
                  f"T {doc['velocities']['temperature_K']:.3f} K, {doc['system']}, run.toml {digest}")  # fmt: skip


def main(argv: list[str]) -> int:
    match argv:
        case [plan, arm, "start" | "nvt" | "dry" as stage]:
            getattr(Arm(Path(plan), arm), stage)()
        case [plan, arm, "gk", "a" | "b" as part]:
            Arm(Path(plan), arm).gk(part)
        case _:
            print(__doc__, file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
