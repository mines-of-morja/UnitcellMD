"""Criteria of README.md: each rerun against its original, analysed here by one script.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-11-29_engine-rerun/compare.py

Writes result.json next to this file. Runs that are not finished are listed and left out.
"""

from __future__ import annotations

import json
import math
import statistics as st
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parent
ROOT = STUDIES.parent
ANALYZE = ROOT / "ucmd-analysis/.venv/bin/ucmd-analyze"
T95_4 = 2.776  # two-sided 95 %, 4 degrees of freedom
BLOCKS = 5
GRAM_PER_AMU, CM3_PER_NM3 = 1.66053906660e-24, 1e-21
SETS = {
    "t2": ("2026-11-21_trial-t2-ec-model-1M", 1000.0,
           [f"t2_m{m}_s{s}/T20C" for m in (0, 1) for s in (1, 2, 3)]),
    "pilot": ("2026-11-19_transport-pilot", 1000.0, ["ec-emc_3-7w_1.0M/T20C"]),
    "solvents": ("2026-11-17_solvent-densities-tail-on", 250.0,
                 [f"{s}_pure/T{t}C" for s in ("dmc", "ec", "emc", "mp", "pc") for t in (25, 40)]),
    "ec": ("2026-11-20_ec-opls-test", 1000.0, ["ec_ligpargen_1000/T39C", "ec_oplsaa_1000/T39C"]),
    "npt1M": ("2026-11-17_electrolyte-npt-gpu", 1500.0, ["ec-emc_3-7w_1.0M/T20C"]),
    "wu": ("2026-11-20_water-spcfw-wu", 500.0, ["spcfw_512/T25.01C"]),
}  # fmt: skip


def blocks(values: list[float], n: int = BLOCKS) -> tuple[float, float]:
    """Mean and standard error from n equal blocks."""
    size = len(values) // n
    means = [st.fmean(values[k * size : (k + 1) * size]) for k in range(n)]
    return st.fmean(values), st.stdev(means) / math.sqrt(n)


def one_against_one(orig: tuple[float, float], new: tuple[float, float]) -> dict:
    d = new[0] - orig[0]
    limit = T95_4 * math.hypot(orig[1], new[1])
    return {"original": orig, "rerun": new, "difference": d, "limit": limit,
            "agrees": abs(d) <= limit, "twice_limit": abs(d) > 2 * limit}  # fmt: skip


def three_against_three(orig: list[float], new: list[float]) -> dict:
    s2 = (st.variance(orig) + st.variance(new)) / 2
    d = st.fmean(new) - st.fmean(orig)
    limit = T95_4 * math.sqrt(2 * s2 / 3)
    return {"original": orig, "rerun": new, "difference": d, "limit": limit,
            "agrees": abs(d) <= limit, "twice_limit": abs(d) > 2 * limit}  # fmt: skip


def package(run: Path) -> dict:
    """system.json of the package that the run's run.toml names."""
    toml = (run / "run.toml").read_text()
    rel = next(line.split("=", 1)[1].strip().strip('"') for line in toml.splitlines()
               if line.startswith("system ="))  # fmt: skip
    return json.loads(((run / rel).resolve() / "system.json").read_text())


def mass_amu(doc: dict) -> float:
    types = doc["molecule_types"]
    return sum(c["count"] * sum(a["mass_amu"] for a in types[c["molecule_type"]]["atoms"])
               for c in doc["components"])  # fmt: skip


def thermo(run: Path, skip_ps: float) -> dict[str, tuple[float, float]]:
    """Potential energy per atom and, under a barostat, the density; mean and block error."""
    lines = (run / "out/thermo.tsv").read_text().splitlines()
    names = lines[0].lstrip("# ").split("\t")
    rows = [dict(zip(names, map(float, x.split("\t")), strict=True)) for x in lines[1:] if x.strip()]
    rows = [r for r in rows if r["time_ps"] > skip_ps]
    doc = package(run)
    n = doc["atom_count"]
    m, s = blocks([r["potential_kjmol"] for r in rows])
    out = {"potential_kjmol_per_atom": (m / n, s / n)}
    if "[barostat]" in (run / "run.toml").read_text():
        f = mass_amu(doc) * GRAM_PER_AMU / CM3_PER_NM3
        out["density_g_cm3"] = blocks([f / r["volume_nm3"] for r in rows])
    return out


def tool(*args: str) -> dict:
    return json.loads(subprocess.run([str(ANALYZE), *args], capture_output=True, text=True,
                                     check=True).stdout)  # fmt: skip


def t2_metrics(traj: Path, skip: float) -> dict[str, float]:
    tr = tool("transport", str(traj), "--temperature-K", "293.15", "--cation", "Li", "--anion", "PF6",
              "--skip-ps", str(skip))  # fmt: skip
    sh = tool("shell", str(traj), "--skip-ps", str(skip), "--a", "Li:Li", "--b", "EC:O:1",
              "--r-cut-nm", "0.28")  # fmt: skip
    return {"kappa_NE_S_per_m": tr["kappa_NE_S_per_m"]["mean"], "D_Li_m2_per_s": tr["D_Li_m2_per_s"]["mean"],
            "EC_first_shell": sh["mean_contacts"]["EC:O:1"]}  # fmt: skip


def finished(run: Path) -> bool:
    toml = run / "run.toml"
    if not (run / "out/thermo.tsv").is_file() or not toml.is_file():
        return False
    steps = next(line.split("=")[1].strip() for line in toml.read_text().splitlines()
                 if line.startswith("steps ="))  # fmt: skip
    return any(x.startswith(steps + "\t") for x in (run / "out/thermo.tsv").read_text().splitlines()[-3:])


def main() -> None:
    result: dict = {"sets": {}, "not_finished": []}
    for name, (study, skip, runs) in SETS.items():
        res = result["sets"][name] = {}
        t2_rows: dict[str, dict[str, list[float]]] = {}
        for r in runs:
            orig, new = STUDIES / study / "runs" / r, HERE / "runs" / study / r
            if not finished(new):
                result["not_finished"].append(f"{name}/{r}")
                continue
            a, b = thermo(orig, skip), thermo(new, skip)
            res[r] = {q: one_against_one(a[q], b[q]) for q in a}
            if name == "pilot":
                ta = tool("transport", str(orig / "out/trajectory.repaired.h5"), "--temperature-K", "293.15",
                          "--skip-ps", str(skip), "--blocks", str(BLOCKS))  # fmt: skip
                tb = tool("transport", str(new / "out/trajectory.h5"), "--temperature-K", "293.15",
                          "--skip-ps", str(skip), "--blocks", str(BLOCKS))  # fmt: skip
                for q in ("kappa_S_per_m", "kappa_NE_S_per_m", "D_Li_m2_per_s", "D_PF6_m2_per_s"):
                    res[r][q] = one_against_one((ta[q]["mean"], ta[q]["sem"]), (tb[q]["mean"], tb[q]["sem"]))
            if name == "t2":
                model = r.split("_")[1]
                ma = t2_metrics(orig / "out/trajectory.h5", skip)
                mb = t2_metrics(new / "out/trajectory.h5", skip)
                for q in ma:
                    t2_rows.setdefault(f"{model} {q}", {"orig": [], "new": []})
                    t2_rows[f"{model} {q}"]["orig"].append(ma[q])
                    t2_rows[f"{model} {q}"]["new"].append(mb[q])
                for q in ("density_g_cm3", "potential_kjmol_per_atom"):
                    t2_rows.setdefault(f"{model} {q}", {"orig": [], "new": []})
                    t2_rows[f"{model} {q}"]["orig"].append(a[q][0])
                    t2_rows[f"{model} {q}"]["new"].append(b[q][0])
        if name == "t2":
            res["per_model"] = {k: three_against_three(v["orig"], v["new"])
                                for k, v in t2_rows.items() if len(v["orig"]) == 3}  # fmt: skip
    verdicts = [c for s in result["sets"].values() for r in s.values() for c in r.values()
                if isinstance(c, dict) and "agrees" in c]  # fmt: skip
    result["comparisons"] = len(verdicts)
    result["differs"] = sum(not c["agrees"] for c in verdicts)
    result["beyond_twice_limit"] = sum(c["twice_limit"] for c in verdicts)
    (HERE / "result.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("comparisons", "differs", "beyond_twice_limit", "not_finished")}))
    for name, s in result["sets"].items():
        for r, qs in s.items():
            for q, c in qs.items():
                if "agrees" in c:
                    print(f"{name:9s} {r:28s} {q:28s} {c['difference']:+.4g} (limit {c['limit']:.3g}) "
                          f"{'agrees' if c['agrees'] else 'DIFFERS'}")  # fmt: skip


if __name__ == "__main__":
    main()
