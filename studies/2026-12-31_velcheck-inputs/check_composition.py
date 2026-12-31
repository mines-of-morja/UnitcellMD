"""Composition, molarity, simulated density, constants and the measured values, recomputed without any project module's arithmetic.

python3 check_composition.py SI1.csv A1 REPO > composition.json       (REPO: UnitcellMD checkout with the ucmd-* repos)
"""

import csv
import json
import math
import re
import subprocess
import sys
from pathlib import Path

si1, a1, repo = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
NA = 6.02214076e23
AW = {
    "H": 1.008,
    "Li": 6.94,
    "C": 12.011,
    "O": 15.999,
    "F": 18.998403162,
    "P": 30.973761998,
}  # IUPAC conventional
M = {
    k: sum(AW[e] * int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f))
    for k, f in {
        "EC": "C3H4O3",
        "DMC": "C3H6O3",
        "EMC": "C4H8O3",
        "VC": "C3H2O3",
        "LiPF6": "LiPF6",
    }.items()
}
rows = [
    r
    for r in csv.reader(Path(si1).read_text().splitlines())
    if r and not r[0].startswith("#")
]
G = {(int(r[0]), float(r[1])): dict(zip(rows[0][2:], r[2:])) for r in rows[1:]}

# recipe: 500 carbonates, vol % through pure densities (Lehnert 2025 SI Table S2), 1.5 wt % VC of the whole, 1 mol/L at rho(25 C)
rho0, vf = (
    {"EC": 1.321, "DMC": 1.069, "EMC": 1.006},
    {"EC": 0.30, "DMC": 0.35, "EMC": 0.35},
)
n = {k: vf[k] * rho0[k] / M[k] for k in vf}
n = {k: 500 * v / sum(n.values()) for k, v in n.items()}
rho25 = float(G[25, 1.0]["rho_g_cm3"])
m_solv = sum(n[k] * M[k] for k in n)
m_tot = m_solv / (1 - 0.015 - 1e-3 * M["LiPF6"] / rho25)
n |= {"VC": 0.015 * m_tot / M["VC"], "LiPF6": 1e-3 * m_tot / rho25}
doc = json.loads((a1 / "packages/nvt/T25_s1.ucsys/system.json").read_text())
cnt = {c["molecule_type"]: c["count"] for c in doc["components"]}
mass = {
    k: sum(a["mass_amu"] for a in v["atoms"]) for k, v in doc["molecule_types"].items()
}
mbox = sum(cnt[k] * mass[k] for k in cnt)
vol = {k: cnt[k] * mass[k] / rho0[k] for k in rho0}
out = {
    "molar_mass": M,
    "wanted": n,
    "package": cnt,
    "max_mass_difference": max(abs(mass[k] - M[k]) for k in ("EC", "DMC", "EMC", "VC")),
    "vol_percent": {k: 100 * v / sum(vol.values()) for k, v in vol.items()},
    "wt_percent_VC": 100 * cnt["VC"] * mass["VC"] / mbox,
}
out["runs"] = {}
for t, name in ((45, "T45"), (25, "T25"), (10, "T10"), (-5, "Tm5"), (-20, "Tm20")):
    v = []
    for s in (1, 2, 3):
        with open(a1 / f"runs/npt/{name}_s{s}/out/thermo.tsv") as f:
            head = f.readline().lstrip("# ").split()
            it, iv = head.index("time_ps"), head.index("volume_nm3")
            x = [float(r[iv]) for r in map(str.split, f) if float(r[it]) > 1000]
        v.append(sum(x) / len(x))
    rho = [mbox / NA * 1e21 / x for x in v]
    r = sum(rho) / 3
    g = G[t, 1.0]
    out["runs"][str(t)] = {
        "rho": r,
        "rho_sd": (sum((x - r) ** 2 for x in rho) / 2) ** 0.5,
        "rho_exp": float(g["rho_g_cm3"]),
        "c_mol_L": cnt["Li"] / NA * 1e24 / (sum(v) / 3),
        "c_at_rho_exp": cnt["Li"] / (mbox / float(g["rho_g_cm3"])) * 1e3,
        "eta_exp_mPas": float(g["eta_mPas"]),
        "sigma_exp_mS_cm": float(g["sigma_mS_cm"]),
    }
led = json.loads((repo / "docs/research/summary/literature.json").read_text())[
    "entries"
]
bad = 0
for ent, cols in (
    (
        "gruber2026_si1_eta_rho_grid",
        (("eta_mPas", "eta_mPas"), ("rho_g_cm3", "rho_g_cm3")),
    ),
    ("gruber2026_si1_sigma_grid", (("sigma_mS_cm", "sigma_mS_cm"),)),
):
    e = led[ent]["value"]
    for k, col in cols:
        for t, vals in e[k].items():
            for c, x in zip(e["c_mol_L"], vals):
                bad += x is not None and abs(x - float(G[int(t), c][col])) > 0
out["ledger_values_that_differ_from_SI1"] = bad

# constants, CODATA 2018 from first principles against what every component uses
e, kb, eps0 = 1.602176634e-19, 1.380649e-23, 8.8541878128e-12
ref = {
    "kB": kb * NA / 1e3,
    "ke": e * e * NA / (4 * math.pi * eps0) * 1e6,
    "bar": 1e25 / NA,
}
used = {}
for name, py, path, mod in (
    ("builder", "ucmd-builder", "ucmd-builder/src", "ucmd_builder.constants"),
    ("bridge", "ucmd-engine/bridge", "ucmd-engine/bridge/src", "ucmd_bridge.constants"),
    ("analysis", "ucmd-analysis", "ucmd-analysis/src", "ucmd_analysis.constants"),
    ("inverse", "ucmd-inverse", "ucmd-inverse/src", "ucmd_inverse.constants"),
):
    code = f"import sys,json;sys.path.insert(0,{str(repo / path)!r});import {mod} as m;print(json.dumps({{k:v for k,v in vars(m).items() if isinstance(v,float)}}))"
    p = subprocess.run(  # noqa: PLW1510  (a missing module is reported by the caller)
        [str(repo / py / ".venv/bin/python"), "-c", code],
        capture_output=True,
        text=True,
    )
    used[name] = json.loads(p.stdout) if p.returncode == 0 else p.stderr[-300:]
out["constants_reference"], out["constants_used"] = ref, used
print(json.dumps(out, indent=1))
