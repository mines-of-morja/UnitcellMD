"""Ion pairing and Li⁺ solvation of one Gruber NVT segment (added 2026-12-08, overnight summary).

    ucmd-analysis/.venv/bin/python analyze_structure.py RUN_DIR OUT.json [--stride 10] [--skip-ps 500]

One read of the trajectory (every `stride`-th frame after `skip-ps`), then with the tested
ucmd-analysis functions (`structure.rdf`, `structure.coordination`, `association.contacts`,
`association.clusters_with_blocks`, `association.shell_composition`):

- g(r) and first-minimum cutoffs for Li–P, Li–F and Li–O(carbonyl) of EC, DMC, EMC, VC;
- Li⁺–PF₆⁻ clusters with the Li–P cutoff (contact ion pairs, CIP) and the free-ion fractions;
- Li⁺ shell: mean carbonyl-O and PF₆⁻ contacts per Li⁺.

The free-ion fraction is the MD counterpart of the dissociation degree α_diss of Gruber et al.
2026 (Eq. 4–5), which counts electrically neutral contact pairs; it is reported next to the
fraction of cations in charged clusters (everything that carries current).
"""

from __future__ import annotations

import argparse
import json
import tomllib
from pathlib import Path

import numpy as np
from ucmd_analysis.association import clusters_with_blocks, contacts, shell_composition
from ucmd_analysis.io import read_h5md
from ucmd_analysis.structure import coordination, first_minimum, rdf

SOLVENTS = ("EC", "DMC", "EMC", "VC")
# The first-minimum search runs on r <= this (nm): g(Li–P) has a contact-pair peak at 0.33–0.37 nm and a
# higher solvent-separated peak near 0.69 nm, so the global search would take the second shell (fixed
# 2026-12-08 after looking at g(r) of segment a1, before any count was read).
SEARCH_MAX_NM = {"PF6:P": 0.55, "PF6:F": 0.45}
SEARCH_MAX_O_NM = 0.45


def alpha_diss(ka_l_per_mol: float, c_mol_per_l: float) -> float:
    """Gruber 2026 Eq. 5: degree of dissociation from the association constant (mass action)."""
    x = ka_l_per_mol * c_mol_per_l
    return (-1.0 + np.sqrt(1.0 + 4.0 * x)) / (2.0 * x)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--stride", type=int, default=10)
    ap.add_argument("--skip-ps", type=float, default=500.0)
    a = ap.parse_args()
    cfg = tomllib.loads((a.run_dir / "run.toml").read_text())
    path = a.run_dir / cfg["output"]["directory"] / cfg["output"]["trajectory"]["file"]
    every_ps = cfg["run"]["timestep_fs"] * 1e-3 * cfg["output"]["trajectory"]["every"]
    start = round(a.skip_ps / every_ps)
    traj = read_h5md(path, start=start, stride=a.stride)
    s, x, h = traj.system, traj.positions_nm, traj.boxes_nm
    vol = float(traj.volumes_nm3().mean())
    li = s.atoms_where("Li", "Li")
    groups = {"PF6:P": s.atoms_where("PF6", "P"), "PF6:F": s.atoms_where("PF6", "F")}
    groups |= {f"{m}:O:1": s.atoms_where(m, "O", bonded=1) for m in SOLVENTS}
    out: dict = {"run": str(a.run_dir), "frames": len(traj), "stride": a.stride,
                 "t_ps": [float(traj.times_ps[0]), float(traj.times_ps[-1])],
                 "volume_nm3": vol, "n_li": len(li), "rdf": {}}  # fmt: skip
    cuts = {}
    for name, b in groups.items():
        r, g = rdf(x, h, li, b, r_max_nm=1.0, bins=200)
        m = r <= SEARCH_MAX_NM.get(name, SEARCH_MAX_O_NM)
        n, rc = coordination(r, g, len(b) / vol, first_minimum(r[m], g[m]))
        cuts[name] = rc
        out["rdf"][name] = {"first_peak_nm": float(r[np.argmax(g)]), "g_max": float(g.max()),
                            "r_cut_nm": rc, "coordination": n,
                            "search_max_nm": SEARCH_MAX_NM.get(name, SEARCH_MAX_O_NM),
                            "r_nm": r.round(4).tolist(), "g": g.round(4).tolist()}  # fmt: skip
    cp = contacts(x, h, li, groups["PF6:P"], cuts["PF6:P"])
    out["clusters"] = clusters_with_blocks(cp, 5) | {"r_cut_nm": cuts["PF6:P"]}
    keys = ("PF6:P", *(f"{m}:O:1" for m in SOLVENTS))
    per = {k: contacts(x, h, li, groups[k], cuts[k]) for k in keys}
    out["shell"] = shell_composition(per)
    # per-Li⁺ counts in 5 blocks for errors
    blocks = np.array_split(np.arange(len(traj)), 5)
    out["shell_blocks"] = {
        k: [float(c[blk].sum(axis=2).mean()) for blk in blocks] for k, c in per.items()
    }
    a.out.write_text(json.dumps(out, indent=1))
    print(f"{a.out}: {len(traj)} frames; cuts {cuts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
