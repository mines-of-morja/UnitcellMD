"""A0.1: gas-phase Li⁺–carbonate binding on a grid of Li⁺ Lennard-Jones (σ, ε).

    tools/oracle/.venv/bin/python tools/ffcheck/li_lj_map.py OUT/m1_EC.ucsys OUT/m0_EMC.ucsys \\
        OUT/m0_DMC.ucsys --out tools/ffcheck/results/li_lj_map_DATE.json [--jobs 4]

Design: docs/design/IM-A0-li-lj-and-charges.md §4, step A0.1 (issue #25). **A map, not a fit: no
parameter is chosen here.**

Each point is `li_binding_drude.run(..., charges="package", drude=False, lj="li", li_lj=(σ, ε))`:
our package's charges, solvent LJ and bonded terms, fixed charges, with only the Li⁺ σ and ε
replaced. Geometric mixing as in the package (OPLS-AA). This is the model of the "Li⁺ LJ alone"
table of tools/ffcheck/README.md, so its two cited corners are run as well and must reproduce it:

- package Li⁺ (Jensen & Jorgensen 2006, as built by ucmd-builder): `lj="package"`;
- paper Li⁺ (Wang & Wu 2026 SI Fig. 2, σ 1.506 Å, ε 0.165 kcal/mol): `lj="li"`.

Reported per point (kcal/mol, nm): E_bind and Li–O with Li⁺ on the carbonyl O, and whether the
lowest minimum of all starts is that carbonyl one. The band summary interpolates, at each ε, along
σ where Li–O crosses the target and the band edges, and reads E_bind and EC − X there.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime
import hashlib
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import li_binding_drude as ld

# The grid of issue #25: σ 0.12-0.30 nm linear, ε 0.002-0.8 kJ/mol logarithmic.
SIGMA_NM = tuple(round(0.12 + 0.01 * k, 2) for k in range(19))
EPSILON_KJMOL = tuple(float(f"{x:.6g}") for x in np.geomspace(0.002, 0.8, 16))
Q_LI = (1.0, 0.75)

# MP2/aug-cc-pVTZ Li–O of the Li⁺·carbonate complexes, 1.75-1.76 Å (tools/ffcheck/README.md,
# tools/qm); the band of the design: 1.76 ± 0.02 Å.
TARGET_LI_O_NM = 0.176
BAND_HALF_NM = 0.002

# Grid points are stored as a table, one line per point.
COLUMNS = ("solvent", "q_li_e", "sigma_nm", "epsilon_kjmol", "e_bind_kcalmol", "li_o_nm",
           "lowest_is_carbonyl", "e_bind_lowest_kcalmol")


def to_table(rows: list[dict]) -> dict:
    return {"columns": list(COLUMNS), "rows": [[r[c] for c in COLUMNS] for r in rows]}


def from_table(table: dict) -> list[dict]:
    return [dict(zip(table["columns"], r, strict=True)) for r in table["rows"]]


def dumps(out: dict) -> str:
    """JSON of the result; the `points` table with one row per line."""
    table = out["points"]
    text = json.dumps({**out, "points": "@POINTS@"}, indent=1, ensure_ascii=False)
    rows = ",\n  ".join(json.dumps(r) for r in table["rows"])
    block = f'{{"columns": {json.dumps(table["columns"])}, "rows": [\n  {rows}\n ]}}'
    return text.replace('"@POINTS@"', block) + "\n"


def point(job: tuple[str, float, str, tuple[float, float] | None]) -> dict:
    """One binding calculation. `job` = (package, q_Li, lj mode, (σ nm, ε kJ/mol) or None)."""
    path, q, lj, li_lj = job
    row = ld.run(Path(path), "exclude", True, lj=lj, charges="package", drude=False, q_li=q,
                 li_lj=li_lj)
    return {
        "package": Path(path).name,
        "solvent": row["solvent"],
        "q_li_e": q,
        "lj": lj,
        "sigma_nm": None if li_lj is None else li_lj[0],
        "epsilon_kjmol": None if li_lj is None else li_lj[1],
        "e_bind_kcalmol": row["e_bind_carbonyl_kcalmol"],
        "li_o_nm": row["li_o_carbonyl_nm"],
        "lowest_is_carbonyl": row["nearest_is_carbonyl_o"],
        "e_bind_lowest_kcalmol": row["e_bind_kcalmol"],
    }


def crossing(x: list[float], y: list[float], level: float) -> float | None:
    """Lowest x where the piecewise-linear y(x) crosses `level` (x ascending), or None."""
    for k in range(len(x) - 1):
        y0, y1 = y[k] - level, y[k + 1] - level
        if y0 == 0.0:
            return x[k]
        if y0 * y1 < 0.0:
            return x[k] + (x[k + 1] - x[k]) * y0 / (y0 - y1)
    if y and y[-1] == level:
        return x[-1]
    return None


def interp(x: list[float], y: list[float], at: float) -> float:
    return float(np.interp(at, x, y))


def band(points: list[dict], q: float, *, reference: str = "EC",
         target: float = TARGET_LI_O_NM, half: float = BAND_HALF_NM) -> list[dict]:
    """The Li–O band in the (σ, ε) plane at charge q, one row per ε.

    For each solvent: σ where its Li–O (carbonyl) equals target − half, target, target + half
    (linear in σ at fixed ε). E_bind of every solvent and the differences reference − X are
    interpolated at the σ where the reference solvent's Li–O equals the target, so that one Li⁺
    model is compared across solvents.
    """
    grid = [p for p in points if p["q_li_e"] == q and p["sigma_nm"] is not None]
    solvents = sorted({p["solvent"] for p in grid})
    rows = []
    for eps in sorted({p["epsilon_kjmol"] for p in grid}):
        curve = {}
        for s in solvents:
            pts = sorted((p for p in grid if p["solvent"] == s and p["epsilon_kjmol"] == eps),
                         key=lambda p: p["sigma_nm"])
            curve[s] = ([p["sigma_nm"] for p in pts], [p["li_o_nm"] for p in pts],
                        [p["e_bind_kcalmol"] for p in pts])
        row: dict = {"epsilon_kjmol": eps, "sigma_nm": {}}
        for s, (x, d, _) in curve.items():
            row["sigma_nm"][s] = {
                "low": crossing(x, d, target - half),
                "target": crossing(x, d, target),
                "high": crossing(x, d, target + half),
                "monotonic": bool(all(b >= a for a, b in itertools.pairwise(d))),
            }
        at = row["sigma_nm"][reference]["target"]
        row["sigma_at_target_nm"] = at
        if at is not None:
            e = {s: interp(x, eb, at) for s, (x, _, eb) in curve.items()}
            row["e_bind_kcalmol"] = {s: round(v, 3) for s, v in e.items()}
            row["li_o_nm"] = {s: round(interp(x, d, at), 4) for s, (x, d, _) in curve.items()}
            row["difference_kcalmol"] = {
                f"{reference}-{s}": round(e[reference] - e[s], 3) for s in solvents if s != reference
            }
        rows.append(row)
    return rows


def package_hash(path: Path) -> str:
    h = hashlib.sha256()
    for name in ("system.json", "positions.npy"):
        h.update((path / name).read_bytes())
    return h.hexdigest()


def git_commit() -> str:
    here = Path(__file__).resolve().parent
    try:
        out = subprocess.run(["git", "-C", str(here), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(here), "status", "--porcelain", "--", "*.py"],
                               capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return out + ("-dirty" if dirty else "")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("packages", nargs="+", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    import openmm

    corners = [(str(p), q, lj, None) for p in args.packages for q in Q_LI
               for lj in ("package", "li")]
    grid = [(str(p), q, "li", (s, e)) for p in args.packages for q in Q_LI
            for s in SIGMA_NM for e in EPSILON_KJMOL]
    with concurrent.futures.ProcessPoolExecutor(args.jobs) as pool:
        corner_rows = list(pool.map(point, corners))
        rows = list(pool.map(point, grid, chunksize=8))
    paper_sigma, paper_eps = ld.paper_lj_li()
    top = ld.load_topology(args.packages[0])
    li = ld._package_info(args.packages[0])["Li"][0][0]
    out = {
        "date": datetime.date.today().isoformat(),
        "tool": "tools/ffcheck/li_lj_map.py",
        "git": git_commit(),
        "design": "docs/design/IM-A0-li-lj-and-charges.md §4 A0.1 (issue #25)",
        "model": "li_binding_drude.run(charges='package', drude=False, lj='li', li_lj=(σ, ε)): "
                 "package charges, solvent LJ and bonded terms; only the Li⁺ σ, ε replaced; "
                 "geometric mixing; OpenMM Reference platform, vacuum, no cutoff",
        "openmm": openmm.__version__,
        "packages": {p.name: {"sha256": package_hash(p)} for p in args.packages},
        "units": {"energy": "kcal/mol", "length": "nm", "epsilon": "kJ/mol", "charge": "e"},
        "grid": {"sigma_nm": list(SIGMA_NM), "epsilon_kjmol": list(EPSILON_KJMOL),
                 "q_li_e": list(Q_LI)},
        "cited_li_lj": {
            "package (Jensen & Jorgensen 2006, ucmd-builder library)": {
                "sigma_nm": float(top.sigma_nm[li]), "epsilon_kjmol": float(top.epsilon_kjmol[li])},
            "paper (Wang & Wu 2026 SI Fig. 2)": {"sigma_nm": paper_sigma,
                                                "epsilon_kjmol": paper_eps},
        },
        "target_li_o_nm": TARGET_LI_O_NM,
        "band_half_width_nm": BAND_HALF_NM,
        "corners": corner_rows,
        "points": to_table(rows),
        "band": {str(q): band(rows, q) for q in Q_LI},
    }
    args.out.write_text(dumps(out), encoding="utf-8")
    print(f"wrote {args.out}: {len(rows)} grid points, {len(corner_rows)} corners", file=sys.stderr)


if __name__ == "__main__":
    main()
