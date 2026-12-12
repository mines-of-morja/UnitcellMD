"""POL-R1 Li⁺ curves: interaction energies along the anchor→Li line at the `mp2cbs-cv` level, with
δCCSD(T)/aDZ at three points. Design: docs/design/POL-R1-qm-inputs.md §3.2–§3.3 (merged #57).

Runs in the Psi4 image, through run_psi4.sh, one curve per job:

    bash tools/qm/run_psi4.sh tools/qm/li_scan.py --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json \
        --system EC --reuse tools/qm/results/ai1_li.json --out tools/qm/results/r1_li_scan_EC.json
    ... li_scan.py --mp2-json tools/qm/results/r1_li_minima_mp2_aug-cc-pvtz.json --system VC \
        --reuse tools/qm/results/r1_li_cbs_cv.json --out tools/qm/results/r1_li_scan_VC.json
    ... li_scan.py ... --orientations inplane+ inplane- outofplane --offsets 0 --delta-at \
        --out tools/qm/results/r1_li_offaxis_EC.json                                   (R1-Li3, L5)

- Geometry: the MP2/aug-cc-pVTZ complex minimum (`complex_xyz` of a li_binding_qm.py result whose
  start name contains `_<SYSTEM>_`), partner rigid; Li⁺ moves along the line from the anchor
  (the O nearest to Li, i.e. the carbonyl O; P for PF₆⁻) to r0 + offset.
- `mp2cbs-cv` at every point: HF/aug-cc-pVQZ + MP2 correlation extrapolated aTZ/aQZ, Li in
  aug-cc-pwCVXZ with its 1s correlated, counterpoise (the first two steps of AI-1c's `cbs-cv`,
  ai1_ladder.cbs). δCCSD(T)/aDZ (the third step) at `--delta-at` (default −0.15, 0, +1.25 Å) and
  at the held-out `--heldout-delta` point (default none; +0.45 Å on EC and DMC, §3.2).
- `--reuse`: an ai1_ladder.py result with `cbs-cv` of the same system at the same geometry (the
  minimum, offset 0) supplies both parts there without recomputing (checked: identical geometry).
- The force-field side and the δ interpolation are on the host (pol_r1_params.py, the fit).

Each point is saved when done; a requeued job resumes. Energies in kcal/mol and kJ/mol.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import psi4

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pol_r1_common as c
from ai1_ladder import cbs


def complex_row(mp2_json: Path, system: str) -> dict:
    rows = json.loads(mp2_json.read_text())
    hits = [r for r in rows if f"_{system.upper()}_" in r["start"].upper()]
    if len(hits) != 1:
        raise SystemExit(f"{mp2_json}: {len(hits)} rows for {system}, expected 1")
    return hits[0]


def same_geometry(a: str, b: str, tol: float = 1e-6) -> bool:
    def coords(s: str) -> np.ndarray:
        out = []
        for ln in s.splitlines():
            p = ln.split()
            if len(p) == 4:
                try:
                    out.append([float(v) for v in p[1:]])
                except ValueError:
                    pass
        return np.array(out)

    x, y = coords(a), coords(b)
    return x.shape == y.shape and bool(np.abs(x - y).max() <= tol)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mp2-json", type=Path, required=True)
    ap.add_argument("--system", required=True, help="EC, DMC, EMC, VC, PF6FACE, ...")
    ap.add_argument("--offsets", type=float, nargs="+", default=list(c.SCAN_OFFSETS_A))
    ap.add_argument("--delta-at", type=float, nargs="*", default=list(c.DELTA_OFFSETS_A))
    ap.add_argument("--heldout-delta", type=float, nargs="*", default=[])
    ap.add_argument("--orientations", nargs="+", default=["radial"],
                    choices=["radial", "inplane+", "inplane-", "outofplane"])  # fmt: skip
    ap.add_argument("--reuse", type=Path, help="ai1_ladder.py result with cbs-cv at the minimum")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--memory", default="20 GB")
    ap.add_argument("--log-dir", type=Path, default=Path("tools/qm/out"))
    a = ap.parse_args()
    a.out, a.log_dir = a.out.resolve(), a.log_dir.resolve()
    row = complex_row(a.mp2_json, a.system)
    reuse_rows = json.loads(a.reuse.read_text()) if a.reuse else []
    partner_q = row.get("partner_charge", 0)
    _, el, xyz = c.parse_complex_xyz(row["complex_xyz"])
    a.log_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(a.log_dir)
    psi4.set_num_threads(a.threads)
    psi4.set_memory(a.memory)
    psi4.core.set_output_file(str(a.log_dir / f"{a.out.stem}.out"), True)

    res = json.loads(a.out.read_text()) if a.out.exists() else {
        "system": a.system, "design": "docs/design/POL-R1-qm-inputs.md §3",
        "geometry_source": f"{a.mp2_json.name}: {row['start']} (MP2/aug-cc-pVTZ complex minimum)",
        "anchor": f"{el[c.scan_anchor(el, xyz)]}{c.scan_anchor(el, xyz)}", "partner_charge": partner_q,
        "levels": {"mp2cbs-cv": "HF/aQZ + MP2 corl. CBS(aTZ,aQZ), Li aug-cc-pwCVXZ 1s correlated, CP",
                   "delta": "CCSD(T) - MP2, aug-cc-pVDZ (Li aug-cc-pwCVDZ), CP"},
        "points": [], "runs": []}  # fmt: skip
    res["runs"].append({"psi4": psi4.__version__, "image": os.environ.get("UCMD_PSI4_IMAGE"),
                        "image_id": os.environ.get("UCMD_PSI4_IMAGE_ID"),
                        "git_head": os.environ.get("UCMD_GIT_HEAD"), "threads": a.threads,
                        "argv": sys.argv[1:], "started": time.strftime("%Y-%m-%dT%H:%M:%S%z")})  # fmt: skip

    def save() -> None:
        a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")

    deltas = set(a.delta_at) | set(a.heldout_delta)
    todo = [(o, off) for o in a.orientations for off in sorted(set(a.offsets) | deltas)]
    for orient, off in todo:
        key = f"{orient}{off:+.2f}"
        pt = next((p for p in res["points"] if p["key"] == key), None)
        y, r = c.scan_geometry(el, xyz, off, orient)
        geo = c.dimer_string(el, y, partner_q)
        if pt is None:
            pt = {"key": key, "orientation": orient, "offset_angstrom": off, "r_angstrom": round(r, 6),
                  "geometry": geo, "levels": {}}  # fmt: skip
            res["points"].append(pt)
        if off in a.heldout_delta:
            pt["heldout_delta"] = True
        if orient == "radial" and off == 0.0 and reuse_rows:
            src = next((x for x in reuse_rows if x["system"] == f"Li-{a.system}"), None)
            if src and "cbs-cv" in src["levels"] and same_geometry(src["geometry"], geo):
                p = src["levels"]["cbs-cv"]["parts_kcalmol"]
                pt["levels"].setdefault("mp2cbs-cv", {"mp2cbs_kcalmol": round(p["hf_aug-cc-pvqz"] + p["corl_mp2_cbs"], 4),
                                                      "parts_kcalmol": {k: p[k] for k in p if k != "delta_ccsdt_aug-cc-pvdz"},
                                                      "reused_from": a.reuse.name})  # fmt: skip
                pt["levels"].setdefault("delta", {"parts_kcalmol": {"delta_ccsdt_aug-cc-pvdz": p["delta_ccsdt_aug-cc-pvdz"]},
                                                  "reused_from": a.reuse.name})  # fmt: skip
        dimer = psi4.geometry(geo, name=f"li_{a.system.lower()}")
        if "mp2cbs-cv" not in pt["levels"]:
            pt["levels"]["mp2cbs-cv"] = cbs(dimer, cv=True, steps=("q", "t"))
            save()
            print(a.system, key, "mp2cbs-cv", pt["levels"]["mp2cbs-cv"]["mp2cbs_kcalmol"], flush=True)
        if off in deltas and orient == "radial" and "delta" not in pt["levels"]:
            pt["levels"]["delta"] = cbs(dimer, cv=True, steps=("d",))
            save()
            print(a.system, key, "delta", pt["levels"]["delta"]["parts_kcalmol"], flush=True)
        save()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
