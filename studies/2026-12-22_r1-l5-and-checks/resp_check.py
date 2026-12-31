"""README §3, "Checks": are the XC details of the ESP the cause of R1's missed charges and α?

    tools/oracle/.venv/bin/python studies/2026-12-22_r1-l5-and-checks/resp_check.py \
        studies/2026-12-22_r1-l5-and-checks/out --out studies/2026-12-22_r1-l5-and-checks/result/r1_checks.json

Reads out/r1_checks_<SP>.json (pol_r1_monomer.py minima --checks: a copy of the committed
r1_minima_<SP>.json plus the block `checks`) and writes the reduced file: every value the reading
uses, without the ESP points. No QM here; it takes seconds.

- **ESP:** RMS of V(b3lyp) − V(b3lyp5) over the RMS of V(b3lyp5), on identical points.
- **RESP:** the charges R1 uses (pol_r1_params.resp_for: two stages, restrained, MK radii), fitted
  once to the committed B3LYP5 ESP and once to the B3LYP ESP of the check, both compared with SI
  Table 7 of Wang & Wu 2026 (docs/research/opls-pol/parameters.json). The largest and the RMS
  deviation over all atoms, as in the design's band (≤ 0.05 e and ≤ 0.03 e).
  The check ran on the lowest minimum only. R1's EMC charges come from a joint fit over cc-g and
  cc-t (UnitcellMD#76), so for EMC this compares cc-g alone; the joint fit exists for B3LYP5 only and
  is listed beside it.
- **α:** the relative change from F = 0.001 to 0.002 a.u., and finite field against CPKS (B3LYP5).

Validation only: nothing here sets a parameter.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "tools/qm"), str(ROOT / "tools/ffcheck")]
import pol_r1_params as params
from li_binding_drude import label_atoms

SPECIES = ("EC", "DMC", "EMC")
RESULTS = ROOT / "tools/qm/results"
TABLE7 = ROOT / "docs/research/opls-pol/parameters.json"
BAND_E = {"max": 0.05, "rms": 0.03}  # POL-R1 design §6, R1-a


def table7_charges(sp: str, m: dict) -> np.ndarray:
    """q' of SI Table 7 on our atom order (labels as in SI Fig. 1, li_binding_drude.label_atoms)."""
    table = {a["label"]: a["q"] for a in json.loads(TABLE7.read_text())["molecules"][sp]["atoms"]}
    return np.array([table[lab] for lab in label_atoms(sp, m["elements"], m["bonds"])])


def deviation(q: np.ndarray, ref: np.ndarray) -> dict:
    d = np.asarray(q) - np.asarray(ref)
    return {"max_e": float(np.abs(d).max()), "rms_e": float(np.sqrt(np.mean(d**2)))}


def esp_difference(a: dict, b: dict) -> dict:
    """Relative RMS difference per point set; the points and the geometry must be identical."""
    if a["xyz_angstrom"] != b["xyz_angstrom"]:
        raise ValueError("the two ESPs are not at the same geometry")
    out = {}
    for name, s in a["sets"].items():
        t = b["sets"][name]
        if s["points_angstrom"] != t["points_angstrom"]:
            raise ValueError(f"{name}: the two ESPs are not on the same points")
        va, vb = np.array(s["esp_au"]), np.array(t["esp_au"])
        out[name] = {
            "points": len(va),
            "rms_esp_au": float(np.sqrt(np.mean(va**2))),
            "relative_rms_difference": float(
                np.sqrt(np.mean((vb - va) ** 2)) / np.sqrt(np.mean(va**2))
            ),
        }
    return out


def resp_comparison(sp: str, m: dict, esp_b3lyp: dict, radii: str = "mk") -> dict:
    """RESP charges from both ESPs of the lowest minimum, against each other and Table 7."""
    low = m["lowest"]
    other = copy.deepcopy(m)
    other["conformers"][low]["esp"] = esp_b3lyp
    q5 = np.array(params.resp_for(m, [low], radii)["charges"])
    q = np.array(params.resp_for(other, [low], radii)["charges"])
    ref = table7_charges(sp, m)
    out = {
        "conformer": low,
        "radii": radii,
        "names": m["names"],
        "q_table7_e": ref.tolist(),
        "q_b3lyp5_e": [round(x, 6) for x in q5.tolist()],
        "q_b3lyp_e": [round(x, 6) for x in q.tolist()],
        "b3lyp5_vs_table7": deviation(q5, ref),
        "b3lyp_vs_table7": deviation(q, ref),
        "b3lyp_vs_b3lyp5": deviation(q, q5),
    }
    joint = params.charge_conformers(sp, m)
    if joint != [low]:
        qj = np.array(params.resp_for(m, joint, radii)["charges"])
        out["b3lyp5_joint_vs_table7"] = {"conformers": joint, **deviation(qj, ref)}
    return out


def reduce_one(sp: str, path: Path) -> dict:
    raw = path.read_bytes()
    doc = json.loads(raw)
    committed = json.loads((RESULTS / f"r1_minima_{sp}.json").read_text())
    if any(doc[k] != committed[k] for k in ("elements", "names", "bonds", "lowest", "conformers")):
        raise SystemExit(f"{path.name}: not the committed r1_minima_{sp}.json plus checks")
    chk = doc["checks"]
    esp = chk["esp_b3lyp_vwn_rpa"]
    run = doc["runs"][-1]
    return {
        "conformer": doc["lowest"],
        "field_0.002": chk["field_0.002"],
        "b3lyp5_ff_vs_cpks": chk["b3lyp5_ff_vs_cpks"],
        "esp_b3lyp_vs_b3lyp5": {
            "levels": [esp["level"], doc["conformers"][doc["lowest"]]["esp"]["level"]],
            "sets": esp_difference(doc["conformers"][doc["lowest"]]["esp"], esp),
        },
        "resp": resp_comparison(sp, doc, esp),
        "run": {
            k: run[k]
            for k in ("psi4", "image", "image_id", "git_head", "threads", "started", "wall_s")
        },
        "raw_file": {
            "name": path.name,
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raw", type=Path, help="folder with r1_checks_<SP>.json")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    species = {sp: reduce_one(sp, a.raw / f"r1_checks_{sp}.json") for sp in SPECIES}
    doc = {
        "study": "2026-12-22_r1-l5-and-checks",
        "what": "reduced results of the B0 checks (README §3 and §4); resp_check.py",
        "band_table7_e": BAND_E,
        "species": species,
    }
    a.out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for sp, s in species.items():
        r, e = s["resp"], s["esp_b3lyp_vs_b3lyp5"]["sets"]["mk"]
        print(
            f"{sp} ({s['conformer']}): F step {100 * s['field_0.002']['rel_change']:+.4f} %, "
            f"FF - CPKS {100 * s['b3lyp5_ff_vs_cpks']['rel_diff']:+.4f} %, "
            f"ESP {100 * e['relative_rms_difference']:.3f} %; "
            f"RESP max/RMS e: b3lyp5 - T7 {r['b3lyp5_vs_table7']['max_e']:.3f}/"
            f"{r['b3lyp5_vs_table7']['rms_e']:.3f}, b3lyp - T7 {r['b3lyp_vs_table7']['max_e']:.3f}/"
            f"{r['b3lyp_vs_table7']['rms_e']:.3f}, b3lyp - b3lyp5 {r['b3lyp_vs_b3lyp5']['max_e']:.4f}/"
            f"{r['b3lyp_vs_b3lyp5']['rms_e']:.4f}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
