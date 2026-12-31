"""Assemble the R1 parameter file from the POL-R1 QM results (host, NumPy only).

    python3 tools/qm/pol_r1_params.py [--results tools/qm/results] [--out tools/qm/results/r1_params.json]

Reads, per species of the target (EC, DMC, EMC, VC, Li, PF6; design docs/design/POL-R1-qm-inputs.md):
- `r1_minima_<SP>.json` (pol_r1_monomer.py minima): geometries, ESP, descriptors of the minima;
- `r1_snapshots_<SP>.json` (pol_r1_monomer.py snapshots), if present: descriptors of liquid snapshots;
- `r1_free_atoms.json`: free-atom α for the α-V split;
- `../r1_inputs/r_com.json`, if present: r_CoM of the pairs with an ion (design §4, Q5);
- `r1_li_overrides.json`, if present: the fitted Li⁺ pair overrides (design §3.4).

Writes `r1_params.json`, the file the builder's `qm-pol` source reads:
- per species and template atom: q' (two-stage RESP on the lowest minimum, design §2.2, except for
  the two choices of UnitcellMD#76: PF₆⁻ without the hyperbolic restraint, EMC jointly over its two
  nearly degenerate minima; CHARGE_CONFORMERS and UNRESTRAINED below), stored to 10⁻⁶ e with the
  smallest correction that makes the sum exactly the formal charge (c.round_charges), and α
  (α-V split of the molecular A, design §2.3; per atom and lumped onto the heavy atoms);
- per species: A, μ (mean and SD over the descriptor structures), the multi-conformer RESP and the
  ESP fit quality as reported quantities;
- K_LJ of every species pair: Eq. 14 for neutral pairs (no r_CoM needed) and, where r_CoM is
  given, for pairs with one ion; 1.0 for every Li⁺ pair (design §1, inherited from R0) and for
  PF₆⁻–PF₆⁻ (author 2026-12-11, polarizability.md §8: our assumption). A pair without data is
  listed under `missing_k_lj`, never filled.

Choices (defaults are the design's or, where it is silent, the recommendation in README "POL-R1"):
`--radii mk` (Merz–Kollman radii; species with F or P use mantina2009), `--descriptors snapshots`
(design §2.4, Q2; `lowest` or `boltzmann` only for reporting before the snapshot jobs ran).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pol_r1_common as c

FORMAT = "ucmd-qm-pol-params"
FORMAT_VERSION = 1
IONS = {"Li": 1, "PF6": -1}
# The two charge choices of UnitcellMD#76 (docs/design/polarizability.md §4, "R1 choices of #76"):
# EMC's two lowest minima lie 0.04 kcal/mol apart but give charges up to 0.07 e apart, so both
# enter one fit. PF₆⁻ has one free charge by symmetry; the restraint moves P by 0.36 e and doubles
# the ESP error, so it is off there. Every other species: the lowest minimum, restrained.
CHARGE_CONFORMERS = {"EMC": ("cc-g", "cc-t")}
UNRESTRAINED = frozenset({"PF6"})


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def charge_conformers(sp: str, m: dict) -> list[str]:
    """The minima whose ESP the species' charges are fitted to."""
    names = list(CHARGE_CONFORMERS.get(sp, (m["lowest"],)))
    missing = [n for n in names if n not in m["unique"]]
    if missing:
        raise SystemExit(f"{sp}: the charges need the minima {names}, but {missing} are not among {m['unique']}")
    return names


def resp_for(m: dict, names: list[str], radii: str, restrained: bool = True) -> dict:
    el, bonds, q = m["elements"], m["bonds"], m["charge"]
    confs = m["conformers"]
    use = radii if all(radii in confs[n]["esp"]["sets"] for n in names) else "mantina2009"

    def data(n):
        e = confs[n]["esp"]
        s = e["sets"][use]
        return np.array(e["xyz_angstrom"]), np.array(s["points_angstrom"]), np.array(s["esp_au"])

    xs, ps, vs = zip(*(data(n) for n in names), strict=True)
    fit = c.resp_two_stage(el, bonds, list(xs), list(ps), list(vs), q, restrained)
    rms = [c.esp_rms(x, p, v, fit["charges"]) for x, p, v in zip(xs, ps, vs, strict=True)]
    return {"radii": use, "conformers": names, "restrained": restrained, "charges": fit["charges"], "stage1": fit["stage1"],
            "classes": fit["classes"], "esp_rms_au": rms}  # fmt: skip


def descriptor_rows(sp: str, m: dict, results: Path, mode: str) -> tuple[list[dict], str]:
    if mode == "snapshots":
        f = results / f"r1_snapshots_{sp}.json"
        if not f.exists():
            raise SystemExit(f"{f} missing: run the snapshot job or choose --descriptors lowest/boltzmann")
        return [r["desc"] for r in json.loads(f.read_text())["snapshots"].values()], f.name
    rows = [m["conformers"][n]["desc"] for n in m["unique"]]
    if mode == "lowest":
        return [m["conformers"][m["lowest"]]["desc"]], f"r1_minima_{sp}.json (lowest minimum)"
    return rows, f"r1_minima_{sp}.json (Boltzmann over {len(rows)} minima)"


def species_entry(sp: str, results: Path, free: dict, radii: str, mode: str, inputs: dict) -> dict:
    f = results / f"r1_minima_{sp}.json"
    m = json.loads(f.read_text())
    inputs[f.name] = sha256(f)
    el, names = m["elements"], m["names"]
    if sp == "Li":
        d = m["conformers"]["Li"]["desc"]
        return {"charge": 1, "atoms": [{"name": names[0], "element": "Li", "q_e": 1.0,
                "alpha_A3": d["A_angstrom3"], "alpha_lumped_A3": d["A_angstrom3"]}],
                "A_A3": d["A_angstrom3"], "A_sd_A3": 0.0, "mu_D": 0.0, "mu_sd_D": 0.0,
                "descriptors": f"{f.name} ({d['level']})", "class": "qm-ours"}  # fmt: skip
    rows, origin = descriptor_rows(sp, m, results, mode)
    if mode == "boltzmann":
        w = np.array([m["boltzmann"]["weights"][n] for n in m["unique"]])
    else:
        w = np.full(len(rows), 1.0 / len(rows))
    a = np.array([r["A_angstrom3"] for r in rows])
    mu = np.array([r["mu_debye"] for r in rows])
    ratios = np.array([r["mbis_volume_ratios"] for r in rows])
    # α-V per structure, then the mean: Σ α_i = A holds for each structure and for the mean
    alphas = np.array([c.alpha_volume_split(ai, el, ri, free) for ai, ri in zip(a, ratios, strict=True)])
    alpha = (w[:, None] * alphas).sum(axis=0)
    lumped = c.lump_hydrogens(alpha, el, m["bonds"])
    restrained = sp not in UNRESTRAINED
    resp = resp_for(m, charge_conformers(sp, m), radii, restrained)
    multi = resp_for(m, m["unique"], radii, restrained) if len(m["unique"]) > 1 else None
    q = c.round_charges(resp["charges"], resp["classes"], m["charge"])

    def mean(x):
        return float((w * x).sum())

    def sd(x):
        return float(np.sqrt((w * (x - mean(x)) ** 2).sum()))

    return {
        "charge": m["charge"],
        "atoms": [{"name": n, "element": e, "q_e": qi, "alpha_A3": round(ai, 6),
                   "alpha_lumped_A3": round(li, 6)}
                  for n, e, qi, ai, li in zip(names, el, q, alpha, lumped, strict=True)],
        "A_A3": mean(a), "A_sd_A3": sd(a), "mu_D": mean(mu), "mu_sd_D": sd(mu),
        "mu_rms_D": float(np.sqrt((w * mu**2).sum())), "n_structures": len(rows),
        "descriptors": origin, "resp": {k: resp[k] for k in ("radii", "conformers", "restrained", "esp_rms_au")},
        "resp_multi_conformer": None if multi is None else
            {"conformers": multi["conformers"], "charges": multi["charges"], "esp_rms_au": multi["esp_rms_au"]},
        "class": "qm-ours",
    }


def k_lj_table(species: dict, r_com: dict) -> tuple[list[dict], list[list[str]]]:
    out, missing = [], []
    for a, b in combinations_with_replacement(sorted(species), 2):
        key = [a, b]
        if "Li" in key:
            out.append({"species": key, "K": 1.0, "class": "inherited-R0",
                        "origin": "LJ pairs with Li+ unscaled (OPLS&Pol main text; design §1)"})  # fmt: skip
            continue
        if key == ["PF6", "PF6"]:
            out.append({"species": key, "K": 1.0, "class": "author-assumption",
                        "origin": "author 2026-12-11 (polarizability.md §8): 1.0, not OPLS&Pol's"})  # fmt: skip
            continue
        sa, sb = species[a], species[b]
        qa, qb = sa["charge"], sb["charge"]
        if qa == 0 and qb == 0:
            r, cls, origin = 0.0, "qm-ours", "SI Eq. 14 from our A and μ (neutral pair: no r_CoM)"
        else:
            hit = r_com.get(tuple(key))
            if hit is None:
                missing.append(key)
                continue
            r, cls = hit["r_com_A"], "qm-ours+md"
            origin = f"SI Eq. 14 from our A, μ and r_CoM ({hit['source']})"
        k = c.k_lj_eq14(r, sa["A_A3"], sb["A_A3"], qa, qb, sa["mu_D"], sb["mu_D"])
        out.append({"species": key, "K": round(k, 6), "class": cls, "origin": origin,
                    **({"r_com_A": r} if r else {})})  # fmt: skip
    return out, missing


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", type=Path, default=HERE / "results")
    ap.add_argument("--r-com", type=Path, default=HERE / "r1_inputs" / "r_com.json")
    ap.add_argument("--species", nargs="+", default=list(c.TARGET_SPECIES))
    ap.add_argument("--radii", choices=["mk", "mantina2009"], default="mk")
    ap.add_argument("--descriptors", choices=["snapshots", "lowest", "boltzmann"], default="snapshots")
    ap.add_argument("--out", type=Path, default=HERE / "results" / "r1_params.json")
    a = ap.parse_args()
    inputs: dict[str, str] = {}
    ff = a.results / "r1_free_atoms.json"
    free_doc = json.loads(ff.read_text())
    inputs[ff.name] = sha256(ff)
    free = {e: v["alpha_iso_au"] for e, v in free_doc["atoms"].items()}
    species = {sp: species_entry(sp, a.results, free, a.radii, a.descriptors, inputs) for sp in a.species}
    r_com = {}
    if a.r_com.exists():
        doc = json.loads(a.r_com.read_text())
        inputs[a.r_com.name] = sha256(a.r_com)
        r_com = {tuple(sorted(p["species"])): {"r_com_A": p["r_com_A"], "source": doc["source"]} for p in doc["pairs"]}
    k_lj, missing = k_lj_table(species, r_com)
    try:
        head = subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()  # fmt: skip
    except (OSError, subprocess.CalledProcessError):
        head = None
    doc = {
        "format": FORMAT, "version": FORMAT_VERSION, "stage": "R1",
        "design": "docs/design/POL-R1-qm-inputs.md (UnitcellMD #57)",
        "generated": {"by": "tools/qm/pol_r1_params.py", "git_head": head, "date": time.strftime("%Y-%m-%d")},
        "smoke": any(json.loads((a.results / f"r1_minima_{sp}.json").read_text()).get("smoke") for sp in a.species),
        "choices": {"radii": a.radii, "descriptors": a.descriptors, "alpha_split": "alpha-V (MBIS volumes)",
                    "charges": "two-stage RESP on the lowest minimum, B3LYP5/def2-TZVP ESP; "
                               "EMC jointly over cc-g and cc-t; PF6 without the restraint (UnitcellMD#76)"},
        "units": {"q": "e", "alpha": "angstrom^3", "mu": "debye", "r": "angstrom"},
        "inputs": inputs, "species": species, "k_lj": k_lj, "missing_k_lj": missing,
    }  # fmt: skip
    ov = a.results / "r1_li_overrides.json"
    if ov.exists():
        inputs[ov.name] = sha256(ov)
        doc["li_pair_overrides"] = json.loads(ov.read_text())["overrides"]
    a.out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    print(f"{a.out}: {len(species)} species, {len(k_lj)} K_LJ, missing {missing}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
