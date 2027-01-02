"""One molecule, two molecules, one stored liquid: M1 and two replacements against quantum chemistry. numpy only, no engine, no dynamics.

python static_chain.py --packages DIR --root UNITCELLMD --frames DIR --runs DIR --d3 D3.json --out result.json      (README §3 has the paths)
"""

import argparse
import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
BOHR, KE, RT = 18.897261246257702, 138.935458, 2.479  # bohr per nm; kJ mol⁻¹ nm e⁻²; kJ/mol at 25 °C
AU6, AU8 = (2625.4996394799 * 0.0529177210903**n for n in (6, 8))  # C6, C8 in a.u. → kJ/mol nm⁶, nm⁸
BJ_HF = (0.9171, 0.3385, 2.8830)  # s8, a1, a2 (bohr) of D3(BJ)-HF
RC, SHELLS = 1.45, (0.0, 0.40, 0.60, 1e9)  # nm: cutoff between centres; closest heavy atoms (0.40 = contact, as in D3's pairs)
TARGET = {"EMC": 40.35, "DMC": 38.02}  # kJ/mol, docs/research/targets/targets.json
RUNS = {"EMC": ("emc_s1a", "emc_s2a", "emc_s3a"), "DMC": ("dmc_pure_T25C",)}
Params = tuple[np.ndarray, np.ndarray, np.ndarray]  # charge (e), sigma (nm), epsilon (kJ/mol) per atom


def molecule(package: Path) -> tuple[dict, dict]:
    doc = json.loads((package / "system.json").read_text())
    return next(iter(doc["molecule_types"].values())), doc["forcefield"]["atom_types"]


def neighbours(mol: dict) -> list[list[int]]:
    near: list[list[int]] = [[] for _ in mol["atoms"]]
    for b in mol["bonds"]:
        i, j = b["atoms"]
        near[i].append(j)
        near[j].append(i)
    return near


def classes(mol: dict) -> list[str]:
    """CO carbonyl C, O= carbonyl O, OS ether O, CX carbon at an O, CT methyl of the ethyl, HX and HT their hydrogens."""
    el, near = [a["element"] for a in mol["atoms"]], neighbours(mol)
    oxygens = [sum(el[j] == "O" for j in n) for n in near]
    out = []
    for e, n, o in zip(el, near, oxygens, strict=True):
        out.append({"C": "CO" if o == 3 else "CX" if o else "CT", "O": "O=" if len(n) == 1 else "OS"}.get(e, "H"))
    return [("HT" if out[n[0]] == "CT" else "HX") if c == "H" else c for c, n in zip(out, near, strict=True)]


def parameters(mol: dict, types: dict) -> Params:
    a = mol["atoms"]
    lj = [types[x["type"]] for x in a]
    return np.array([x["charge_e"] for x in a]), np.array([t["sigma_nm"] for t in lj]), np.array([t["epsilon_kjmol"] for t in lj])


def typed_like_ec(mol: dict, ec: tuple[dict, dict]) -> Params:
    """A linear carbonate with the published OPLS-AA types of M1's EC. Ethyl CH3: OPLS alkane charges −0.18 and +0.06. The carbon at an O
    gets the charge that makes its side of the molecule neutral, which is EC's own 0.21 for a CH2."""
    kinds = classes(ec[0])
    q, sigma, eps = (dict(zip(kinds, p.tolist(), strict=True)) for p in parameters(*ec))
    side = -(q["CO"] + q["O="] + 2 * q["OS"]) / 2
    mine, near = classes(mol), neighbours(mol)
    charge = {"CT": -0.18, "HT": 0.06} | {k: q[k] for k in ("CO", "O=", "OS", "HX")}
    qs = [side - q["HX"] * sum(mine[j] == "HX" for j in near[i]) if k == "CX" else charge[k] for i, k in enumerate(mine)]
    same = {"CT": "CX", "HT": "HX"}
    return np.array(qs), np.array([sigma[same.get(k, k)] for k in mine]), np.array([eps[same.get(k, k)] for k in mine])


def pair_energy(r: np.ndarray, p: Params) -> tuple[np.ndarray, np.ndarray]:
    """LJ (geometric mixing) and Coulomb between two molecules, kJ/mol; r is (..., atoms, atoms) in nm."""
    q, sigma, eps = p
    u = (np.sqrt(sigma[:, None] * sigma) / r) ** 6
    return (4 * np.sqrt(eps[:, None] * eps) * (u * u - u)).sum((-2, -1)), KE * (q[:, None] * q / r).sum((-2, -1))


def mean_se(v: np.ndarray) -> list[float]:
    return [float(np.mean(v)), float(np.std(v, ddof=1) / np.sqrt(len(v)))]


def esp(species: str, charges: np.ndarray) -> dict[str, float]:
    """Model against QM potential of the lowest conformer, on the points R1's charges were fitted to."""
    d = json.loads((REPO / f"tools/qm/results/r1_minima_{species}.json").read_text())
    e = d["conformers"][d["lowest"]]["esp"]
    points, v = np.array(e["sets"]["mk"]["points_angstrom"]), np.array(e["sets"]["mk"]["esp_au"])
    mine = (1 / (np.linalg.norm(points[:, None] - np.array(e["xyz_angstrom"])[None], axis=-1) / 10 * BOHR)) @ charges
    return {"rms_1e-3_au": float(1e3 * np.sqrt(np.mean((mine - v) ** 2))), "factor": float(mine @ v / (v @ v))}


def sapt(species: str) -> dict[str, dict]:
    if species == "EMC":
        d = json.loads((REPO / "studies/2026-12-21_m1-emc-pairs-qm/result.json").read_text())
    else:
        d = json.loads((REPO / "studies/2026-12-22_m1-dmc-ec-pairs/result.json").read_text())["readings"][species.lower()]
    return {p["id"]: p for p in d["pairs"]}


def pairs(species: str, runs: Path, sets: dict[str, Params]) -> dict:
    name = "2026-12-21_m1-emc-pairs-qm/pairs.json" if species == "EMC" else f"2026-12-22_m1-dmc-ec-pairs/pairs_{species.lower()}.json"
    geometry, qm = json.loads((runs / name).read_text()), sapt(species)
    ref = np.array([qm[p["id"]]["qm"]["total"] for p in geometry])
    out: dict = {"sapt2+_kjmol": float(ref.mean())}
    for label, p in sets.items():
        r = [np.linalg.norm(np.array(g["a_nm"])[:, None] - np.array(g["b_nm"])[None], axis=-1) for g in geometry]
        u = np.array([sum(pair_energy(x, p)) for x in r])
        out[label] = {"mean_kjmol": float(u.mean()), "minus_sapt_kjmol": mean_se(u - ref), "ratio": float(u.sum() / ref.sum())}
        if label == "M1":
            stored = np.array([qm[g["id"]]["m1"]["total"] for g in geometry])
            assert abs(u - stored).max() < 1e-6, "M1's stored pair energies are not repeated"
    return out


def liquid(species: str, frames: Path, sets: dict[str, Params], d3: dict, elements: list[str], n_frames: int = 9) -> dict:
    """ΔH_vap at fixed structure (Coulomb: direct sum over neutral molecules), and M1's LJ against QM dispersion by distance."""
    heavy = np.ix_(*[np.array([e != "H" for e in elements]).nonzero()[0]] * 2)
    c6, c8 = np.array(d3["C6_au"]) * AU6, np.array(d3["C8_au"]) * AU8
    s8, a1, a2 = BJ_HF
    r0 = (a1 * np.sqrt(np.array(d3["C8_au"]) / np.array(d3["C6_au"])) + a2) / BOHR
    energies: dict[str, list] = {k: [] for k in sets}
    shells, contacts, density = [], [], []
    for run in RUNS[species]:
        z = np.load(frames / f"{run}.npz")
        for f in range(1, len(z["times_ps"]), max(1, len(z["times_ps"]) * len(RUNS[species]) // n_frames)):
            x, box = z["positions_nm"][f].reshape(-1, len(elements), 3), z["boxes_nm"][f].diagonal()
            centre, n = x.mean(1), len(x)
            i, j = np.triu_indices(n, 1)
            shift = np.round((centre[i] - centre[j]) / box) * box
            keep = np.linalg.norm(centre[i] - centre[j] - shift, axis=1) < RC
            i, j, shift = i[keep], j[keep], shift[keep]
            total, by_shell, touching = {k: np.zeros(2) for k in sets}, np.zeros((3, 2)), 0
            for b in range(0, len(i), 4000):
                s = slice(b, b + 4000)
                r = np.linalg.norm(x[i[s]][:, :, None] - (x[j[s]] + shift[s][:, None])[:, None], axis=-1)
                shell = np.digitize(r[:, heavy[0], heavy[1]].min((1, 2)), SHELLS) - 1
                touching += int((shell == 0).sum())
                for label, p in sets.items():
                    lj, coulomb = pair_energy(r, p)
                    total[label] += lj.sum(), coulomb.sum()
                    if label == "M1":
                        dispersion = -(c6 / (r**6 + r0**6) + s8 * c8 / (r**8 + r0**8)).sum((1, 2))
                        for t in range(3):
                            by_shell[t] += lj[shell == t].sum(), dispersion[shell == t].sum()
            rho = n / box.prod()
            for label, (_, sigma, eps) in sets.items():
                c = 4 * np.sqrt(eps[:, None] * eps) * (sigma[:, None] * sigma) ** 3
                energies[label].append(total[label] / n + (-2 / 3 * np.pi * rho * c.sum() / RC**3, 0))
            shells.append(by_shell / n)
            contacts.append(2 * touching / n)
            density.append(rho)
    _, sigma, eps = sets["M1"]
    model_c6 = float((4 * np.sqrt(eps[:, None] * eps) * (sigma[:, None] * sigma) ** 3).sum())
    tail = -2 / 3 * np.pi * np.mean(density) / RC**3 * np.array([model_c6, c6.sum()])
    shell = np.mean(shells, 0)
    beyond = shell[1:].sum(0) + tail
    out: dict = {"frames": len(shells), "contacts_per_molecule": float(np.mean(contacts)), "C6_M1_over_D3": model_c6 / float(c6.sum()),
                 "M1_LJ_and_D3_dispersion_kjmol": {"contact": shell[0].tolist(), "beyond_contact": beyond.tolist()}}  # fmt: skip
    for label, e in energies.items():
        v = np.array(e)
        h = mean_se(-v.sum(1) + RT)
        out[label] = {"lj_kjmol": float(v[:, 0].mean()), "coulomb_kjmol": float(v[:, 1].mean()), "dhvap_fixed_kjmol": h,
                      "over_target_kjmol": h[0] - TARGET[species]}  # fmt: skip
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    for name in ("packages", "root", "frames", "runs", "d3", "out"):
        ap.add_argument(f"--{name}", type=Path, required=True)
    a = ap.parse_args()
    d3 = json.loads(a.d3.read_text())
    ec = molecule(a.root / "studies/2026-11-20_ec-opls-test/systems/ec_oplsaa_1000/minimized.ucsys")
    out: dict = {"esp": {}, "pairs": {}, "liquid": {}, "d3_over_sapt_dispersion": {}}
    # EC: its file has another atom order than the QM molecule, so charges go by class
    ec_qm, _ = molecule(a.packages / "ec_r1.ucsys")
    by_class = dict(zip(classes(ec[0]), parameters(*ec)[0], strict=True))
    out["esp"]["EC"] = {
        "M1": esp("EC", np.array([by_class[k] for k in classes(ec_qm)])),
        "QM charges": esp("EC", parameters(*molecule(a.packages / "ec_r1.ucsys"))[0]),
    }
    for species in ("EMC", "DMC"):
        mol, types = molecule(a.packages / f"{species.lower()}_m1.ucsys")
        m1 = parameters(mol, types)
        q = parameters(*molecule(a.packages / f"{species.lower()}_r1.ucsys"))[0]
        sets = {"M1": m1, "QM charges on M1's LJ": (q, *m1[1:]), "typed like EC": typed_like_ec(mol, ec)}
        elements = [x["element"] for x in mol["atoms"]]
        assert elements == d3[species]["elements"]
        out["esp"][species] = {k: esp(species, p[0]) for k, p in sets.items()}
        out["pairs"][species] = pairs(species, a.runs, sets)
        out["liquid"][species] = liquid(species, a.frames, sets, d3[species], elements)
        qm, mine = sapt(species), d3[species]["pairs_d3bj_kjmol"]
        out["d3_over_sapt_dispersion"][species] = sum(mine.values()) / sum(p["qm"]["disp"] for p in qm.values())
    a.out.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
