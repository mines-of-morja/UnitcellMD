"""Molecule counts for 1 M LiPF6 in EC:DMC:EMC 30:35:35 (vol %) + 1.5 wt % VC.

    python3 studies/2026-12-03_gruber-ecdmcemc-vc-25C/composition.py [N_SOLVENT_TOTAL]

Assumptions (README §2, to confirm by the author): the volume fractions refer to the three
solvents before salt and VC, from pure-component densities; the 1.5 wt % VC is of the whole
electrolyte; the ion count is fixed by the target 1 M at a first-guess electrolyte density,
then (as Lehnert 2025 SI S1.1) corrected from the NPT run. Densities EC/DMC/EMC: Lehnert 2025
SI Table S2 (manufacturer, g/ml, docs/lehnert2025-si-notes.md). VC 1.355 g/ml is from memory:
[unverified], check before the package is built.
"""
import sys

NA = 6.02214076e23  # 1/mol (CODATA 2018, exact)
M = {"EC": 88.062, "DMC": 90.078, "EMC": 104.105, "VC": 86.047, "LiPF6": 151.905}  # g/mol
ATOMS = {"EC": 10, "DMC": 12, "EMC": 15, "VC": 8, "LiPF6": 8}
RHO = {"EC": 1.321, "DMC": 1.069, "EMC": 1.006, "VC": 1.355}  # g/ml
VOL_FRAC = {"EC": 0.30, "DMC": 0.35, "EMC": 0.35}
C_M, W_VC, RHO_GUESS = 1.0, 0.015, 1.20  # mol/L, mass fraction, g/ml (NPT result 1.195 for EC:EMC)


def counts(n_solv: int) -> dict[str, int]:
    # solvent molecules per litre of pure solvent mixture, then scale to n_solv
    mol_per_ml = {k: VOL_FRAC[k] * RHO[k] / M[k] for k in VOL_FRAC}
    tot = sum(mol_per_ml.values())
    n = {k: n_solv * mol_per_ml[k] / tot for k in VOL_FRAC}
    m_solv = sum(n[k] * M[k] for k in n) / NA  # g
    # Li count n_li: mass_total = (m_solv + n_li*M_LiPF6/NA) / (1 - W_VC); VC = W_VC * mass_total
    # concentration: n_li / NA = C * V,  V = mass_total / RHO_GUESS  (ml -> L: 1e-3)
    n_li = 0.0
    for _ in range(50):
        m_tot = (m_solv + n_li * M["LiPF6"] / NA) / (1 - W_VC)
        n_li = C_M * 1e-3 * (m_tot / RHO_GUESS) * NA
    m_tot = (m_solv + n_li * M["LiPF6"] / NA) / (1 - W_VC)
    n["VC"] = W_VC * m_tot * NA / M["VC"]
    n["LiPF6"] = n_li
    return {k: round(v) for k, v in n.items()}, m_tot / RHO_GUESS  # type: ignore[return-value]


if __name__ == "__main__":
    n_solv = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    c, v_ml = counts(n_solv)
    atoms = sum(ATOMS[k] * c[k] for k in c)
    edge = (v_ml * 1e21) ** (1 / 3)  # nm
    print(f"counts: {c}")
    print(f"atoms {atoms}, first-guess box edge {edge:.2f} nm")
    m = sum(c[k] * M[k] for k in c)
    print(f"VC mass fraction {c['VC'] * M['VC'] / m:.4f}; "
          f"EC/DMC/EMC volume fractions "
          f"{[round(c[k] * M[k] / RHO[k] / sum(c[j] * M[j] / RHO[j] for j in VOL_FRAC), 3) for k in VOL_FRAC]}")
