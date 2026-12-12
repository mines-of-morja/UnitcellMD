"""Box compositions and GPU cost of the Gruber campaign (docs/design/gruber-campaign.md §4 and §8).

    python3 -I docs/research/gruber/plan_numbers.py

Standard library only. Every literature number is read from the ledger (docs/research/summary/literature.json):
the solvent densities (Lehnert 2025 SI Table S2), the atomic weights (IUPAC) and the measured density and viscosity of
the electrolyte (Gruber 2026 SI1). The speeds are our own measurements, named where they are set.

Composition rule (§4 of the design, Q2-Q4 there):
- EC:DMC:EMC 30:35:35 vol % of the pure solvents -> mole ratio through the pure densities;
- VC is 1.5 wt % of the whole electrolyte (salt included);
- the salt count fixes the nominal c at the measured density of the sample at the reference temperature:
  n_salt = c * V, V = m_total / rho_exp(c, T_ref).
"""

from __future__ import annotations

import json
from pathlib import Path

LEDGER = Path(__file__).resolve().parents[1] / "summary" / "literature.json"
E = json.loads(LEDGER.read_text(encoding="utf-8"))["entries"]
AVOGADRO = 6.02214076e23  # 1/mol, CODATA 2018 (exact)

w = E["iupac_atomic_weights"]["value"]
FORMULA = {"EC": "C3H4O3", "DMC": "C3H6O3", "EMC": "C4H8O3", "VC": "C3H2O3"}


def molar_mass(formula: str) -> float:
    m, i = 0.0, 0
    while i < len(formula):
        el = formula[i]
        i += 1
        num = ""
        while i < len(formula) and formula[i].isdigit():
            num += formula[i]
            i += 1
        m += w[el] * int(num or 1)
    return m


M = {k: molar_mass(f) for k, f in FORMULA.items()}
M["LiPF6"] = w["Li"] + w["P"] + 6 * w["F"]
ATOMS = {"EC": 10, "DMC": 12, "EMC": 15, "VC": 8, "LiPF6": 8}
HEAVY = {"EC": 6, "DMC": 6, "EMC": 7, "VC": 6, "LiPF6": 8}  # Drude particles: every non-H atom, Li+ included
RHO_PURE = {k: E["lehnert2025_si_table_s2_component_densities"]["value"][k] for k in ("EC", "DMC", "EMC")}
VOL_FRAC = {"EC": 0.30, "DMC": 0.35, "EMC": 0.35}
W_VC = 0.015
T_REF = "25"
G = E["gruber2026_si1_eta_rho_grid"]["value"]
CS = G["c_mol_L"]


def rho_exp(c: float, t: str = T_REF) -> float:
    return G["rho_g_cm3"][t][CS.index(c)]


def eta_exp(c: float, t: str) -> float:
    return G["eta_mPas"][t][CS.index(c)]


def composition(c: float, n_carbonates: int) -> dict:
    mol_per_ml = {k: VOL_FRAC[k] * RHO_PURE[k] / M[k] for k in VOL_FRAC}
    tot = sum(mol_per_ml.values())
    n = {k: n_carbonates * v / tot for k, v in mol_per_ml.items()}
    m_solv = sum(n[k] * M[k] for k in n) / AVOGADRO  # g
    rho = rho_exp(c)
    # m_tot (1 - W_VC) = m_solv + n_salt M_salt / N_A,  n_salt = c 1e-3 (m_tot / rho) N_A
    m_tot = m_solv / ((1 - W_VC) - c * 1e-3 * M["LiPF6"] / rho)
    cnt = {k: round(v) for k, v in n.items()}
    cnt["VC"] = round(W_VC * m_tot * AVOGADRO / M["VC"])
    cnt["LiPF6"] = round(c * 1e-3 * m_tot / rho * AVOGADRO)
    mass = sum(cnt[k] * M[k] for k in cnt) / AVOGADRO
    vol_cm3 = mass / rho
    out = dict(cnt)
    out["atoms"] = sum(ATOMS[k] * cnt[k] for k in cnt)
    out["particles"] = out["atoms"] + sum(HEAVY[k] * cnt[k] for k in cnt)
    out["edge_nm"] = (vol_cm3 * 1e21) ** (1 / 3)
    out["c_at_rho_exp"] = cnt["LiPF6"] / AVOGADRO / (vol_cm3 * 1e-3)
    out["w_VC"] = cnt["VC"] * M["VC"] / AVOGADRO / mass
    out["molality"] = cnt["LiPF6"] / (sum(cnt[k] * M[k] for k in ("EC", "DMC", "EMC", "VC")) * 1e-3)
    return out


def box(c: float) -> int:
    """Carbonate molecules (EC + DMC + EMC) per box: 1000 for c <= 0.5 M, else 500 (design Q5)."""
    return 1000 if c <= 0.5 else 500


# ---- speeds (ns/day), measured on the MI50, HIP mixed precision ----
PLAIN_7036 = (99.0, 46.0)  # plain model, 7036-atom box: range given in the brief of 2026-12-12 (46.5: POL-D3 timing)
DRUDE_COST = 1.39  # complete Drude model against plain LJ, POL-D3 GPU timing (ucmd-engine validation/pol-d3-drude)
# Green-Kubo runs, pressure tensor every 3 fs: 7.3-8.4 ns/day at 12 975 atoms (2026-12-08 Gruber GK runs); the lower
# end, scaled to 7036 atoms
GK_PLAIN_7036 = 7.3 * 12975 / 7036
NPT_NS, NVT_NS = 9.0, 90.0  # 3 x 3 ns NPT; 3 x 30 ns NVT
ETA_TRANSPORT_MAX = 25.0  # mPa s: planning proxy for where transport is attempted (design §5)
TEMPS = ["-20", "-5", "10", "25", "45"]


def gk_ns(eta: float) -> float:
    return 6.0 if eta <= 5 else 12.0


def point_days(c: float, t: str, drude: bool = True) -> tuple[float, float]:
    n_atoms = composition(c, box(c))["atoms"]
    f = (1 / DRUDE_COST) if drude else 1.0
    eta = eta_exp(c, t)
    days = []
    for s7 in PLAIN_7036:
        md = s7 * 7036 / n_atoms * f
        gk = GK_PLAIN_7036 * 7036 / n_atoms * f
        npt = NPT_NS if eta <= 25 else 15.0
        d = npt / md
        if transported(c, t):
            d += NVT_NS / md + gk_ns(eta) / gk
        days.append(d)
    return days[0], days[1]


def transported(c: float, t: str) -> bool:
    return eta_exp(c, t) <= ETA_TRANSPORT_MAX or (c, t) == (3.0, "25")


SET_A = [(1.0, t) for t in TEMPS] + [(c, "25") for c in (0.25, 0.5, 1.2, 2.0, 3.0)]
SET_B = [(c, t) for c in (0.25, 1.2, 3.0) for t in TEMPS if (c, t) not in SET_A]
SET_C = [(c, t) for c in CS for t in TEMPS if (c, t) not in SET_A + SET_B]

if __name__ == "__main__":
    print("molar masses g/mol:", {k: round(v, 3) for k, v in M.items()})
    for n_carb in (500, 1000):
        print(f"\n{n_carb} carbonates; c fixed at rho_exp({T_REF} C)")
        print("c_nom  LiPF6  EC  DMC  EMC  VC  atoms  particles  edge_nm  c_achieved  w_VC  molality")
        for c in CS:
            r = composition(c, n_carb)
            print(
                f"{c:5.2f} {r['LiPF6']:5d} {r['EC']:4d} {r['DMC']:4d} {r['EMC']:4d} {r['VC']:3d} {r['atoms']:6d}"
                f" {r['particles']:6d} {r['edge_nm']:7.2f} {r['c_at_rho_exp']:9.3f} {r['w_VC']:7.4f} {r['molality']:7.3f}"
            )
            assert abs(r["w_VC"] - W_VC) < 0.0015 and abs(r["c_at_rho_exp"] / c - 1) < 0.05
    print("\nGPU days (fast-slow), R1 Drude model:")
    for name, s in (("A", SET_A), ("B", SET_B), ("C", SET_C)):
        days = [point_days(c, t) for c, t in s]
        nt = sum(transported(c, t) for c, t in s)
        print(
            f"set {name}: {len(s)} points, {nt} with transport: {sum(d[0] for d in days):.1f}-{sum(d[1] for d in days):.1f}"
        )
    a1 = [(1.0, t) for t in TEMPS]
    days = [point_days(c, t, drude=False) for c, t in a1]
    print(f"M1 control on A1: {sum(d[0] for d in days):.1f}-{sum(d[1] for d in days):.1f}")
    for c, t in SET_A:
        print(
            f"  {c:4.2f} M {t:>3} C  eta_exp {eta_exp(c, t):6.2f}  days {point_days(c, t)[0]:.2f}-{point_days(c, t)[1]:.2f}"
        )
    print("set C without transport:", [(c, t) for c, t in SET_C if not transported(c, t)])
    print("set B without transport:", [(c, t) for c, t in SET_B if not transported(c, t)])
