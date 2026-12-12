"""GRU-2: M1 recipes of the Gruber campaign (docs/design/gruber-campaign.md §4), one per nominal c, box size and seed.

    python3 -I studies/2026-12-12_gruber-campaign/make_recipes.py

Counts come from docs/research/gruber/plan_numbers.py (the ledger's densities and atomic weights); nothing is typed
here but the force-field choice of the M1 control (the 2026-12-03 study's recipe) and the box rule of the design
(1000 carbonates for c <= 0.5 M, 500 above, plus 1000 carbonates at 1 M as the size check). Standard library only.
The R1 (qm-pol) recipes wait for the qm-pol source (POL-D6).
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLAN = HERE.parents[1] / "docs" / "research" / "gruber" / "plan_numbers.py"
SEEDS = {1: 20261221, 2: 20261222, 3: 20261223}
ZETA = 0.75  # M1 charge scaling of the 2026-12-03 study
EC_ITP = "../../../2026-11-20_ec-opls-test/external/ec-oplsaa-explicit.itp"


def plan():
    spec = importlib.util.spec_from_file_location("gruber_plan_numbers", PLAN)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def points(p) -> list[tuple[float, int]]:
    """(c, carbonates): the box of every c, and the 1000-carbonate size check at 1 M."""
    out = [(c, p.box(c)) for c in p.CS]
    return [*out, (1.0, 1000)] if (1.0, 1000) not in out else out


def stem(c: float, carbonates: int, replica: int) -> str:
    return f"m1_c{round(c * 100):03d}_n{carbonates}_s{replica}"


def recipe(p, c: float, carbonates: int, replica: int) -> str:
    n = p.composition(c, carbonates)
    return f'''# M1 control, {c:g} M LiPF6 in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, {carbonates} carbonates; counts of
# docs/research/gruber/plan_numbers.py at rho_exp(25 C) (design §4); zeta {ZETA}. Packing replica {replica}.
format = "ucmd-build"
version = "0.1"
name = "{stem(c, carbonates, replica)}"
description = "{c:g} M LiPF6, EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, {carbonates} carbonates, M1 (zeta {ZETA}), packing replica {replica}"
seed = {SEEDS[replica]}

[forcefield]
source = "library"
set = "opls-aa-carbonates"

[[component]]
name = "Li"
molecule = {{ library = "Li" }}
count = {n["LiPF6"]}
charge_scale = {ZETA}

[[component]]
name = "PF6"
molecule = {{ library = "PF6" }}
count = {n["LiPF6"]}
charge_scale = {ZETA}

[[component]]
name = "EC"
molecule = {{ smiles = "O=C1OCCO1" }}
count = {n["EC"]}

[component.forcefield]
source = "gromacs-top"
file = "{EC_ITP}"
citations = [
    {{ what = "EC: OPLS-AA atom types opls_771-777 with bonded types of oplsaaff.itp, topology 96-49-1.top", citation = "C. Caleman, P. J. van Maaren, M. Hong, J. S. Hub, L. T. Costa, D. van der Spoel, J. Chem. Theory Comput. 8, 61 (2012); files from virtualchemistry.org" }},
    {{ what = "OPLS-AA force field", citation = "W. L. Jorgensen, D. S. Maxwell, J. Tirado-Rives, J. Am. Chem. Soc. 118, 11225 (1996)" }},
]

[[component]]
name = "DMC"
molecule = {{ library = "DMC" }}
count = {n["DMC"]}

[[component]]
name = "EMC"
molecule = {{ library = "EMC" }}
count = {n["EMC"]}

[[component]]
name = "VC"
molecule = {{ library = "VC" }}
count = {n["VC"]}

[box]
length_nm = {n["edge_nm"]:.2f}

[packing]
method = "packmol"
tolerance_nm = 0.2
'''


def main() -> None:
    p = plan()
    out = HERE / "recipes"
    out.mkdir(exist_ok=True)
    for c, carbonates in points(p):
        for replica in SEEDS:
            (out / f"{stem(c, carbonates, replica)}.toml").write_text(
                recipe(p, c, carbonates, replica), encoding="utf-8", newline="\n"
            )


if __name__ == "__main__":
    main()
