"""The variants change what they should and nothing else; D and the shares are right on made-up data."""

import copy

import numpy as np
import pytest

from reading import diffusion, shares
from variants import LJ_SCALE, build


def packages():
    atoms = [{"element": "C", "charge_e": 0.5, "type": "T"}, {"element": "O", "charge_e": -0.5, "type": "T"}]
    torsion = {"atoms": [0, 1], "form": "ryckaert-bellemans", "params": {"c0_kjmol": 3.0, "c1_kjmol": -1.0}}
    mol = {"atoms": atoms, "bonds": [], "angles": [], "dihedrals": [torsion], "impropers": []}
    ff = {"atom_types": {"T": {"sigma_nm": 0.3, "epsilon_kjmol": 1.0}}, "scale_14_lj": 0.5, "scale_14_coulomb": 0.5, "combination_rule": "geometric"}
    m1 = {"cell_nm": 4, "components": 4, "atom_count": 4, "molecule_types": {"EMC": mol}, "forcefield": ff}
    r0 = copy.deepcopy(m1) | {"cell_nm": 3}
    r0["forcefield"]["lj_species_scale"] = [{"molecule_types": ["EMC", "EMC"], "epsilon_scale": LJ_SCALE}]
    for a, q in zip(r0["molecule_types"]["EMC"]["atoms"], (0.8, -0.8), strict=True):
        a["charge_e"], a["drude"] = q, {"charge_e": -1.0}
    return r0, m1


def summary(p):
    m = p["molecule_types"]["EMC"]
    eps, c0 = p["forcefield"]["atom_types"]["T"]["epsilon_kjmol"], m["dihedrals"][0]["params"]["c0_kjmol"]
    return m["atoms"][0]["charge_e"], eps, c0, "drude" in m["atoms"][0], p["cell_nm"]


def test_variants():
    got = {k: summary(p) for k, p in build(*packages()).items()}
    assert got == {
        "m1": (0.5, 1.0, 3.0, False, 3), "m1_lj": (0.5, LJ_SCALE, 3.0, False, 3), "q_r0": (0.8, LJ_SCALE, 3.0, False, 3),
        "no_torsion": (0.5, 1.0, 0.0, False, 3), "drude_qm1": (0.5, 1.0, 3.0, True, 3),
    }  # fmt: skip


def test_other_differences_are_refused():
    r0, m1 = packages()
    r0["molecule_types"]["EMC"]["dihedrals"][0]["params"]["c0_kjmol"] = 9.0
    with pytest.raises(AssertionError):
        build(r0, m1)


def test_diffusion_of_a_random_walk():
    x = np.cumsum(np.random.default_rng(1).normal(scale=np.sqrt(2 * 1e-3), size=(4000, 200, 3)), axis=0)  # D = 1e-3 nm²/ps
    assert diffusion(x) == pytest.approx(1.0, rel=0.06)


def test_shares_add_up():
    s = shares({"m1": (0.4, 0.01), "m1_lj": (0.44, 0.01), "q_r0": (0.7, 0.02), "r0": (1.0, 0.03), "no_torsion": (0.5, 0.01), "drude_qm1": (0.6, 0.02)})
    assert s["lj"][0] + s["charges"][0] + s["polarization"][0] == pytest.approx(1.0)
    assert s["lj"][0] + s["polarization_at_m1_charges"][0] + s["charges_with_drude"][0] == pytest.approx(1.0)
