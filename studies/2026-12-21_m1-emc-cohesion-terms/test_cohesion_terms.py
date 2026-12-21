"""Test of D2's decomposition on an EMC dimer (written before the computation). Needs OpenMM (oracle venv):

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-21_m1-emc-cohesion-terms/test_cohesion_terms.py

Two copies of the oracle's single-EMC reference package in a periodic box of 6 nm: the intermolecular terms from
`intermolecular_terms` (PME, LJ truncated at 1.4 nm) must equal the same dimer without a box and without cutoffs,
E_dimer − E_A − E_B, up to the periodic images and the LJ beyond the cutoff (both far below 0.1 kJ/mol here).
"""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools" / "oracle"))
oracle = pytest.importorskip("oracle")

spec = importlib.util.spec_from_file_location("d2", HERE / "cohesion_terms.py")
d2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d2)

EMC = ROOT / "tools" / "oracle" / "reference" / "molecules" / "EMC"


def dimer_package(tmp: Path, cell_nm: float | None, shift_nm: np.ndarray) -> Path:
    doc = json.loads((EMC / "system.json").read_text())
    x = np.load(EMC / "positions.npy")
    x = x - x.mean(axis=0)
    (name,) = {c["molecule_type"] for c in doc["components"]}
    doc = {**doc, "components": [{"molecule_type": name, "count": 2}], "atom_count": 2 * len(x),
           "cell_nm": None if cell_nm is None else (np.eye(3) * cell_nm).tolist()}  # fmt: skip
    d = tmp / f"dimer-{cell_nm}.ucsys"
    d.mkdir()
    (d / "system.json").write_text(json.dumps(doc))
    np.save(d / "positions.npy", np.vstack([x + 3.0, x + 3.0 + shift_nm]))
    return d


@pytest.mark.parametrize("shift", [(0.0, 0.0, 0.5), (0.0, 0.42, 0.25)])  # closest atoms 0.23, 0.26 nm
def test_intermolecular_terms_equal_the_isolated_dimer(tmp_path, shift):
    shift = np.array(shift)
    periodic = oracle.load_topology(dimer_package(tmp_path, 6.0, shift))
    isolated = oracle.load_topology(dimer_package(tmp_path, None, shift))
    (tmp_path / "s").mkdir()
    mol_top, n = d2.single_molecule_topology(oracle, EMC, tmp_path / "s")
    mol_sys = oracle.molecular_system(mol_top)
    liquid = oracle.molecular_system(periodic, cutoff_nm=1.4, lj_mode="truncate", ewald_tolerance=1e-6)
    got = d2.intermolecular_terms(oracle, liquid, mol_sys, n, periodic.positions_nm, periodic.cell_nm)

    full = oracle.energy_terms(oracle.molecular_system(isolated), isolated.positions_nm)
    a = oracle.energy_terms(mol_sys, isolated.positions_nm[:n])
    b = oracle.energy_terms(mol_sys, isolated.positions_nm[n:])
    for term in ("coulomb", "lj"):
        expected = full[term] - a[term] - b[term]
        assert got[term] == pytest.approx(expected, abs=0.1), term
    assert abs(got["coulomb"]) > 0.5 and got["lj"] < -1.0  # a real contact, not a trivial zero
    for term in ("bond", "angle", "dihedral", "improper", "lj14"):
        assert abs(got[term]) < 1e-6, term

