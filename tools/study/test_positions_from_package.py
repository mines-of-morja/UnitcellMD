"""Tests of positions_from_package.py (numpy only).

ucmd-builder/.venv/bin/pytest tools/study/test_positions_from_package.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import positions_from_package as pfp


def package(path: Path, *, charge: float, x: np.ndarray, drude: bool, mass: float = 1.008) -> Path:
    atoms = [
        {"name": "O1", "element": "O", "mass_amu": 15.999, "charge_e": -2 * charge},
        {"name": "H1", "element": "H", "mass_amu": mass, "charge_e": charge},
        {"name": "H2", "element": "H", "mass_amu": 1.008, "charge_e": charge},
    ]
    if drude:
        atoms[0]["drude"] = {"charge_e": -1.0, "k_kjmol_nm2": 418400.0, "mass_amu": 0.4}
    doc = {
        "spec_version": "0.2.0" if drude else "0.1.0",
        "cell_nm": [[2.0, 0, 0], [0, 2.0, 0], [0, 0, 2.0]],
        "molecule_types": {"W": {"atoms": atoms}},
        "components": [{"molecule_type": "W", "count": 2}],
        "atom_count": 6,
        "provenance": {"created_by": "test", "created_utc": "2026-12-12T00:00:00Z"},
    }
    path.mkdir()
    (path / "system.json").write_text(json.dumps(doc))
    np.save(path / "positions.npy", x)
    return path


def test_positions_and_cell_of_the_source_go_into_a_copy_of_the_target(tmp_path: Path) -> None:
    rng = np.random.default_rng(1)
    x_min, x_box = rng.random((6, 3)), rng.random((6, 3))
    src = package(tmp_path / "twin.ucsys", charge=0.4, x=x_min, drude=False)
    doc = json.loads((src / "system.json").read_text())
    doc["cell_nm"] = [[2.1, 0, 0], [0, 2.1, 0], [0, 0, 2.1]]
    (src / "system.json").write_text(json.dumps(doc))
    dst = package(tmp_path / "pol.ucsys", charge=0.5, x=x_box, drude=True)
    out = tmp_path / "out.ucsys"
    pfp.positions_from_package(src, dst, out, note="minimized as the fixed-charge twin")
    assert np.array_equal(np.load(out / "positions.npy"), x_min)
    new = json.loads((out / "system.json").read_text())
    old = json.loads((dst / "system.json").read_text())
    assert new["cell_nm"] == [[2.1, 0, 0], [0, 2.1, 0], [0, 0, 2.1]]
    assert new["molecule_types"] == old["molecule_types"]  # the model is the target's
    assert "minimized as the fixed-charge twin" in new["provenance"]["notes"]
    assert np.array_equal(np.load(dst / "positions.npy"), x_box)  # the target is unchanged


def test_packages_with_other_atoms_are_refused(tmp_path: Path) -> None:
    x = np.zeros((6, 3))
    src = package(tmp_path / "a.ucsys", charge=0.4, x=x, drude=False, mass=2.014)
    dst = package(tmp_path / "b.ucsys", charge=0.5, x=x, drude=True)
    with pytest.raises(ValueError, match="atom 1"):
        pfp.positions_from_package(src, dst, tmp_path / "out.ucsys", note="")
    assert not (tmp_path / "out.ucsys").exists()


def test_other_components_are_refused(tmp_path: Path) -> None:
    x = np.zeros((6, 3))
    src = package(tmp_path / "a.ucsys", charge=0.4, x=x, drude=False)
    doc = json.loads((src / "system.json").read_text())
    doc["components"] = [{"molecule_type": "W", "count": 1}, {"molecule_type": "W", "count": 1}]
    (src / "system.json").write_text(json.dumps(doc))
    dst = package(tmp_path / "b.ucsys", charge=0.5, x=x, drude=True)
    with pytest.raises(ValueError, match="components"):
        pfp.positions_from_package(src, dst, tmp_path / "out.ucsys", note="")
