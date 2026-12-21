"""Tests of the cross-check's writer and analysis on made-up data (written before the runs).

    ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-21_emc-openmm-crosscheck/test_analyze.py
"""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import h5md_min

spec = importlib.util.spec_from_file_location("crosscheck", HERE / "analyze.py")
a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)

from ucmd_analysis import constants as c

N_MOL, MASS = 400, 10.0  # two atoms of 10 amu per molecule
D_NM2_PS = 1.0e-3  # 1e-9 m²/s
T_K = 298.15


def toy_system() -> str:
    atoms = [{"name": f"A{i}", "type": "t", "mass_amu": MASS, "charge_e": 0.0, "element": "X"} for i in range(2)]
    doc = {
        "spec_version": "0.1.0",
        "components": [{"molecule_type": "X", "count": N_MOL}],
        "molecule_types": {"X": {"atoms": atoms, "bonds": [{"atoms": [0, 1]}]}},
    }
    return json.dumps(doc)


def write_toy(path: Path, n_frames: int, seed: int) -> None:
    """Molecules whose centres random-walk with D (frames 1 ps apart) and whose centre velocities are Maxwellian at T_K;
    both atoms of a molecule move together."""
    rng = np.random.default_rng(seed)
    h5md_min.create(path, toy_system(), {"tool": "test"})
    com = np.cumsum(rng.normal(0.0, np.sqrt(2 * D_NM2_PS * 1.0), (n_frames, N_MOL, 3)), axis=0)
    com += rng.uniform(0, 5, (1, N_MOL, 3))
    sd_v = np.sqrt(c.BOLTZMANN_KJMOL_PER_K * T_K / (2 * MASS))  # nm/ps for a molecule of mass 2·MASS
    box = np.diag([5.0, 5.0, 5.0])
    for start in range(0, n_frames, 50):  # in blocks, as ref_run.py appends them
        stop = min(start + 50, n_frames)
        x = [np.repeat(com[k], 2, axis=0) + np.tile([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]], (N_MOL, 1))
             for k in range(start, stop)]  # fmt: skip
        v = [np.repeat(rng.normal(0.0, sd_v, (N_MOL, 3)), 2, axis=0) for _ in range(start, stop)]
        h5md_min.append(path, list(range(start * 1000, stop * 1000, 1000)), [float(k) for k in range(start, stop)],
                        x, v, [box] * (stop - start))  # fmt: skip


def test_per_atom_canonical_order():
    m, q, mol = h5md_min.per_atom(json.loads(toy_system()))
    assert len(m) == 2 * N_MOL and mol[:4].tolist() == [0, 0, 1, 1] and q.sum() == 0.0


def test_truncate_drops_frames_after_checkpoint(tmp_path):
    p = tmp_path / "t.h5"
    write_toy(p, 120, seed=1)
    assert h5md_min.frames(p) == 120
    h5md_min.truncate(p, 100)
    assert h5md_min.frames(p) == 100


def test_written_file_is_read_by_the_analysis_and_recovers_D_and_T(tmp_path):
    p = tmp_path / "t.h5"
    write_toy(p, 301, seed=2)
    res = a.analyse_run(p)
    d_expected = D_NM2_PS * c.NM2_PER_PS_IN_M2_PER_S
    assert res["D_m2_per_s"] == pytest.approx(d_expected, rel=0.1)
    assert res["T_com_K"] == pytest.approx(T_K, rel=0.01)
    assert res["trajectory_frames"] == 301


def test_ratio_and_reading():
    r, se = a.ratio((1.02, 0.01), (1.00, 0.01))
    assert r == pytest.approx(1.02) and se == pytest.approx(1.02 * np.hypot(0.01 / 1.02, 0.01))
    assert a.reading(1.02, 0.014) == "A"  # within 2 SE
    assert a.reading(1.05, 0.01) == "B"  # outside 2 SE, within 10 %
    assert a.reading(0.85, 0.01) == "C"
    assert a.reading(0.85, 0.1) == "A"  # a noisy ratio is not a finding
