"""Tests of force_breakdown.py: the split of a force deviation into net and relative parts, and a run on the
28-particle bridge fixture (needs OpenMM and an engine checkout; skipped otherwise)."""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("force_breakdown", HERE / "force_breakdown.py")
fb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fb)

# 3 atoms, atoms 0 and 2 polarizable: particles 0, 1, 2 are atoms, 3 is the Drude of atom 0, 4 of atom 2
MASSES = np.array([15.6, 1.0, 11.6, 0.4, 0.4])
CORES = np.array([0, 2])


def test_equal_and_opposite_errors_have_no_net_part():
    df = np.zeros((5, 3))
    df[0], df[3] = [2.0, 0.0, 0.0], [-2.0, 0.0, 0.0]
    net, rel = fb.decompose(df, MASSES, 3, CORES)
    assert np.allclose(net, 0.0)
    assert np.allclose(rel[0], [-2.0, 0.0, 0.0])  # (m_c (-2) - m_d (2)) / (m_c + m_d)
    assert np.allclose(rel[1], 0.0)


def test_a_common_error_is_net_only_and_hydrogens_stay_net():
    df = np.zeros((5, 3))
    a = np.array([0.0, 1.0, 0.0])
    df[2], df[4] = a * MASSES[2], a * MASSES[4]  # the same acceleration error on core and Drude particle
    df[1] = [0.0, 0.0, 3.0]
    net, rel = fb.decompose(df, MASSES, 3, CORES)
    assert np.allclose(net[2], a * (MASSES[2] + MASSES[4]))
    assert np.allclose(rel[1], 0.0)
    assert np.allclose(net[1], [0.0, 0.0, 3.0])


def test_the_split_reconstructs_the_particle_errors():
    rng = np.random.default_rng(73)
    df = rng.normal(size=(5, 3))
    net, rel = fb.decompose(df, MASSES, 3, CORES)
    drudes = 3 + np.arange(len(CORES))
    m = MASSES[CORES, None] + MASSES[drudes, None]
    # back: dF_Drude = m_d / M net + rel, dF_core = m_c / M net - rel
    assert np.allclose(MASSES[drudes, None] / m * net[CORES] + rel, df[drudes])
    assert np.allclose(MASSES[CORES, None] / m * net[CORES] - rel, df[CORES])


def _engine() -> Path | None:
    root = os.environ.get("UCMD_ENGINE")
    candidates = [Path(root)] if root else [HERE.parents[1] / "ucmd-engine"]
    return next((p for p in candidates if (p / "bridge/tests/data/drude-ec2-lipf6.ucsys").is_dir()), None)


def test_fixture_run(tmp_path):
    pytest.importorskip("openmm")
    engine = _engine()
    if engine is None:
        pytest.skip("no engine checkout with the bridge fixture (set UCMD_ENGINE)")
    fixture = engine / "bridge/tests/data/drude-ec2-lipf6.ucsys"
    (tmp_path / "run.toml").write_text(
        f'spec_version = "0.2.0"\nsystem = "{fixture}"\n[run]\nsteps = 0\n'
        '[[providers]]\nkind = "force-field"\ncutoff_nm = 1.4\ncoulomb = "pme"\newald_tolerance = 1e-5\n'
        "dispersion_correction = true\n"
    )
    env = dict(os.environ, PYTHONPATH=str(engine / "bridge/src"), PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run(
        [
            sys.executable,
            str(HERE / "force_breakdown.py"),
            str(tmp_path / "run.toml"),
            str(tmp_path / "out"),
            "--top",
            "5",
        ],
        env=env,
        check=False,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert r.returncode == 0, r.stderr
    out = json.loads((tmp_path / "out/force_breakdown.json").read_text())
    assert out["particles"] == 28 + 20
    b = out["configs"]["relaxed"]["CPU"]["all"]
    assert len(b["top"]) == 5
    assert b["top"][0]["deviation_relative"] == pytest.approx(b["max_particle_relative"])
    assert {t["kind"] for t in b["top"]} <= {"core", "drude", "atom"}
    assert set(out["configs"]["relaxed"]["CPU"]) == {"all", "pme_direct"}
