"""zeta_ab_initio.py: Lorentz–Lorenz / Clausius–Mossotti and the ECC ζ (no Psi4).

python -m pytest tools/qm/test_zeta_ab_initio.py
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import polarizability as pol
import zeta_ab_initio as zeta

# hand-computed: N = 0.01 Å⁻³, α = 10 Å³ → R = (4π/3)·0.1 = 0.41887902047863906, and from
# n² = (1 + 2R)/(1 − R): n = 1.7783239952964425, ε∞ = 3.1624362322471016, ζ = 0.5623272264474519
R_HAND = 0.41887902047863906
N_HAND = 1.7783239952964425


def test_inverse_consistency():
    for n in (1.1, 1.333, 1.6, 2.4):
        r = (n * n - 1.0) / (n * n + 2.0)
        assert zeta.refractive_index(r) == pytest.approx(n, rel=1e-12)


def test_hand_computed_value():
    r = zeta.clausius_mossotti_rhs(0.01, 10.0)
    assert r == pytest.approx(R_HAND, rel=1e-12)
    n = zeta.refractive_index(r)
    assert n == pytest.approx(N_HAND, abs=1e-9)


def test_estimate_full_path_and_unit_conversion():
    # 10 particles in 1 nm³ = 0.01 Å⁻³; α chosen so the volume is exactly 10 Å³
    alpha_au = 10.0 / zeta.BOHR3_TO_ANGSTROM3
    out = zeta.estimate([("X", 10, alpha_au)], volume_nm3=1.0)
    row = out["species"][0]
    assert row["number_density_inv_angstrom3"] == pytest.approx(0.01)
    assert row["alpha_volume_angstrom3"] == pytest.approx(10.0)
    assert row["contribution"] == pytest.approx(R_HAND, rel=1e-12)
    assert out["rhs"] == pytest.approx(R_HAND, rel=1e-12)
    assert out["n"] == pytest.approx(N_HAND, abs=1e-9)
    assert out["eps_inf"] == pytest.approx(out["n"] ** 2)
    assert out["zeta"] == pytest.approx(1.0 / out["n"])
    # contributions of two species add
    out2 = zeta.estimate([("X", 10, alpha_au), ("Y", 10, alpha_au)], volume_nm3=1.0)
    assert out2["rhs"] == pytest.approx(2.0 * R_HAND, rel=1e-12)


def test_bohr_cubed_to_angstrom_cubed_codata():
    assert zeta.BOHR3_TO_ANGSTROM3 == 0.14818471
    assert zeta.BOHR3_TO_ANGSTROM3 == pytest.approx(0.529177210903**3, rel=1e-7)


def test_unphysical_rhs_refused():
    with pytest.raises(ValueError, match="no physical refractive index"):
        zeta.refractive_index(1.0)
    with pytest.raises(ValueError, match="no physical refractive index"):
        zeta.refractive_index(-0.1)


def test_alpha_from_model_file(tmp_path):
    rng = np.random.default_rng(4)
    n = 2
    path = tmp_path / "M.npz"
    pol.write_model(
        path,
        molecule_type="M",
        elements=["C", "H"],
        xyz_ref_nm=rng.normal(size=(n, 3)),
        masses_amu=[12.011, 1.008],
        alpha0_au=np.diag([3.0, 6.0, 9.0]),
        dalpha_dx_au=np.zeros((3 * n, 3, 3)),
        qm_method="wb97x-d",
        qm_basis="aug-cc-pvdz",
        qm_code="psi4 1.9.1",
        qm_frozen_core=True,
        fd_step_angstrom=0.005,
        inputs_sha256="0" * 64,
    )
    assert zeta.alpha_from_model(path) == pytest.approx(6.0)


# -- input from a built system package (system.json 'components') ------------------------


def _model_file(tmp_path, alpha_iso=6.0):
    n = 2
    path = tmp_path / "M.npz"
    pol.write_model(
        path,
        molecule_type="M",
        elements=["C", "H"],
        xyz_ref_nm=np.zeros((n, 3)),
        masses_amu=[12.011, 1.008],
        alpha0_au=np.diag([alpha_iso - 1.0, alpha_iso, alpha_iso + 1.0]),
        dalpha_dx_au=np.zeros((3 * n, 3, 3)),
        qm_method="wb97x-d",
        qm_basis="aug-cc-pvdz",
        qm_code="psi4 1.9.1",
        qm_frozen_core=True,
        fd_step_angstrom=0.005,
        inputs_sha256="0" * 64,
    )
    return path


def _system_json(tmp_path, components):
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "system.json"
    doc = {"atom_count": 1, "components": components}
    path.write_text(json.dumps(doc), encoding="utf-8")
    return path


def test_read_system_counts(tmp_path):
    path = _system_json(
        tmp_path,
        [
            {"count": 47, "molecule_type": "Li"},
            {"count": 47, "molecule_type": "PF6"},
            {"count": 168, "molecule_type": "EC"},
            {"count": 5, "molecule_type": "EC"},  # duplicate: merged
        ],
    )
    assert zeta.read_system_counts(path) == [("Li", 47), ("PF6", 47), ("EC", 173)]
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"atom_count": 1}), encoding="utf-8")
    with pytest.raises(ValueError, match="no 'components'"):
        zeta.read_system_counts(bad)


def test_resolve_system_species_model_alpha_and_li_note(tmp_path):
    model = _model_file(tmp_path, alpha_iso=42.0)
    counts = [("Li", 20), ("PF6", 20), ("EC", 60)]
    species, notes = zeta.resolve_system_species(
        counts, models={"PF6": model}, alphas={"EC": 80.0}
    )
    assert species == [("PF6", 20, pytest.approx(42.0)), ("EC", 60, 80.0)]
    assert len(notes) == 1 and "Li" in notes[0] and "ignored" in notes[0]


def test_resolve_refuses_species_without_alpha(tmp_path):
    counts = [("EC", 60), ("PF6", 20)]
    with pytest.raises(ValueError, match="no polarizability for species 'PF6'"):
        zeta.resolve_system_species(counts, models={}, alphas={"EC": 80.0})
    species, notes = zeta.resolve_system_species(
        counts, models={}, alphas={"EC": 80.0}, ignore=["PF6"]
    )
    assert species == [("EC", 60, 80.0)]
    assert any("PF6" in note and "--ignore" in note for note in notes)


def test_resolve_refuses_model_and_alpha_both(tmp_path):
    model = _model_file(tmp_path)
    with pytest.raises(ValueError, match="both --model and --alpha"):
        zeta.resolve_system_species([("EC", 60)], {"EC": model}, {"EC": 80.0})


def test_resolve_refuses_everything_ignored():
    with pytest.raises(ValueError, match="every species was dropped"):
        zeta.resolve_system_species([("Li", 20)], {}, {})


def test_estimate_from_system_matches_manual_path(tmp_path):
    """--system + --alpha gives the same numbers as the manual --species path."""
    alpha_au = 10.0 / zeta.BOHR3_TO_ANGSTROM3  # exactly 10 Å³ as polarizability volume
    path = _system_json(tmp_path, [{"count": 10, "molecule_type": "EC"}])
    counts = zeta.read_system_counts(path)
    species, notes = zeta.resolve_system_species(counts, {}, {"EC": alpha_au})
    assert notes == []
    out = zeta.estimate(species, volume_nm3=1.0)
    assert out["rhs"] == pytest.approx(R_HAND, rel=1e-12)
    assert out["n"] == pytest.approx(N_HAND, abs=1e-9)
    # with a Li component the estimate is unchanged, and the note says why
    path_li = _system_json(
        tmp_path / "li", [{"count": 10, "molecule_type": "EC"}, {"count": 2, "molecule_type": "Li"}]
    )
    species_li, notes_li = zeta.resolve_system_species(
        zeta.read_system_counts(path_li), {}, {"EC": alpha_au}
    )
    assert zeta.estimate(species_li, volume_nm3=1.0)["n"] == pytest.approx(N_HAND, abs=1e-9)
    assert any("Li" in note for note in notes_li)
