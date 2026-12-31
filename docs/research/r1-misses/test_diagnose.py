"""The model side of diagnose.py: the Drude response against its closed form and against OpenMM's DrudeForce, the
induced ESP against a dipole's, and the stored QM of this note against R1's.

tools/oracle/.venv/bin/python -m pytest docs/research/r1-misses
"""

import json
import math
from pathlib import Path

import diagnose as d
import numpy as np
import pytest

X = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [-0.6, 1.1, 0.2], [-0.7, -1.1, 0.0]])
ALPHA = np.array([0.83, 0.79, 0.68, 0.67])


def test_two_atoms_without_damping_follow_silberstein():
    """α∥ = (α1 + α2 + 4 α1 α2/r³)/(1 − 4 α1 α2/r⁶), α⊥ = (α1 + α2 − 2 α1 α2/r³)/(1 − α1 α2/r⁶)."""
    a, b, r = 0.8, 0.7, 2.0
    t = d.model_tensor([[0, 0, 0], [r, 0, 0]], [a, b], a=math.inf)
    assert t[0, 0] == pytest.approx((a + b + 4 * a * b / r**3) / (1 - 4 * a * b / r**6))
    assert t[1, 1] == pytest.approx((a + b - 2 * a * b / r**3) / (1 - a * b / r**6))
    assert abs(t[0, 1]) < 1e-14


def test_far_atoms_add_up():
    assert np.trace(d.model_tensor(X * 1e3, ALPHA)) / 3 == pytest.approx(ALPHA.sum(), rel=1e-8)


def test_model_tensor_equals_openmm_drude():
    """Every pair screened, bonded pairs too (spec §5.4). Relaxed Drude dipoles in ±F, central difference."""
    mm = pytest.importorskip("openmm")
    unit = mm.unit
    ke = 138.93545764438198  # kJ mol⁻¹ nm e⁻², OpenMM's ONE_4PI_EPS0
    k = 1000 * 4.184 * 100  # ½ k d²: 1000 kcal mol⁻¹ Å⁻² (2 K_D)
    n = len(ALPHA)
    alpha_nm = ALPHA * 1e-3
    q = np.sqrt(alpha_nm * k / ke)

    def dipole(field):  # kJ mol⁻¹ nm⁻¹ e⁻¹
        s = mm.System()
        drude, ext = mm.DrudeForce(), mm.CustomExternalForce("-q*(fx*x+fy*y+fz*z)")
        ext.addPerParticleParameter("q")
        for name, f in zip(("fx", "fy", "fz"), field, strict=True):
            ext.addGlobalParameter(name, float(f))
        for _ in range(2 * n):
            s.addParticle(1.0)
        for i in range(n):
            drude.addParticle(n + i, i, -1, -1, -1, -q[i], alpha_nm[i], 1, 1)
            ext.addParticle(i, [q[i]])
            ext.addParticle(n + i, [-q[i]])
            for j in range(i):
                drude.addScreenedPair(i, j, d.THOLE_A)
        s.addForce(drude)
        s.addForce(ext)
        ctx = mm.Context(s, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
        core = X / 10
        dis = np.zeros((n, 3))
        for _ in range(200):  # fixed point: the spring balances the force of everything else
            ctx.setPositions(np.vstack([core, core + dis]))
            force = ctx.getState(getForces=True).getForces(asNumpy=True)
            force = force.value_in_unit(unit.kilojoule_per_mole / unit.nanometer)[n:]
            if np.abs(force).max() < 1e-9:
                break
            dis = dis + force / k
        return -(q[:, None] * dis).sum(axis=0)

    h = 1.0  # kJ mol⁻¹ nm⁻¹ e⁻¹, small: the point-dipole limit
    t = np.array([(dipole(h * e) - dipole(-h * e)) / (2 * h) for e in np.eye(3)]) * ke * 1e3  # Å³
    assert t == pytest.approx(d.model_tensor(X, ALPHA), rel=1e-5, abs=1e-6)


def test_induced_esp_of_one_atom_in_a_field():
    alpha, f, r = 0.8, 0.002, 3.0
    v = d.induced_esp([[0.0, 0.0, 0.0]], [alpha], [[r, 0, 0], [0, r, 0]], field=[f, 0, 0])
    assert v == pytest.approx([alpha / d.A3 * f / (r / d.c.BOHR_ANGSTROM) ** 2, 0.0])


def test_a_positive_charge_attracts_the_electrons():
    """The induced dipole points away from +q: positive ESP on the far side."""
    v = d.induced_esp([[0.0, 0.0, 0.0]], [0.8], [[4.0, 0, 0]], charge=(0.5, [-2.0, 0, 0]))
    assert v[0] > 0


def test_fixed_h_split_keeps_the_sum():
    m, free = d.minima("EC"), d.free_alpha()
    s = d.snapshots("EC")[0]
    a = d.split(s, m, free, fixed_h=0.134)
    assert a.sum() == pytest.approx(s["A_angstrom3"])
    assert all(a[i] == 0.134 for i, e in enumerate(m["elements"]) if e == "H")


def test_the_probe_reproduces_r1s_stored_esp():
    probe = json.loads((Path(d.HERE) / "probe_qm.json").read_text())
    for sp in d.SPECIES:
        m = d.minima(sp)
        stored = m["conformers"][m["lowest"]]["esp"]["sets"]["mk"]["esp_au"]
        assert np.abs(np.array(probe["steps"][f"gas_{sp}"]["esp_au"]) - stored).max() < 1e-6


def test_the_medium_rule_is_the_one_of_causes_md():
    assert d.medium_rule(1.5, 1.04, 1.0) == "supported"
    assert d.medium_rule(1.0, 1.06, 1.0) == "inconclusive"
    assert d.medium_rule(1.6, 1.0, 1.0) == "inconclusive"
    assert d.medium_rule(2.6, 1.0, 1.0) == "refuted"
