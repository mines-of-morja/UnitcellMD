import numpy as np
import pytest
from static_chain import KE, classes, pair_energy, typed_like_ec

LJ = {"sigma_nm": 0.3, "epsilon_kjmol": 0.5}


def build(elements, bonds, charges):
    atoms = [{"element": e, "charge_e": q, "type": "t"} for e, q in zip(elements, charges, strict=True)]
    return {"atoms": atoms, "bonds": [{"atoms": list(b)} for b in bonds]}


def ec():
    bonds = [(0, 1), (0, 2), (0, 3), (2, 4), (3, 5), (4, 5), (4, 6), (4, 7), (5, 8), (5, 9)]
    return build("COOOCCHHHH", bonds, [0.86, -0.5, -0.45, -0.45, 0.21, 0.21, 0.03, 0.03, 0.03, 0.03]), {"t": LJ}


def emc():
    bonds = [(0, 1), (0, 2), (0, 3), (1, 5), (3, 4), (5, 6), *((6, h) for h in (7, 8, 9)), (5, 10), (5, 11), *((4, h) for h in (12, 13, 14))]
    return build("COOOCCCHHHHHHHH", bonds, [0.0] * 15)


def test_classes():
    assert classes(emc()) == ["CO", "OS", "O=", "OS", "CX", "CX", "CT", "HT", "HT", "HT", "HX", "HX", "HX", "HX", "HX"]
    assert classes(ec()[0]) == ["CO", "O=", "OS", "OS", "CX", "CX", "HX", "HX", "HX", "HX"]


def test_typed_like_ec_is_neutral_and_keeps_ecs_ch2():
    q, sigma, eps = typed_like_ec(emc(), ec())
    assert q.sum() == pytest.approx(0, abs=1e-12)
    assert q[5] == pytest.approx(0.21)  # CH2: EC's own charge comes out
    assert q[4] == pytest.approx(0.18)  # OCH3: one hydrogen more
    assert (sigma == 0.3).all() and (eps == 0.5).all()


def test_pair_energy():
    p = (np.array([1.0, -0.5]), np.array([0.3, 0.4]), np.array([0.5, 0.2]))
    r = np.array([[0.5, 0.6], [0.7, 0.8]])
    lj = coulomb = 0.0
    for i in range(2):
        for j in range(2):
            s, e = np.sqrt(p[1][i] * p[1][j]), np.sqrt(p[2][i] * p[2][j])
            lj += 4 * e * ((s / r[i, j]) ** 12 - (s / r[i, j]) ** 6)
            coulomb += KE * p[0][i] * p[0][j] / r[i, j]
    assert pair_energy(r, p) == pytest.approx((lj, coulomb))
