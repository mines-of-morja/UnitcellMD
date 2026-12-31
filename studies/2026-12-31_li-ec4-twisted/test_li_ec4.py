"""The start structure of li_ec4.py: built from stored structures, the right senses, no symmetry left."""

import json

import li_ec4 as m
import numpy as np
import pytest


def fingerprint(x: np.ndarray) -> np.ndarray:
    """Sorted distances: equal for structures that differ by a rotation, a reflection or a new numbering."""
    return np.sort(np.linalg.norm(x[:, None] - x[None], axis=2)[np.triu_indices(len(x), 1)])


def build(senses) -> np.ndarray:
    flat, free = m.stored()
    x = m.split(flat)[1]
    return np.vstack([x[:1], *(m.place(free, r, s) for r, s in zip(m.rings(x), senses, strict=True))])


def test_the_committed_start_is_what_the_script_makes():
    el, x = m.make_start()
    assert m.START.read_text() == m.xyz_text(el, x)


def test_start_keeps_the_shell_and_twists_every_ring():
    x = m.make_start()[1]
    flat, free = m.stored()
    d = m.describe(x)
    assert [np.sign(t) for t in d["twist_deg"]] == list(m.SENSES)
    assert np.allclose(np.abs(d["twist_deg"]), abs(m.twist(free)), atol=0.01)
    assert d["li_o_angstrom"] == m.describe(m.split(flat)[1])["li_o_angstrom"]
    for ring in m.rings(x):  # each EC is the stored one: only rotated, shifted or mirrored, and its H relabelled
        assert np.allclose(fingerprint(ring), fingerprint(free), atol=1e-6)


def test_the_flat_cluster_is_symmetric_and_the_start_is_not():
    x = m.split(m.stored()[0])[1]
    assert m.symmetry(x, 0.02) == 4  # S4
    assert m.symmetry(m.make_start()[1], 0.5) == 1


def test_which_ring_is_inverted_does_not_matter():
    pattern = np.sign([m.twist(r) for r in m.rings(m.split(m.stored()[0])[1])])
    ones = [np.where(np.arange(4) == k, -pattern, pattern) for k in range(4)]
    assert any(list(s) == list(m.SENSES) for s in ones)
    prints = [fingerprint(build(s)) for s in ones]
    # 0.004 angstrom are left because the stored EC is not exactly C2-symmetric; the other class differs by 0.2
    assert all(np.allclose(p, prints[0], rtol=0, atol=5e-3) for p in prints)
    assert not np.allclose(fingerprint(build(-ones[0])), prints[0], rtol=0, atol=0.1)  # the other three-to-one class


@pytest.mark.parametrize(("energy", "twisted", "ok"), [(-1.0, True, True), (1.0, True, False), (-1.0, False, False)])
def test_gate(tmp_path, energy, twisted, ok):
    flat, free = m.stored()
    el, x = m.make_start() if twisted else m.split(flat)
    row = {
        "start": "s.xyz",
        "complex_xyz": [[e, *map(float, r)] for e, r in zip(el, x, strict=True)],
        "solvent_alone": [{"xyz_alone": [[e, *map(float, r)] for e, r in zip(el[1:11], free, strict=True)]}],
    }
    (tmp_path / "g.json").write_text(json.dumps([row]))
    lines = [f"  @DF-RKS Final Energy: {e:.14f}\n" for e in (-1375.0, m.E_FLAT + energy * 1e-3, -342.04)]
    (tmp_path / "g_s.out").write_text("".join(lines))
    passed, out = m.gate(tmp_path / "g.json")
    assert passed is ok
    assert out["optimizer_energies"] == 2
    assert out["below_flat_kcalmol"] == pytest.approx(-energy * 0.6275, abs=1e-3)
