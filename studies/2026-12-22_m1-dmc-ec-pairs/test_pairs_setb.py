"""Tests of set B's pair picking, geometry text, atom maps and M1 energies (written before any energy of the pairs).

    ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-22_m1-dmc-ec-pairs     # pick, xyz, maps, NBF
    tools/oracle/.venv/bin/python -m pytest studies/2026-12-22_m1-dmc-ec-pairs      # also ff (needs OpenMM)
"""

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
spec = importlib.util.spec_from_file_location("setb", HERE / "pairs_setb.py")
sb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sb)

EC_REF = ROOT / "tools" / "oracle" / "reference" / "molecules" / "EC" / "system.json"


# --- basis functions --------------------------------------------------------------------------------------------------


def test_basis_function_counts_match_plan():
    dmc = ["C", "O", "O", "O", "C", "C"] + ["H"] * 6
    ec = ["C", "O", "O", "C", "C", "O"] + ["H"] * 4
    assert sb.nbf(dmc + dmc, "aug-cc-pvtz") == 828  # PLAN.md: NBF of DMC–DMC
    assert sb.nbf(ec + ec, "aug-cc-pvtz") == 736  # PLAN.md: NBF of EC–EC
    assert sb.nbf(dmc + dmc, "aug-cc-pvdz") == 384
    assert sb.nbf(ec + ec, "aug-cc-pvdz") == 348


# --- geometry text ----------------------------------------------------------------------------------------------------


def test_xyz_text_is_d3s_geometry():
    """The cluster set and D3's qm must see the same characters, so that LRZ-22 and LRZ-23 share one hash."""
    p = {"elements": ["C", "O", "H"], "a_nm": [[0.0, 0.1, 0.2], [0.11, -0.05, 0.0], [0.3, 0.3, 0.3]],
         "b_nm": [[1.0, 1.1, 1.2], [1.11, 0.95, 1.0], [-0.123456789, 0.0, 2.0]]}  # fmt: skip
    # D3's construction (pairs_qm.py, qm), copied
    lines = ["0 1"] + [f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}" for e, (x, y, z) in zip(p["elements"], p["a_nm"])]
    lines += ["--", "0 1"] + [f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}" for e, (x, y, z) in
                              zip(p["elements"], p["b_nm"])]  # fmt: skip
    text = sb.xyz_text(p["elements"], p["a_nm"], p["b_nm"])
    assert text == "\n".join(lines) + "\n"
    assert sb.sha256(text) == hashlib.sha256(text.encode()).hexdigest()


# --- pick on a made-up trajectory -------------------------------------------------------------------------------------


def toy_trajectory(path: Path, n_frames: int = 30, seed: int = 1) -> dict:
    """A cubic lattice of 3-atom molecules (C, O, H), jittered, whole but not wrapped, written as H5MD-like datasets."""
    h5py = pytest.importorskip("h5py")
    rng = np.random.default_rng(seed)
    n_side, a = 4, 0.42
    box = n_side * a
    centres = np.array([[i, j, k] for i in range(n_side) for j in range(n_side) for k in range(n_side)], float) * a
    shape = np.array([[0.0, 0.0, 0.0], [0.12, 0.0, 0.0], [-0.05, 0.09, 0.0]])
    pos = []
    for _ in range(n_frames):
        c = centres + rng.normal(0, 0.03, centres.shape) + box * rng.integers(-1, 2, centres.shape)  # some unwrapped
        pos.append((c[:, None, :] + shape[None]).reshape(-1, 3))
    times = np.arange(n_frames) * 10.0
    with h5py.File(path, "w") as fh:
        fh["particles/all/position/value"] = np.array(pos, dtype=np.float32)
        fh["particles/all/position/time"] = times
        fh["particles/all/box/edges/value"] = np.array([np.eye(3) * box] * n_frames)
    doc = {"components": [{"molecule_type": "X", "count": len(centres)}],
           "molecule_types": {"X": {"atoms": [{"element": e} for e in ("C", "O", "H")]}}}  # fmt: skip
    return doc


def test_pick_follows_d3s_rule(tmp_path):
    traj = tmp_path / "t.h5"
    doc = toy_trajectory(traj)
    pairs = sb.pick_pairs(traj, doc, "X", 100.0, np.random.default_rng([7, 0]), "toy", n_pairs=12)
    assert len(pairs) == 12
    assert len({p["frame_index"] for p in pairs}) == 12  # one pair per frame
    assert all(p["time_ps"] >= 100.0 for p in pairs)  # inside the window
    assert [p["point"] for p in pairs] == [f"toy-{k:02d}" for k in range(1, 13)]
    for p in pairs:
        a, b = np.array(p["a_nm"]), np.array(p["b_nm"])
        heavy = np.array([e != "H" for e in p["elements"]])
        d = np.linalg.norm(a[heavy][:, None] - b[heavy][None], axis=-1).min()
        assert d < sb.CONTACT_NM  # a contact pair, partner shifted next to the molecule (no box needed any more)
        assert d == pytest.approx(p["closest_heavy_nm"], abs=1e-9)
        assert p["mol_a"] != p["mol_b"]
        assert p["xyz_sha256"] == sb.sha256(p["xyz"]) and p["xyz"] == sb.xyz_text(p["elements"], a, b)


def test_pick_is_repeatable_and_streams_differ(tmp_path):
    traj = tmp_path / "t.h5"
    doc = toy_trajectory(traj)
    one = sb.pick_pairs(traj, doc, "X", 100.0, np.random.default_rng([7, 0]), "toy")
    two = sb.pick_pairs(traj, doc, "X", 100.0, np.random.default_rng([7, 0]), "toy")
    other = sb.pick_pairs(traj, doc, "X", 100.0, np.random.default_rng([7, 1]), "toy")
    assert json.dumps(one) == json.dumps(two)
    assert [p["id"] for p in one] != [p["id"] for p in other]


def test_pick_needs_enough_frames(tmp_path):
    traj = tmp_path / "t.h5"
    doc = toy_trajectory(traj, n_frames=15)
    with pytest.raises(ValueError):
        sb.pick_pairs(traj, doc, "X", 100.0, np.random.default_rng(1), "toy", n_pairs=12)  # only 5 frames ≥ 100 ps


def test_seed_streams():
    assert sb.SEED == 20261222
    assert [sb.SOLVENTS[s]["stream"] for s in ("dmc", "ec")] == [0, 1]


# --- atom maps --------------------------------------------------------------------------------------------------------


def permuted(mt: dict, perm: list[int]) -> dict:
    """The molecule type with its atoms reordered: new atom j is old atom perm[j]."""
    inv = {old: new for new, old in enumerate(perm)}
    out = json.loads(json.dumps(mt))
    out["atoms"] = [mt["atoms"][i] for i in perm]
    for key in ("bonds", "angles", "dihedrals", "impropers"):
        for term in out.get(key, []):
            term["atoms"] = [inv[i] for i in term["atoms"]]
    return out


def test_atom_maps_of_ec():
    mt = json.loads(EC_REF.read_text())["molecule_types"]["EC"]
    maps = sb.atom_maps(mt, mt)
    assert maps[0] == list(range(10))  # identity first
    assert len(maps) == 8  # ring mirror × the two H of each CH2
    perm = [5, 9, 0, 3, 1, 8, 2, 4, 7, 6]
    target = permuted(mt, perm)
    found = sb.atom_maps(mt, target)
    assert perm in found and len(found) == 8
    x = np.random.default_rng(0).normal(size=(10, 3))
    for m in found:  # every map takes source coordinates to the target's order with the same elements
        assert [mt["atoms"][i]["element"] for i in m] == [a["element"] for a in target["atoms"]]
        assert x[m].shape == (10, 3)


def test_atom_maps_refuse_different_molecules():
    mt = json.loads(EC_REF.read_text())["molecule_types"]["EC"]
    broken = json.loads(json.dumps(mt))
    broken["bonds"] = broken["bonds"][:-1]
    with pytest.raises(ValueError):
        sb.atom_maps(mt, broken)


def test_model_hash_ignores_description_and_name():
    doc = json.loads(EC_REF.read_text())
    other = json.loads(json.dumps(doc))
    other["molecule_types"]["EC"]["description"] = "something else"
    other["forcefield"]["name"] = "another name"
    other["forcefield"]["atom_types"]["unused.type"] = {"sigma_nm": 0.3, "epsilon_kjmol": 0.1}
    assert sb.model_sha256(doc, "EC") == sb.model_sha256(other, "EC")
    other["forcefield"]["atom_types"]["EC.opls_806"]["epsilon_kjmol"] *= 1.01
    assert sb.model_sha256(doc, "EC") != sb.model_sha256(other, "EC")


# --- ff (oracle venv) -------------------------------------------------------------------------------------------------


def ec_pair(shift_nm: float) -> dict:
    x = np.load(EC_REF.parent / "positions.npy")
    elements = [a["element"] for a in json.loads(EC_REF.read_text())["molecule_types"]["EC"]["atoms"]]
    return {"id": f"toy{shift_nm}", "elements": elements, "a_nm": x.tolist(), "b_nm": (x + [shift_nm, 0, 0]).tolist()}


def test_ff_split_and_map_invariance(tmp_path):
    pytest.importorskip("openmm")
    doc = json.loads(EC_REF.read_text())
    mt = doc["molecule_types"]["EC"]
    pairs = [ec_pair(0.7), ec_pair(0.9)]
    same = sb.ff_rows(ROOT, mt, doc, "EC", pairs, tmp_path / "a")
    perm = [5, 9, 0, 3, 1, 8, 2, 4, 7, 6]
    doc_p = json.loads(json.dumps(doc))
    doc_p["molecule_types"]["EC"] = permuted(mt, perm)
    moved = sb.ff_rows(ROOT, mt, doc_p, "EC", pairs, tmp_path / "b")
    for r, s in zip(same, moved):
        assert r["total_kjmol"] == pytest.approx(r["coulomb_kjmol"] + r["lj_kjmol"], abs=1e-12)
        assert r["bonded_check_kjmol"] < 1e-9
        # LigParGen's EC charges are symmetric only to about 1e-5 e, so the first map of the permuted package may be a
        # mirror image of the identity: its energy then lies within the spread over all maps, and the spreads agree.
        assert abs(s["total_kjmol"] - r["total_kjmol"]) <= r["map_spread_kjmol"] + 1e-9
        assert s["map_spread_kjmol"] == pytest.approx(r["map_spread_kjmol"], abs=1e-9)
        assert r["n_maps"] == s["n_maps"] == 8


def test_ff_vanishes_far_apart(tmp_path):
    pytest.importorskip("openmm")
    doc = json.loads(EC_REF.read_text())
    near, far = sb.ff_rows(ROOT, doc["molecule_types"]["EC"], doc, "EC", [ec_pair(0.5), ec_pair(50.0)], tmp_path)
    assert abs(far["lj_kjmol"]) < 1e-6 and abs(far["coulomb_kjmol"]) < 1e-3
    assert abs(near["total_kjmol"]) > 1.0


# --- table (README §5), on made-up `report` results -------------------------------------------------------------------


def result(scale_coul=1.0, scale_lj=1.0, n=sb.N_PAIRS, level="sapt2+", basis="aug-cc-pvdz") -> dict:
    """D3's `report` on made-up pairs whose M1 Coulomb is scale_coul × (elst + ind) and M1 LJ is scale_lj × (exch + disp);
    1, 1 is a model that equals SAPT."""
    ff, qm = [], []
    for k in range(n):
        elst, ind, exch, disp = -4.0 - 0.1 * k, -0.5, 6.0, -9.0 - 0.2 * k  # kcal/mol
        coul = scale_coul * (elst + ind) * sb.d3.KJ_PER_KCAL
        lj = scale_lj * (exch + disp) * sb.d3.KJ_PER_KCAL
        ff.append({"id": f"p{k}", "coulomb_kjmol": coul, "lj_kjmol": lj, "total_kjmol": coul + lj})
        qm.append({"id": f"p{k}", "level": level, "basis": basis, "e_int_kcalmol": elst + ind + exch + disp,
                   "elst_kcalmol": elst, "ind_kcalmol": ind, "exch_kcalmol": exch, "disp_kcalmol": disp})  # fmt: skip
    return sb.d3.report(ff, qm)


def test_rows_are_readme_section_5():
    """The table's rows and meanings are README §5's words, character for character."""
    readme = (HERE / "README.md").read_text()
    for dmc_col, ec_col, meaning in sb.H3_ROWS.values():
        assert f"| {dmc_col} | {ec_col} | {meaning} |" in readme


def test_every_d3_reading_has_a_verdict():
    for ratio in (0.5, 1.0, 1.5):
        assert sb.d3.reading(ratio, 0.01) in sb.VERDICTS


def test_dmc_agrees_whatever_ec_does():
    for ec in (result(), result(scale_lj=2.0), result(scale_lj=0.5)):
        t = sb.h3_table(result(), ec)
        assert t["row"] == "dmc_agrees"
        assert t["meaning"].startswith("pair energies do not explain the excess cohesion")


def test_both_overbind():
    t = sb.h3_table(result(scale_lj=2.0), result(scale_coul=2.0))
    assert t["dmc"]["verdict"] == t["ec"]["verdict"] == "overbinds"
    assert t["row"] == "both_overbind"


def test_dmc_overbinds_ec_agrees_is_left_to_the_author_with_the_parts():
    """README §5 splits this case by 'mainly', which it does not quantify: no row is chosen, both are offered."""
    t = sb.h3_table(result(scale_lj=2.0), result())
    assert t["row"] is None and "meaning" not in t
    assert set(t["candidates"]) == {"dmc_lj", "dmc_coulomb"}
    assert "the author chooses" in t["row_open"]
    # the numbers to choose by: here the whole difference is in the LJ part
    assert t["dmc"]["lj"]["share_of_total_difference"] == pytest.approx(1.0)
    assert t["dmc"]["coulomb"]["m1_minus_sapt_kjmol"][0] == pytest.approx(0.0, abs=1e-12)
    assert t["dmc"]["lj"]["m1_minus_sapt_kjmol"][0] < 0  # M1 binds more


def test_parts_add_up_to_the_total():
    s = sb.solvent_summary(result(scale_coul=1.3, scale_lj=1.4))
    total = s["total"]["m1_minus_sapt_kjmol"][0]
    assert s["coulomb"]["m1_minus_sapt_kjmol"][0] + s["lj"]["m1_minus_sapt_kjmol"][0] == pytest.approx(total)
    assert s["coulomb"]["share_of_total_difference"] + s["lj"]["share_of_total_difference"] == pytest.approx(1.0)


def test_pairs_outside_the_table():
    t = sb.h3_table(result(scale_lj=0.5), result())
    assert t["dmc"]["verdict"] == "underbinds" and t["row"] is None and "not a row" in t["row_open"]
    t = sb.h3_table(result(scale_lj=2.0), result(scale_lj=0.5))
    assert t["row"] is None and "not a row" in t["row_open"]


def test_no_row_without_both_readings():
    """D3's report withholds the reading for fewer than 12 pairs or another level; then the table has no row."""
    t = sb.h3_table(result(scale_lj=2.0, n=11), result())
    assert t["row"] is None and t["row_open"].startswith("no reading for DMC") and "11 of 12" in t["row_open"]
    t = sb.h3_table(result(scale_lj=2.0), result(level="sapt0", basis="jun-cc-pvdz"))
    assert t["row"] is None and "EC" in t["row_open"] and "sapt0" in t["row_open"]
