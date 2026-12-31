"""Tests of resp_check.py on committed data only (no raw outputs, no QM).

tools/oracle/.venv/bin/python -m pytest studies/2026-12-22_r1-l5-and-checks
"""

import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import resp_check as rc


def minima(sp):
    return json.loads((rc.RESULTS / f"r1_minima_{sp}.json").read_text())


def lowest_esp(m):
    return m["conformers"][m["lowest"]]["esp"]


@pytest.mark.parametrize(("sp", "largest", "rms"), [("EC", 0.116, 0.073), ("DMC", 0.103, 0.044)])
def test_the_recorded_misses_are_reproduced(sp, largest, rms):
    """polarizability.md §4, note on Q6: max |Δq| / RMS against SI Table 7 with MK radii."""
    m = minima(sp)
    dev = rc.resp_comparison(sp, m, lowest_esp(m))["b3lyp5_vs_table7"]
    assert dev["max_e"] == pytest.approx(largest, abs=5e-4)
    assert dev["rms_e"] == pytest.approx(rms, abs=5e-4)


def test_equal_esp_gives_equal_charges_and_a_shifted_one_does_not():
    m = minima("EC")
    same = lowest_esp(m)
    assert rc.resp_comparison("EC", m, same)["b3lyp_vs_b3lyp5"]["max_e"] < 1e-9
    other = copy.deepcopy(same)
    # the ESP of +0.1 e on atom 0 and -0.1 e on atom 1, added to the QM ESP
    xyz = np.array(other["xyz_angstrom"])
    for s in other["sets"].values():
        d = np.linalg.norm(np.array(s["points_angstrom"])[:, None] - xyz[None, :2], axis=2)
        add = 0.1 * rc.params.c.BOHR_ANGSTROM * (1 / d[:, 0] - 1 / d[:, 1])
        s["esp_au"] = (np.array(s["esp_au"]) + add).tolist()
    dev = rc.resp_comparison("EC", m, other)["b3lyp_vs_b3lyp5"]
    assert dev["max_e"] == pytest.approx(0.1, abs=0.01)


def test_esp_difference_is_relative_and_refuses_other_points():
    m = minima("EC")
    a = lowest_esp(m)
    b = copy.deepcopy(a)
    for s in b["sets"].values():
        s["esp_au"] = [1.001 * v for v in s["esp_au"]]
    assert rc.esp_difference(a, b)["mk"]["relative_rms_difference"] == pytest.approx(1e-3, rel=1e-6)
    b["sets"]["mk"]["points_angstrom"][0][0] += 0.1
    with pytest.raises(ValueError, match="same points"):
        rc.esp_difference(a, b)


def test_the_committed_reduced_file_is_complete():
    doc = json.loads((HERE / "result/r1_checks.json").read_text())
    assert set(doc["species"]) == set(rc.SPECIES)
    for sp, s in doc["species"].items():
        assert s["raw_file"]["name"] == f"r1_checks_{sp}.json"
        assert np.isfinite(s["b3lyp5_ff_vs_cpks"]["rel_diff"])
        assert len(s["resp"]["q_b3lyp_e"]) == len(minima(sp)["elements"])


@pytest.mark.parametrize("sp", ["EC", "DMC", "EMC", "VC"])
def test_the_off_axis_points_belong_to_the_radial_curve(sp):
    """Three held-out points per carbonate, at r0 of the committed curve and on the same anchor."""
    off = json.loads((rc.RESULTS / f"r1_li_offaxis_{sp}.json").read_text())
    curve = json.loads((rc.RESULTS / f"r1_li_scan_{sp}.json").read_text())
    r0 = next(p for p in curve["points"] if p["key"] == "radial+0.00")["r_angstrom"]
    assert (off["anchor"], off["geometry_source"]) == (curve["anchor"], curve["geometry_source"])
    assert sorted(p["orientation"] for p in off["points"]) == ["inplane+", "inplane-", "outofplane"]
    for p in off["points"]:
        assert p["r_angstrom"] == pytest.approx(r0, abs=1e-6)
        assert np.isfinite(p["levels"]["mp2cbs-cv"]["mp2cbs_kcalmol"])
