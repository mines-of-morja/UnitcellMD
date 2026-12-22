"""Tests of D3's comparison on made-up rows (written before the QM energies were read).

    ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-21_m1-emc-pairs-qm/test_pairs_qm.py
"""

import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("d3", Path(__file__).with_name("pairs_qm.py"))
d3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d3)


def rows(scale_lj: float, n: int = d3.N_PAIRS, level: str = "sapt2+", basis: str = "aug-cc-pvdz"):
    """M1 rows whose LJ is scale_lj times SAPT's exch + disp and whose Coulomb equals elst + ind. The default is the
    case README §4 reads: all 12 pairs at SAPT2+/aug-cc-pVDZ."""
    ff, qm = [], []
    for k in range(n):
        elst, ind, exch, disp = -4.0 - 0.1 * k, -0.5, 6.0, -8.0 - 0.2 * k  # kcal/mol
        coul = (elst + ind) * d3.KJ_PER_KCAL
        lj = scale_lj * (exch + disp) * d3.KJ_PER_KCAL
        ff.append({"id": f"p{k}", "coulomb_kjmol": coul, "lj_kjmol": lj, "total_kjmol": coul + lj})
        qm.append({"id": f"p{k}", "level": level, "basis": basis, "e_int_kcalmol": elst + ind + exch + disp,
                   "elst_kcalmol": elst, "ind_kcalmol": ind, "exch_kcalmol": exch, "disp_kcalmol": disp})
    return ff, qm


def test_identical_energies_agree():
    res = d3.report(*rows(1.0))
    assert res["total_vs_total"]["sum_ratio"] == pytest.approx(1.0)
    assert res["lj_vs_exch_disp"]["sum_ratio"] == pytest.approx(1.0)
    assert res["reading"].startswith("M1 agrees")


def test_doubled_lj_is_an_overbinding_located_in_lj():
    res = d3.report(*rows(2.0))
    assert res["lj_vs_exch_disp"]["sum_ratio"] == pytest.approx(2.0)
    assert res["coulomb_vs_elst_ind"]["sum_ratio"] == pytest.approx(1.0)
    assert res["total_vs_total"]["sum_ratio"] > 1.1
    assert res["reading"] == "M1 overbinds the pairs"


def test_reading_band():
    assert d3.reading(1.09, 0.01).startswith("M1 agrees")  # inside SAPT2+/aDZ's band
    assert d3.reading(1.15, 0.01) == "M1 overbinds the pairs"
    assert d3.reading(1.15, 0.1).startswith("M1 agrees")  # noisy
    assert d3.reading(0.8, 0.02) == "M1 underbinds the pairs"


def test_pairs_without_qm_are_left_out():
    ff, qm = rows(1.0)
    assert d3.report(ff, qm[:3])["n"] == 3


# ---- #105: the reading counts only for SAPT2+/aug-cc-pVDZ with all 12 pairs (README §4, §6); otherwise none is given


def test_fewer_than_twelve_pairs_give_no_reading():
    ff, qm = rows(2.0)
    res = d3.report(ff, qm[:11])
    assert res["n"] == 11 and res["reading"] is None
    assert "11 of 12" in res["reading_withheld"]
    assert res["total_vs_total"]["sum_ratio"] > 1.1  # the numbers are still reported


def test_another_level_gives_no_reading():
    res = d3.report(*rows(2.0, level="sapt0", basis="jun-cc-pvdz"))
    assert res["n"] == 12 and res["reading"] is None
    assert "sapt0" in res["reading_withheld"]


def test_the_basis_must_be_aug_cc_pvdz_and_every_row_must_say_so():
    assert d3.report(*rows(2.0, basis="aug-cc-pvtz"))["reading"] is None
    ff, qm = rows(2.0)
    del qm[4]["basis"]
    assert d3.report(ff, qm)["reading"] is None
    ff, qm = rows(2.0)
    qm[7]["level"] = "sapt0"  # one row of another level mixed in
    assert d3.report(ff, qm)["reading"] is None


def test_the_full_set_gives_the_reading_and_no_withheld_note():
    res = d3.report(*rows(2.0, basis="AUG-CC-PVDZ"))  # Psi4 basis names are case-insensitive
    assert res["reading"] == "M1 overbinds the pairs" and "reading_withheld" not in res
