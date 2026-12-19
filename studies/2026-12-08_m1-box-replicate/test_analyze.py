"""Tests of the replicate comparison on made-up numbers. Needs numpy and h5py (ucmd-analysis venv)."""

import importlib.util
import math
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("m1rep", Path(__file__).with_name("analyze.py"))
a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)


def row(**d):
    return {f"D_{n}": {"mean": m, "se": s} for n, (m, s) in d.items()}


def test_combined_se_and_two_sigma():
    ref = row(Li=(4.0e-11, 0.3e-11), PF6=(8.0e-11, 0.4e-11))
    # combined SE 0.5e-11: Li at +1.9 SE agrees, PF6 at -2.2 SE does not
    new = row(Li=(4.95e-11, 0.4e-11), PF6=(6.9e-11, 0.3e-11))
    c = a.compare(new, ref, ("Li", "PF6"))
    assert c["species"]["Li"]["combined_se"] == pytest.approx(0.5e-11)
    assert c["species"]["Li"]["z"] == pytest.approx(1.9) and c["species"]["Li"]["agrees"]
    assert c["species"]["PF6"]["z"] == pytest.approx(-2.2) and not c["species"]["PF6"]["agrees"]
    assert c["species"]["PF6"]["diff_pct"] == pytest.approx(-13.75)
    assert not c["reproduced"]


def test_identical_rows_reproduce():
    r = row(Li=(4.5e-11, 1e-12), PF6=(8.5e-11, 1e-12), EC=(1.45e-10, 5e-12), EMC=(9.0e-11, 2e-12))
    c = a.compare(r, r, ("Li", "PF6", "EC", "EMC"))
    assert c["reproduced"] and all(v["z"] == 0 for v in c["species"].values())


def test_uses_the_v2_method_unchanged():
    v2 = a.load_v2_module()
    assert v2.SKIP_PS == 500.0 and v2.WINDOW_PS == (500.0, 2500.0)
    assert v2.SPECIES == ("Li", "PF6", "EC", "EMC")
    # per_size: mean and SD / sqrt(n) over the runs of one size
    runs = [{"n_atoms": 7036, "L_nm": 4.28} for _ in range(3)]
    keys = [f"D_{n}" for n in v2.SPECIES] + [f"D_{n}_check" for n in v2.SPECIES] + ["kappa", "kappa_NE",
                                                                                    "kappa_NE_blocks"]
    for i, r in enumerate(runs):
        r.update({k: 1.0 + i for k in keys})
    rows = v2.per_size(runs)
    assert list(rows) == ["1x"]
    assert rows["1x"]["D_Li"]["mean"] == pytest.approx(2.0)
    assert rows["1x"]["D_Li"]["se"] == pytest.approx(1.0 / math.sqrt(3))
