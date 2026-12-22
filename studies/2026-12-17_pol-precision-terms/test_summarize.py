"""Tests of summarize.py: the readings of README §4 applied to synthetic outputs of precision_terms.py."""

import copy
import importlib.util
import json
import math
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("summarize", Path(__file__).with_name("summarize.py"))
sm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sm)

GROUPS = {
    "0": "HarmonicBondForce",
    "6": "NonbondedForce: PME direct space and exclusion corrections",
    "31": "NonbondedForce: PME reciprocal space",
    "7": "CustomNonbondedForce: LJ",
    "10": "CustomNonbondedForce: Thole/TT pairs",
    "11": "CustomBondForce: Thole/TT excluded and 1-4 pairs",
}
# group energies of Reference (kJ/mol): configuration `reference` of the CPU job, README §6, rounded
E_REF = {"0": 185094.0, "6": 5152811.0, "31": -5255902.0, "7": -12498.0, "10": 222.0, "11": 629.0}
E_TOTAL = {"reference": 406265.8, "relaxed": -84000.0}


def platform_row(de: dict, df: dict, total_df: float, config: str, conformance=None) -> dict:
    row = {
        "energy_kjmol": E_TOTAL[config] + sum(de.values()),
        "minus_reference_kjmol": sum(de.values()),
        "force_minus_reference_relative": total_df,
        "groups": {
            k: {
                "energy_kjmol": E_REF[k] + de.get(k, 0.0),
                "minus_reference_kjmol": de.get(k, 0.0),
                "force_minus_reference_relative": df.get(k, 0.0),
            }
            for k in GROUPS
        },
    }
    if config == "reference" and conformance:
        row["conformance_energy_relative"], row["conformance_force_relative"] = conformance
    return row


def make(platforms: dict, moves: dict | None = None, timing: dict | None = None, magnitude=-5.0e6) -> dict:
    """platforms: name -> {config: (de, df, total_df)} plus optional 'conformance': (energy, force)."""
    configs = {}
    for c in sm.CONFIGS:
        configs[c] = {"Reference": platform_row({}, {}, 0.0, c, (3e-10, 5e-14))}
        for name, spec_ in platforms.items():
            de, df, total = spec_[c]
            configs[c][name] = platform_row(de, df, total, c, spec_.get("conformance"))
    moves = moves or {name: 0.02 for name in platforms}
    return {
        "openmm": "8.5",
        "groups": GROUPS,
        "configs": configs,
        "magnitudes": {c: {"core_drude_reciprocal_kjmol": magnitude} for c in sm.CONFIGS},
        "barostat_moves": {
            dv: {"Reference": {"error_kT": 0.0}, **{n: {"error_kT": e} for n, e in moves.items()}}
            for dv in ("-2e-03", "+5e-04", "+2e-03")
        },
        "timing": timing or {},
    }


# The CPU platform as measured on 2026-12-19 (README §6): PME carries 99 % and 100 % of dE; the relaxed configuration's
# force deviation 6.4e-4 is in PME direct space; the largest dU error 0.046 k_BT.
CPU_LIKE = {
    "reference": ({"6": 0.1109, "31": -0.0026, "7": -0.0011, "10": 0.0021}, {"6": 9.7e-6, "31": 7.5e-7}, 9.6e-6),
    "relaxed": ({"6": 0.1132, "31": 0.0001, "7": -0.0005, "10": 0.0003}, {"6": 6.3e-4, "10": 3.2e-6}, 6.4e-4),
    "conformance": (2.7e-7, 9.6e-6),
}


def test_the_cpu_result_of_readme_section_6_is_reproduced():
    s = sm.summarize(make({"CPU": CPU_LIKE}, moves={"CPU": -0.046}))
    p = s["platforms"]["CPU"]
    assert round(p["localisation"]["reference"]["share_pme"], 2) == 0.99
    assert round(p["localisation"]["relaxed"]["share_pme"], 2) == 1.00
    assert p["reading_1_located_in_pme"] is True
    assert p["forces"]["reference"]["met"] is True
    assert p["forces"]["relaxed"]["met"] is False  # 6.3e-4 > 2e-4
    assert p["forces"]["relaxed"]["largest_group"].startswith("NonbondedForce: PME direct")
    assert p["barostat"]["met"] is True
    assert p["reading_3_dynamics"] is False
    assert p["conformance"]["force_limit"] == 2e-4  # the CPU platform computes pair forces in single precision


def test_thole_dominated_deviation_is_not_located_in_pme():
    thole = {
        c: ({"6": 0.01, "10": 0.5, "11": 0.2}, {"10": 1e-5}, 1e-5) for c in sm.CONFIGS
    }  # fmt: skip
    p = sm.summarize(make({"HIP:mixed": thole}))["platforms"]["HIP:mixed"]
    assert p["reading_1_located_in_pme"] is False
    assert p["localisation"]["reference"]["largest_group"]["label"] == GROUPS["10"]
    assert round(p["localisation"]["relaxed"]["share_thole"], 2) == 0.99


def test_reading_1_needs_both_configurations_and_the_magnitude():
    mixed = copy.deepcopy(CPU_LIKE)
    mixed["relaxed"] = ({"6": 0.05, "10": 0.1}, {}, 1e-5)  # PME 33 % on `relaxed`
    p = sm.summarize(make({"HIP:mixed": mixed}))["platforms"]["HIP:mixed"]
    assert p["localisation"]["reference"]["reading_1_met"] is True
    assert p["reading_1_located_in_pme"] is False
    small = sm.summarize(make({"HIP:mixed": CPU_LIKE}, magnitude=-1.0e3))["platforms"]["HIP:mixed"]
    assert small["localisation"]["reference"]["core_drude_reciprocal_over_delta_e"] < sm.MAGNITUDE_RATIO_MIN
    assert small["reading_1_located_in_pme"] is False


@pytest.mark.parametrize(("error_kt", "met"), [(0.099, True), (-0.1, False), (0.12, False)])
def test_volume_moves_limit(error_kt, met):
    quiet = {c: ({"6": 0.1}, {"6": 1e-5}, 1e-5) for c in sm.CONFIGS}
    p = sm.summarize(make({"HIP:mixed": quiet}, moves={"HIP:mixed": error_kt}))["platforms"]["HIP:mixed"]
    assert p["barostat"]["met"] is met
    assert p["reading_3_dynamics"] is met


@pytest.mark.parametrize(
    ("mixed", "double", "met"),
    [(33.5, 8.0, False), (16.0, 8.0, True), (16.1, 8.0, False)],
)
def test_speed_reading(mixed, double, met):
    timing = {
        "HIP:mixed": {"ns_per_day": mixed, "finite": True},
        "HIP:double": {"ns_per_day": double, "finite": True},
    }
    sp = sm.summarize(make({"HIP:mixed": CPU_LIKE}, timing=timing))["speed"]
    assert sp["measured"] is True
    assert sp["met"] is met


def test_speed_not_met_when_a_run_was_not_finite_and_absent_without_timing():
    timing = {"HIP:mixed": {"ns_per_day": 9.0, "finite": False}, "HIP:double": {"ns_per_day": 8.0, "finite": True}}
    assert sm.summarize(make({"HIP:mixed": CPU_LIKE}, timing=timing))["speed"]["met"] is False
    assert sm.summarize(make({"HIP:mixed": CPU_LIKE}))["speed"] == {"measured": False, "met": None}


def test_conformance_limits_follow_adr_0012():
    mixed = dict(CPU_LIKE, conformance=(1.9e-6, 1.7e-5))
    double = dict(CPU_LIKE, conformance=(1.9e-7, 9.7e-8))
    s = sm.summarize(make({"HIP:mixed": mixed, "HIP:double": double}))
    m, d = s["platforms"]["HIP:mixed"]["conformance"], s["platforms"]["HIP:double"]["conformance"]
    assert (m["energy_passes"], m["force_passes"], m["force_limit"]) == (False, True, 2e-4)
    assert (d["energy_passes"], d["force_passes"], d["force_limit"]) == (True, True, 1e-5)
    assert "6d27" in m["earlier"] and "977e" in d["earlier"]


def test_cpu_json_adds_a_column(tmp_path):
    gpu = make({"HIP:mixed": CPU_LIKE, "HIP:double": CPU_LIKE})
    cpu = make({"CPU": CPU_LIKE})
    s = sm.summarize(gpu, cpu)
    assert list(s["platforms"]) == ["HIP:mixed", "HIP:double", "CPU"]
    text = sm.markdown(gpu, cpu, s)
    assert "| reading | HIP:mixed | HIP:double | CPU |" in text


def test_main_writes_both_files_without_nan(tmp_path, capsys):
    zero = {c: ({}, {}, 0.0) for c in sm.CONFIGS}  # dE = 0: shares are undefined, not NaN
    path = tmp_path / "gpu" / "precision_terms.json"
    path.parent.mkdir()
    path.write_text(json.dumps(make({"HIP:mixed": zero, "HIP:double": CPU_LIKE})))
    assert sm.main([str(path)]) == 0
    s = json.loads((path.parent / "summary.json").read_text())  # strict JSON: no NaN
    assert s["platforms"]["HIP:mixed"]["localisation"]["reference"]["share_pme"] is None
    md = (path.parent / "summary.md").read_text()
    assert "Readings (README §4)" in md and md in capsys.readouterr().out
    assert not any(isinstance(v, float) and math.isnan(v) for v in s["speed"].values() if v is not None)


def test_main_refuses_a_missing_or_foreign_input(tmp_path):
    assert sm.main([str(tmp_path / "absent.json")]) == 2
    foreign = tmp_path / "x.json"
    foreign.write_text(json.dumps({"configs": {}}))
    assert sm.main([str(foreign)]) == 2
