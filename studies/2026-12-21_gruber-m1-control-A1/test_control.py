"""Tests of control.py: the chain of jobs, the seeds and the generated inputs."""

import importlib.util
import tomllib
from pathlib import Path

spec = importlib.util.spec_from_file_location("m1_control", Path(__file__).with_name("control.py"))
control = importlib.util.module_from_spec(spec)
spec.loader.exec_module(control)


def test_every_job_waits_only_for_earlier_ones():
    seen = {"gate"}
    for key, _, waits in control.jobs():
        assert set(waits) <= seen, key
        seen.add(key)
    assert len(seen) == 1 + 5 * 5


def test_chains_follow_the_design():
    after = {key: waits for key, _, waits in control.jobs()}
    assert after["npt25"] == ["gate"]
    assert after["npt45"] == ["npt25"] and after["npt10"] == ["npt25"]
    assert after["npt-5"] == ["npt10"] and after["npt-20"] == ["npt-5"]
    assert after["gk-20"] == ["nvt-20s1", "nvt-20s2", "nvt-20s3"]


def test_seeds_are_unique():
    seeds = [control.seed(st, t, r, p) for st in (1, 2, 3, 4) for t in control.POINTS for r in (1, 2, 3) for p in (0, 1)]
    assert len(seeds) == len(set(seeds))


def test_green_kubo_length_follows_the_measured_viscosity():
    # design §6.3: 1 ns up to 5 mPa s, else 2 ns (Gruber SI1 at 1 M: 10 C 4.02, -5 C 6.21 mPa s)
    assert {t: p[2] for t, p in control.POINTS.items()} == {"25": 1, "45": 1, "10": 1, "-5": 2, "-20": 2}


def test_inputs_parse_and_carry_the_protocol():
    npt = tomllib.loads(control.run_toml("npt", "x.ucsys", "t", 298.15, 3_000_000, 1))
    assert npt["barostat"]["pressure_bar"] == 1.01325 and npt["thermostat"]["kind"] == "langevin"
    nvt = tomllib.loads(control.run_toml("nvt", "x.ucsys", "t", 294.6, 30_000_000, 2))
    assert nvt["thermostat"]["tau_ps"] == 0.1 and "barostat" not in nvt
    assert nvt["output"]["trajectory"]["every"] == 2000 and nvt["output"]["trajectory"]["velocities"]
    gk = tomllib.loads(control.run_toml("gk", "x.ucsys", "t", 294.6, 1_000_000, 3))
    assert gk["spec_version"] == "0.1.1" and gk["output"]["thermo"] == {"file": "thermo.tsv", "every": 3,
                                                                          "pressure_tensor": True}  # fmt: skip
    assert gk["thermostat"]["tau_ps"] == 1.0
    for doc in (npt, nvt, gk):
        assert doc["providers"][0]["cutoff_nm"] == 1.4 and doc["run"]["timestep_fs"] == 1.0


def test_final_row_comes_from_the_run_toml():
    gk = lambda n: control.run_toml("gk", "x.ucsys", "t", 294.6, n, 3)
    assert control.final_row(gk(1_000_000)) == 999_999
    assert control.final_row(gk(2_000_000)) == 1_999_998
    assert control.final_row(gk(999_999)) == 999_999  # a multiple of 3: the end step is a row (#120)
    assert control.final_row(control.run_toml("nvt", "x.ucsys", "t", 294.6, 30_000_000, 2)) == 30_000_000
    assert control.final_row(control.run_toml("dthalf", "x.ucsys", "t", 298.15, 20_000, 2)) == 20_000


def test_gate_passes_only_on_a_valid_reading_a():
    assert control.passes({"valid": True, "reading": "A"})
    assert not control.passes({"valid": True, "reading": "B"})
    assert not control.passes({"valid": False, "reading": None})
    assert not control.passes({})
