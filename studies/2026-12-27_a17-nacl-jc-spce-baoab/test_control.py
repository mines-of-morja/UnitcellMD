"""Tests of control.py: the generated inputs, the seeds, the chain of jobs and the extension (README §4, §5, §8).

    python3 -m pytest test_control.py        (standard library and pytest; runs nothing)
"""

import importlib.util
import tomllib
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("a17_control", Path(__file__).with_name("control.py"))
control = importlib.util.module_from_spec(spec)
spec.loader.exec_module(control)


def inputs() -> dict[str, dict]:
    return {name: tomllib.loads(text) for name, (text, _) in control.stage_inputs().items()}


def test_every_run_carries_mesters_model_protocol():
    for name, doc in inputs().items():
        (prov,) = doc["providers"]
        assert prov == {"kind": "force-field", "cutoff_nm": 0.9, "lj_cutoff_mode": "potential-shift", "coulomb": "pme",
                        "ewald_tolerance": 1e-6, "dispersion_correction": False}, name  # fmt: skip
        assert doc["run"]["timestep_fs"] == 2.0 and doc["thermostat"]["temperature_K"] == 298.15, name
        assert doc["spec_version"] == "0.1.0" and doc["output"]["trajectory"]["velocities"] is True, name


def test_statics_use_baoab_and_the_barostat_of_adr_0020():
    docs = inputs()
    for name in ("step0", "step0_cpu", *control.SYSTEMS):
        d = docs[name]
        assert d["run"]["integrator"] == "langevin-baoab" and d["thermostat"]["kind"] == "langevin", name
        assert d["thermostat"]["friction_per_ps"] == 1.0, name
        assert d["barostat"]["pressure_bar"] == 1.0 and d["barostat"]["tau_ps"] == 2.0, name
    nhc = docs["step0_nhc"]
    assert nhc["run"]["integrator"] == "velocity-verlet" and nhc["thermostat"]["kind"] == "nose-hoover-chain"
    assert nhc["thermostat"]["tau_ps"] == 0.1 and "barostat" not in nhc


def test_lengths_and_outputs():
    docs = inputs()
    assert docs["step0"]["run"]["steps"] == 500_000  # 1 ns
    assert docs["step0"]["output"]["trajectory"]["every"] == 500  # 1 ps, with forces for dT_half
    assert docs["step0"]["output"]["trajectory"]["forces"] is True
    for name in ("step0_cpu", "step0_nhc"):
        assert docs[name]["run"]["steps"] == 10_000 and docs[name]["output"]["trajectory"]["forces"] is True
        assert "velocities" not in docs[name]  # they start from the pilot's last frame, its velocities included
    for name in control.SYSTEMS:
        d = docs[name]
        assert d["run"]["steps"] == 21_000_000  # 42 ns
        assert d["output"]["trajectory"]["every"] == 2500 and "forces" not in d["output"]["trajectory"]  # 5 ps
        assert d["output"]["checkpoint"]["every"] == 500_000
        assert d["run"]["steps"] % d["output"]["checkpoint"]["every"] == 0  # an extension restarts at the end


def test_intervals_are_set_in_picoseconds_from_the_one_timestep(monkeypatch):
    """Design §9.6 Q4 is open (2 fs or 1 fs): the step counts follow DT_FS, the times stay."""

    def times(docs: dict, name: str) -> tuple[float, ...]:
        d = docs[name]
        dt_ps = d["run"]["timestep_fs"] / 1000
        out = d["output"]
        return tuple(round(n * dt_ps, 9) for n in (d["run"]["steps"], out["trajectory"]["every"],
                                                   out["thermo"]["every"], out["checkpoint"]["every"]))  # fmt: skip

    want = {"step0": (1000.0, 1.0, 1.0, 200.0), "step0_cpu": (20.0, 0.1, 0.1, 20.0),
            "step0_nhc": (20.0, 0.1, 0.1, 20.0), "nacl_m1_w4000": (42_000.0, 5.0, 1.0, 1000.0)}  # fmt: skip
    for dt_fs in (2.0, 1.0):
        monkeypatch.setattr(control, "DT_FS", dt_fs)
        docs = inputs()
        for name, t in want.items():
            assert docs[name]["run"]["timestep_fs"] == dt_fs and times(docs, name) == t, (dt_fs, name)
    assert control.steps_of(1000.0) == 1_000_000


def test_systems_point_at_their_packages():
    docs = inputs()
    assert docs["step0"]["system"] == "../../packages/nacl_m3_w2000.ucsys"
    assert docs["step0_cpu"]["system"] == "../../packages/step0_end.ucsys"
    for name in control.SYSTEMS:
        assert docs[name]["system"] == f"../../packages/{name}.ucsys"
        assert (Path(__file__).parent / "recipes" / f"{name}.toml").exists()


def test_seeds_are_unique():
    seeds = [d["run"]["seed"] for d in inputs().values()]
    assert len(seeds) == len(set(seeds)) == 3 + len(control.SYSTEMS)


def test_every_job_waits_only_for_earlier_ones_and_the_runs_wait_for_the_gate():
    seen: set[str] = set()
    for key, _, needs, title, waits in control.plan():
        assert set(waits) <= seen, key
        seen.add(key)
        if key.startswith("run_"):
            assert waits == ["gate"] and needs == "gpu-hip-mixed"
    after = {key: waits for key, *_, waits in control.plan()}
    assert after["gate"] == ["step0", "step0_cpu"]  # the Nose-Hoover arm is reported only, never a gate
    assert "step0_nhc" not in after["gate"]
    assert [k for k in after if k.startswith("ext_")] == [f"ext_{s}" for s in control.JUDGED]


def test_every_submitted_run_uses_baoab_so_none_waits_for_the_thermostat_order_fix():
    # README §4.3 (proposed, 2026-12-27): Nosé–Hoover and CSVR read K before RATTLE; BAOAB does not take that path.
    # So no job of `submit` may run a Nosé–Hoover or CSVR kind; the Nose-Hoover arm is not submitted.
    stage_kind = {"step0": "step0", "step0-cpu": "step0-cpu", "step0-nhc": "step0-nhc", "run": "production"}
    kinds = [stage_kind[argv[0]] for _, argv, *_ in control.plan() if argv[0] in stage_kind]
    assert kinds.count("production") == len(control.SYSTEMS) and {"step0", "step0-cpu"} <= set(kinds)
    for kind in kinds:
        assert control.KINDS[kind][:2] == ("langevin-baoab", "langevin"), kind


def test_dry_submission_prints_the_queue_commands(capsys):
    assert control.submit(0, -2, "test-session", ["j20261227-000000-abcd"], dry=True) == 0
    out = capsys.readouterr().out
    lines = [ln for ln in out.splitlines() if ln.startswith("python3 tools/queue/ucmd_queue.py submit command")]
    assert len(lines) == len(control.plan())
    assert "--priority 0" in lines[1] and "--needs gpu-hip-mixed" in lines[1]  # step0
    assert all("--priority -2" in ln for ln in lines if "control.py run" in ln)
    assert "--after j20261227-000000-abcd" in lines[0]


def test_extension_changes_only_the_steps_and_stops_at_102_ns():
    text, _ = control.stage_inputs()["nacl_m3_w4000"]
    lengths = [tomllib.loads(text)["run"]["steps"]]
    while (more := control.extended(text)) is not None:
        assert control.only_steps_differ(text, more)
        text = more
        lengths.append(tomllib.loads(text)["run"]["steps"])
    assert [n * 2e-6 for n in lengths] == pytest.approx([42, 62, 82, 102])  # 2 fs
    other = text.replace("friction_per_ps = 1.0", "friction_per_ps = 0.1")
    assert not control.only_steps_differ(text, other)


def test_machine_profiles():
    gpu = tomllib.loads(control.machine_toml(True))
    assert gpu["backend"] == {"kind": "openmm", "platform": "HIP", "precision": "mixed"}
    assert "threads" in tomllib.loads(control.machine_toml(False))


def test_unknown_commands_print_the_usage():
    assert control.main(["nonsense"]) == 2
    with pytest.raises(KeyError):
        control.stage_inputs()["nacl_m9_w4000"]
