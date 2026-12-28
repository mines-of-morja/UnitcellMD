"""Tests of control.py: the generated inputs, the seeds, the chain of jobs and the extension (README §4, §5, §8).

    python3 -m pytest test_control.py        (standard library and pytest; runs nothing)
"""

import importlib.util
import json
import os
import subprocess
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
    for name, steps in (("step0_cpu", 30_000), ("step0_nhc", 10_000)):  # 60 ps (author, 2026-12-28) and 20 ps
        assert docs[name]["run"]["steps"] == steps and docs[name]["output"]["trajectory"]["forces"] is True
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

    want = {"step0": (1000.0, 1.0, 1.0, 200.0), "step0_cpu": (60.0, 0.1, 0.1, 20.0),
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


def test_only_the_reported_nose_hoover_arm_leaves_baoab_and_no_gate_waits_for_it():
    # README §4.3 (author, 2026-12-28): the Nosé–Hoover arm is submitted again, on a build with ucmd-engine#28; every
    # other engine job uses BAOAB, which never read K before RATTLE
    stage_kind = {"step0": "step0", "step0-cpu": "step0-cpu", "step0-nhc": "step0-nhc", "run": "production"}
    jobs = {key: (stage_kind[argv[0]], after) for key, argv, _, _, after in control.plan() if argv[0] in stage_kind}
    assert jobs["step0_nhc"] == ("step0-nhc", ["step0"])
    for key, (kind, _) in jobs.items():
        if key != "step0_nhc":
            assert control.KINDS[kind][:2] == ("langevin-baoab", "langevin"), key
    assert all("step0_nhc" not in after for _, _, _, _, after in control.plan())


def git(repo, *args) -> str:
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
           "GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_NOSYSTEM": "1", "PATH": os.environ["PATH"]}  # fmt: skip
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True, text=True, env=env).stdout


def test_the_nose_hoover_stage_reads_the_fix_from_the_binary_not_the_checkout(tmp_path, monkeypatch):
    repo = tmp_path / "ucmd-engine"
    (repo / "target" / "release").mkdir(parents=True)
    git(repo, "init", "-q")
    git(repo, "commit", "-q", "--allow-empty", "-m", "before the fix")
    before = git(repo, "rev-parse", "HEAD").strip()
    git(repo, "commit", "-q", "--allow-empty", "-m", "the fix")
    fix = git(repo, "rev-parse", "HEAD").strip()
    monkeypatch.setattr(control, "UCMD", repo / "target" / "release" / "ucmd")
    monkeypatch.setattr(control, "ENGINE", repo)
    monkeypatch.setattr(control, "THERMOSTAT_ORDER_FIX", fix)
    version = {}
    monkeypatch.setattr(control, "ucmd_version", lambda: version["v"])

    def reads(v: str) -> bool | None:
        version["v"] = v
        return control.has_thermostat_order_fix()

    # `ucmd --version`: "ucmd VERSION (git describe --always --dirty --abbrev=12)", ucmd-cli/build.rs
    assert reads(f"ucmd 0.1.0 ({fix[:12]})") is True
    control.require_thermostat_order_fix()  # passes
    assert reads(f"ucmd 0.1.0 (v0.1.0-1-g{fix[:12]})") is True
    # the checkout carries the fix, the binary was built before it (git pull without a rebuild)
    assert git(repo, "rev-parse", "HEAD").strip() == fix
    assert reads(f"ucmd 0.1.0 ({before[:12]})") is False
    with pytest.raises(SystemExit, match="ucmd-engine#28"):
        control.require_thermostat_order_fix()
    for v in (f"ucmd 0.1.0 ({fix[:12]}-dirty)", "ucmd 0.1.0 (unknown)", f"ucmd 0.1.0 ({'0' * 12})", ""):
        assert reads(v) is None, v
        with pytest.raises(SystemExit, match="ucmd-engine#28"):
            control.require_thermostat_order_fix()


def test_build_json_records_the_binarys_version(tmp_path, monkeypatch):
    binary = tmp_path / "ucmd"
    binary.write_bytes(b"binary")
    monkeypatch.setattr(control, "UCMD", binary)
    monkeypatch.setattr(control, "ucmd_version", lambda: "ucmd 0.1.0 (b2611e2bf854)")
    assert control.current_build()["ucmd_version"] == "ucmd 0.1.0 (b2611e2bf854)"


def test_the_fix_is_the_merge_of_ucmd_engine_28():
    assert control.THERMOSTAT_ORDER_FIX == "b2611e2bf85471f43c4a5f0fdfa8747628922cdd"


def queue_lines(out: str) -> list[str]:
    return [ln for ln in out.splitlines() if ln.startswith("python3 tools/queue/ucmd_queue.py submit command")]


def test_submit_step0_queues_step0_and_nothing_after_it(capsys):
    # design A1.7 §9.6: the author approved Step 0 only; the time step and the GPU time of production are open
    assert control.submit_step0(0, "test-session", ["j20261227-000000-abcd"], dry=True) == 0
    lines = queue_lines(capsys.readouterr().out)
    assert len(lines) == len(control.plan_step0()) == 5
    assert not any("/control.py run " in ln or "/control.py extension " in ln for ln in lines)
    assert [ln.split("/control.py ")[1] for ln in lines] == ["prep", "step0", "step0-cpu", "step0-nhc", "gate"]
    assert "--priority 0" in lines[1] and "--needs gpu-hip-mixed" in lines[1]  # step0
    assert "--after j20261227-000000-abcd" in lines[0]
    assert {key for key, *_ in control.plan_step0()} | {key for key, *_ in control.plan_runs()} == {
        key for key, *_ in control.plan()}  # fmt: skip


def test_submit_runs_waits_for_the_recorded_gate_job(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(control, "STUDY", tmp_path)
    real_queue = control.queue
    with pytest.raises(SystemExit, match="submit-step0"):
        control.submit_runs(-2, "test-session", dry=True)  # Step 0 not submitted
    ids = iter(f"j20261228-000000-{i:04x}" for i in range(100))
    monkeypatch.setattr(control, "queue", lambda args, dry: next(ids))
    assert control.submit_step0(0, "s0", [], dry=False) == 0
    jobs = json.loads((tmp_path / "jobs.json").read_text())
    assert jobs["session"] == "s0" and not any(k.startswith(("run_", "ext_")) for k in jobs)
    with pytest.raises(SystemExit, match="submitted before"):
        control.submit_step0(0, "s0", [], dry=False)
    monkeypatch.setattr(control, "queue", real_queue)
    assert control.submit_runs(-2, "s1", dry=True) == 0
    lines = queue_lines(capsys.readouterr().out)
    assert len(lines) == len(control.plan_runs()) == len(control.SYSTEMS) + len(control.JUDGED)
    runs = [ln for ln in lines if "/control.py run " in ln]
    assert len(runs) == len(control.SYSTEMS)
    assert all(f"--after {jobs['gate']}" in ln and "--priority -2" in ln for ln in runs)
    # Step 0 failed: nothing is submitted
    (tmp_path / "result").mkdir()
    (tmp_path / "result" / "step0.json").write_text(json.dumps({"passed": False}))
    with pytest.raises(SystemExit, match="Step 0 failed"):
        control.submit_runs(-2, "s1", dry=True)
    (tmp_path / "result" / "step0.json").write_text(json.dumps({"passed": True}))
    monkeypatch.setattr(control, "queue", lambda args, dry: next(ids))
    assert control.submit_runs(-2, "s1", dry=False) == 0
    jobs = json.loads((tmp_path / "jobs.json").read_text())
    assert jobs["session"] == "s1" and jobs["priority_runs"] == -2 and jobs["gate"]
    assert {k for k in jobs if k.startswith(("run_", "ext_"))} == {k for k, *_ in control.plan_runs()}
    with pytest.raises(SystemExit, match="submitted before"):
        control.submit_runs(-2, "s1", dry=False)


def test_the_command_line_has_no_submission_of_everything_at_once(capsys):
    assert control.main(["submit", "--priority-step0", "0", "--priority-runs", "-2", "--as", "s"]) == 2
    assert control.main(["submit-step0", "--priority-step0", "0", "--as", "s", "--dry-run"]) == 0
    assert len(queue_lines(capsys.readouterr().out)) == 5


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
