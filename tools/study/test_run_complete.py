"""Tests of the shared completion check of study scripts (run_complete.py, issue #120).

ucmd-builder/.venv/bin/pytest tools/study   # the trajectory tests need h5py (to write) and libhdf5
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import run_complete as rc

TENSOR = rc.TENSOR_COLUMNS
BASE = ("step", "time_ps", "potential_kjmol", "kinetic_kjmol", "total_kjmol",
        "conserved_energy_kjmol", "temperature_K", "pressure_bar", "volume_nm3")  # fmt: skip


def make_run(
    d: Path, steps: int, every: int = 3, *, rows: list[int] | None = None, tensor: bool = False,
    columns: tuple[str, ...] | None = None, checkpoint: bool = True, trajectory: dict | None = None,
    partial: str = "",
) -> Path:  # fmt: skip
    """A run folder as the engine leaves it: run.toml, out/thermo.tsv with `rows` (default: all)."""
    d.mkdir(parents=True, exist_ok=True)
    text = f"""spec_version = "0.1.1"
system = "../pkg.ucsys"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = {steps}
seed = 1

[output]
directory = "out"

[output.thermo]
file = "thermo.tsv"
every = {every}
{"pressure_tensor = true" if tensor else ""}

[output.checkpoint]
file = "checkpoint.ucchk"
every = 30000
"""
    if trajectory is not None:
        text += '\n[output.trajectory]\nfile = "trajectory.h5"\nprecision = "float32"\n'
        text += "".join(f"{k} = {str(v).lower()}\n" for k, v in trajectory.items())
    (d / "run.toml").write_text(text)
    out = d / "out"
    out.mkdir(exist_ok=True)
    if rows is None:
        rows = list(range(0, steps + 1, every))
    names = columns if columns is not None else BASE + (TENSOR if tensor else ())
    lines = ["# " + "\t".join(names)]
    lines += ["\t".join([str(s)] + ["1.0"] * (len(names) - 1)) for s in rows]
    (out / "thermo.tsv").write_text("\n".join(lines) + "\n" + partial)
    if checkpoint:
        (out / "checkpoint.ucchk").write_bytes(b"x")
    return d


# -- the rule of the engine's run loops -------------------------------------------------------


@pytest.mark.parametrize(
    ("steps", "every", "last", "count"),
    [
        (6, 3, 6, 3),  # the smoke run: rows 0, 3, 6 (the engine writes the end step too)
        (7, 3, 6, 3),
        (1_000_000, 3, 999_999, 333_334),  # not a multiple of 3: the end step has no row
        (999_999, 3, 999_999, 333_334),  # a multiple of 3: the end step is the last row
        (2_000_000, 3, 1_999_998, 666_667),
        (3_000_000, 3, 3_000_000, 1_000_001),
        (600_000, 2, 600_000, 300_001),  # V-1
        (60_000, 100, 60_000, 601),
        (0, 3, 0, 1),  # steps = 0: one row, the start
    ],
)
def test_last_row_and_row_count(steps: int, every: int, last: int, count: int) -> None:
    assert rc.last_row(steps, every) == last
    assert rc.row_count(steps, every) == count


def test_the_old_rules_differ_where_the_issue_says() -> None:
    # (steps - 1) // 3 * 3 of the -T study and of control.py: one row short when steps % 3 == 0
    for steps in (999_999, 3_000_000, 6):
        assert (steps - 1) // 3 * 3 == rc.last_row(steps, 3) - 3
    for steps in (1_000_000, 2_000_000, 7):  # the step counts those scripts use: no difference
        assert (steps - 1) // 3 * 3 == rc.last_row(steps, 3)


# -- verdicts ---------------------------------------------------------------------------------


@pytest.mark.parametrize("steps", [6, 7, 999, 1000])
def test_complete_run_with_exit_0(tmp_path: Path, steps: int) -> None:
    code, lines = rc.check(make_run(tmp_path / "r", steps), 0)
    assert code == rc.COMPLETE, lines


def test_complete_run_given_as_run_toml(tmp_path: Path) -> None:
    code, _ = rc.check(make_run(tmp_path / "r", 999) / "run.toml", 0)
    assert code == rc.COMPLETE


def test_one_row_short_at_a_multiple_of_every_fails(tmp_path: Path) -> None:
    # 999 steps every 3: the engine writes step 999; a table that ends at 996 is one row short
    d = make_run(tmp_path / "r", 999, rows=list(range(0, 997, 3)))
    code, lines = rc.check(d, 0)
    assert code == rc.FAILED
    assert any("999" in ln and "996" in ln for ln in lines), lines


def test_exit_0_with_short_output_fails(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 1000, rows=list(range(0, 501, 3)))
    code, lines = rc.check(d, 0)
    assert code == rc.FAILED
    assert "exit 0" in lines[-1]


@pytest.mark.parametrize("status", [124, 130, 143])
def test_stopped_with_a_checkpoint_continues(tmp_path: Path, status: int) -> None:
    d = make_run(tmp_path / "r", 600_000, every=2, rows=list(range(0, 575_089, 2)))
    code, lines = rc.check(d, status)
    assert code == rc.CONTINUE == 3
    assert "575088" in "\n".join(lines)


def test_stopped_after_the_last_row_continues(tmp_path: Path) -> None:
    # the outputs are complete but the engine did not end cleanly: the restart ends it
    code, _ = rc.check(make_run(tmp_path / "r", 999), 124)
    assert code == rc.CONTINUE


def test_stopped_before_the_first_checkpoint_fails(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 1000, rows=[0, 3, 6], checkpoint=False)
    code, lines = rc.check(d, 124)
    assert code == rc.FAILED
    assert "checkpoint" in lines[-1]


def test_killed_fails(tmp_path: Path) -> None:
    # timeout's SIGKILL after the grace time: the engine did not stop by itself, look first
    d = make_run(tmp_path / "r", 1000, rows=list(range(0, 301, 3)))
    assert rc.check(d, 137)[0] == rc.FAILED


@pytest.mark.parametrize("status", [1, 2, 101, 139])
def test_engine_error_after_the_last_row_fails(tmp_path: Path, status: int) -> None:
    code, lines = rc.check(make_run(tmp_path / "r", 999), status)
    assert code == rc.FAILED
    assert f"exit {status}" in lines[-1]


def test_no_thermo_table_fails(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 999)
    (d / "out" / "thermo.tsv").unlink()
    assert rc.check(d, 0)[0] == rc.FAILED


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads every file")
def test_unreadable_thermo_table_fails_with_a_message(tmp_path: Path) -> None:
    # an I/O error (the NTFS driver's EIO on large files) is a failure to look at, not a traceback
    d = make_run(tmp_path / "r", 999)
    (d / "out" / "thermo.tsv").chmod(0)
    try:
        code, lines = rc.check(d, 124)
    finally:
        (d / "out" / "thermo.tsv").chmod(0o644)
    assert code == rc.FAILED
    assert "cannot read" in lines[-1]


def test_requested_tensor_columns_missing_fail_even_when_stopped(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 999, tensor=True, columns=BASE)
    code, lines = rc.check(d, 0)
    assert code == rc.FAILED
    assert any("pressure_xy_bar" in ln for ln in lines), lines
    # a resubmission would not cure it: not "continue" either
    assert rc.check(d, 124)[0] == rc.FAILED


def test_tensor_columns_present(tmp_path: Path) -> None:
    assert rc.check(make_run(tmp_path / "r", 999, tensor=True), 0)[0] == rc.COMPLETE


@pytest.mark.parametrize(
    "rows",
    [
        [0, 3, 9, 12],  # a gap
        [0, 3, 3, 6, 9, 12],  # a duplicate
        [0, 3, 6, 9, 12, 15],  # beyond steps
        [3, 6, 9, 12],  # no start row
    ],
)
def test_rows_out_of_sequence_fail(tmp_path: Path, rows: list[int]) -> None:
    assert rc.check(make_run(tmp_path / "r", 12, rows=rows), 0)[0] == rc.FAILED


def test_a_row_cut_off_by_the_stop_is_not_counted(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 12, rows=[0, 3, 6, 9], partial="12\t0.012\t1.0")
    assert rc.check(d, 0)[0] == rc.FAILED
    assert rc.check(d, 143)[0] == rc.CONTINUE


def test_without_an_exit_status_only_the_outputs_count(tmp_path: Path) -> None:
    # the check before a run: skip a complete one
    assert rc.check(make_run(tmp_path / "a", 999), None)[0] == rc.COMPLETE
    assert rc.check(make_run(tmp_path / "b", 999, rows=[0, 3]), None)[0] == rc.FAILED


def test_missing_run_toml_cannot_be_checked(tmp_path: Path) -> None:
    assert rc.check(tmp_path, 0)[0] == rc.CANNOT_CHECK


def test_cli_exit_codes(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    d = make_run(tmp_path / "r", 999, rows=list(range(0, 301, 3)))
    assert rc.main([str(d), "--exit-status", "124"]) == 3
    assert "submit" in capsys.readouterr().out
    assert rc.main([str(d), "--exit-status", "0"]) == 1
    assert rc.main([str(d)]) == 1
    assert rc.main([str(make_run(tmp_path / "s", 999)), "--exit-status", "0"]) == 0


# -- trajectory groups (issue #117) ----------------------------------------------------------


def write_h5md(path: Path, groups: dict[str, list[int]]) -> None:
    """The time-dependent groups of spec/trajectory-h5md.md, with only their `step` and `time`."""
    h5py = pytest.importorskip("h5py")
    with h5py.File(path, "w") as fh:
        for name, steps in groups.items():
            g = fh.require_group(name)
            g.create_dataset("step", data=steps, dtype="i8")
            g.create_dataset("time", data=[s * 0.001 for s in steps], dtype="f8")


@pytest.fixture
def hdf5() -> None:
    lib, why = rc.load_hdf5()
    if lib is None:
        pytest.skip(why)


def traj_run(tmp_path: Path, steps: int, every: int, groups: dict[str, list[int]], **asks) -> Path:
    d = make_run(tmp_path / "r", steps, trajectory={"every": every, **asks})
    write_h5md(d / "out" / "trajectory.h5", groups)
    return d


POS, VEL, FRC = "particles/all/position", "particles/all/velocity", "particles/all/force"


@pytest.mark.usefixtures("hdf5")
def test_trajectory_with_the_requested_groups_is_complete(tmp_path: Path) -> None:
    frames = list(range(0, 1001, 10))
    d = traj_run(tmp_path, 1000, 10, {POS: frames, VEL: frames, FRC: frames},
                 velocities=True, forces=True)  # fmt: skip
    code, lines = rc.check(d, 0)
    assert code == rc.COMPLETE, lines


@pytest.mark.usefixtures("hdf5")
@pytest.mark.parametrize(("ask", "absent"), [("velocities", VEL), ("forces", FRC)])
def test_requested_group_missing_fails(tmp_path: Path, ask: str, absent: str) -> None:
    frames = list(range(0, 1001, 10))
    groups = {g: frames for g in (POS, VEL, FRC) if g != absent}
    d = traj_run(tmp_path, 1000, 10, groups, **{ask: True})
    code, lines = rc.check(d, 0)
    assert code == rc.FAILED
    assert any(absent.rsplit("/", 1)[1] in ln and "#117" in ln for ln in lines), lines
    assert rc.check(d, 124)[0] == rc.FAILED  # running it again with the same engine cannot help


@pytest.mark.usefixtures("hdf5")
def test_unrequested_group_is_not_required(tmp_path: Path) -> None:
    d = traj_run(tmp_path, 1000, 10, {POS: list(range(0, 1001, 10))}, velocities=False)
    assert rc.check(d, 0)[0] == rc.COMPLETE


@pytest.mark.usefixtures("hdf5")
@pytest.mark.parametrize("steps", [999, 1000])
def test_trajectory_frames_follow_the_same_rule(tmp_path: Path, steps: int) -> None:
    every = 100
    full = list(range(0, steps // every * every + 1, every))
    assert rc.check(traj_run(tmp_path / "a", steps, every, {POS: full}), 0)[0] == rc.COMPLETE
    short = traj_run(tmp_path / "b", steps, every, {POS: full[:-1]})
    assert rc.check(short, 0)[0] == rc.FAILED


@pytest.mark.usefixtures("hdf5")
def test_unreadable_trajectory_fails(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 999, trajectory={"every": 100, "velocities": True})
    (d / "out" / "trajectory.h5").write_bytes(b"not hdf5")
    assert rc.check(d, 0)[0] == rc.FAILED


def test_without_libhdf5_the_trajectory_is_not_checked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(rc, "load_hdf5", lambda: (None, "no libhdf5 found"))
    d = make_run(tmp_path / "r", 999, trajectory={"every": 100, "velocities": True})
    (d / "out" / "trajectory.h5").write_bytes(b"not read")  # that it exists needs no library
    code, lines = rc.check(d, 0)
    assert code == rc.COMPLETE
    assert any("not checked" in ln and "no libhdf5 found" in ln for ln in lines), lines
    assert rc.check(d, 0, require_hdf5=True)[0] == rc.FAILED


def test_xyz_trajectory_is_not_read(tmp_path: Path) -> None:
    d = make_run(tmp_path / "r", 999, trajectory={"every": 100})
    toml = (d / "run.toml").read_text().replace("trajectory.h5", "trajectory.xyz")
    (d / "run.toml").write_text(toml)
    code, lines = rc.check(d, 0)
    assert code == rc.COMPLETE
    assert any("not checked" in ln for ln in lines)
