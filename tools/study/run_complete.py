"""Is a run complete? The one completion check for study scripts that run the engine themselves.

    python3 tools/study/run_complete.py RUN [--exit-status N] [--require-hdf5]

RUN is the run's folder (with its run.toml) or the run.toml itself. `--exit-status` is the status
of the `ucmd run` that just ended; without it only the outputs are judged (the check before a run:
skip a complete one). The verdict is the exit code (issue #120; tools/queue/docs/agents.md,
"Exit codes of study scripts"):

    0  complete: the engine exited 0 (or no status was given) and every output that run.toml
       asks for is complete.
    3  continue: the engine stopped at the time limit (`timeout`: 124) or on SIGTERM or SIGINT
       (143, 130) and left a checkpoint. Submit the same job again; it continues from the
       checkpoint. Never 0, so the queue does not record an unfinished run as done.
    1  failed: anything else. A crash (also after the last row), exit 0 with an output short, a
       stop before the first checkpoint, a SIGKILL (137), an output that run.toml asks for and the
       engine did not write, an output that cannot be read.
    2  cannot check: no readable run.toml.

"Complete" follows the engine's run loops (ucmd-md `Dynamics::run_observed`, the bridge's
`while step < plan.steps`): an output with interval `every` gets a row or frame at every step s
with s % every == 0, from 0 up to and including `steps`. So the last one is at
steps // every * every, and there are steps // every + 1: rows 0, 3 and 6 for 6 steps every 3;
the last row is 999999 for 1000000 steps every 3, and also for 999999 steps. A restart first cuts
every output back to its checkpoint step, so the rule holds across restarts.

Checked: the thermo table (every row in order up to the last, and the columns that
`pressure_tensor` and `pressure_molecular` ask for) and the H5MD trajectory (the frames of
`position` and of each group that run.toml asks for: `velocity`, `force`). A requested group that
is missing is the fault of issue #117, an engine build that ignores `velocities = true` or
`forces = true`; running again with the same engine cannot cure it.

The trajectory is read with the system's HDF5 C library (1.10 or later) through ctypes, since
h5py is not in the standard library. Without that library the trajectory is not checked and the
output says so; `--require-hdf5` makes that a failure. UCMD_HDF5_LIB names the library if it is
not found by name. An `.xyz` trajectory is not read.

Standard library only (Python >= 3.11).
"""

from __future__ import annotations

import argparse
import ctypes
import ctypes.util
import functools
import itertools
import os
import sys
import tomllib
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

COMPLETE, FAILED, CANNOT_CHECK, CONTINUE = 0, 1, 2, 3
# a graceful stop: `timeout` after its signal (the engine ended within the grace time), and the
# engine's own 128 + signal for SIGINT and SIGTERM (ucmd-cli main.rs, bridge openmm_backend.py)
STOPS = {124: "stopped at the time limit", 130: "stopped by SIGINT", 143: "stopped by SIGTERM"}
TENSOR_COLUMNS = ("pressure_xx_bar", "pressure_yy_bar", "pressure_zz_bar",
                  "pressure_xy_bar", "pressure_xz_bar", "pressure_yz_bar")  # fmt: skip
# run.toml [output.trajectory] key -> the H5MD group it asks for (spec/trajectory-h5md.md)
TRAJECTORY_GROUPS = {"velocities": "particles/all/velocity", "forces": "particles/all/force"}
POSITION = "particles/all/position"
Series = tuple[bool, int, "int | None", str]  # complete, entries, last step, what is wrong


def last_row(steps: int, every: int) -> int:
    """Step of the last row (or frame) of a complete output written every `every` steps."""
    return steps // every * every


def row_count(steps: int, every: int) -> int:
    """Rows (or frames) of a complete output, the one at step 0 included."""
    return steps // every + 1


def compare(seen: Iterable[int], steps: int, every: int) -> Series:
    """The steps of an output against 0, every, 2 every, ... last_row(steps, every). An output
    that is only short is not wrong."""
    n, last = 0, None
    for s in seen:
        if s != n * every:
            return False, n, last, f"entry {n + 1} is step {s}, expected {n * every}"
        if s > steps:
            return False, n, last, f"entry {n + 1} is step {s}, after the last step {steps}"
        n, last = n + 1, s
    return n == row_count(steps, every), n, last, ""


def read_thermo(path: Path, steps: int, every: int) -> tuple[list[str], Series]:
    """Column names of a thermo table, and `compare` of the steps of its complete rows (a row
    cut off by a stop has no newline). Raises OSError."""

    def row_steps(lines: Iterable[bytes]) -> Iterator[int]:
        for line in lines:
            if not line.endswith(b"\n"):
                return
            if line.startswith(b"#") or not line.strip():
                continue
            cell = line.split(b"\t", 1)[0]
            try:
                yield int(cell)
            except ValueError:
                yield int(float(cell))

    with path.open("rb") as fh:
        first = fh.readline()
        columns = first[1:].decode().split() if first.startswith(b"#") else []
        try:
            return columns, compare(row_steps(itertools.chain([first], fh)), steps, every)
        except ValueError as exc:
            return columns, (False, 0, None, f"unreadable row ({exc})")


# -- HDF5 through ctypes ------------------------------------------------------------------------


@dataclass(frozen=True)
class Hdf5:
    lib: ctypes.CDLL
    native_int64: int  # the library's H5T_NATIVE_INT64


class Hdf5Error(Exception):
    pass


@functools.cache
def load_hdf5() -> tuple[Hdf5 | None, str]:
    """The HDF5 C library (1.10 or later, where hid_t has 64 bits), or None and why not."""
    os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")  # read-only; locks fail on NTFS
    given = os.environ.get("UCMD_HDF5_LIB")
    names = [given] if given else [ctypes.util.find_library(n) for n in ("hdf5_serial", "hdf5")]
    names = [n for n in names if n]
    if not names:
        return None, "no libhdf5 found (UCMD_HDF5_LIB can name it)"
    why = ""
    for name in names:
        try:
            lib = ctypes.CDLL(name)
        except OSError as exc:
            why = f"cannot load {name}: {exc}"
            continue
        hid, uint = ctypes.c_int64, ctypes.c_uint
        version = [uint(), uint(), uint()]
        lib.H5get_libversion.argtypes = [ctypes.POINTER(uint)] * 3
        if lib.H5get_libversion(*map(ctypes.byref, version)) < 0:
            why = f"{name}: no version"
            continue
        major, minor, release = (v.value for v in version)
        if (major, minor) < (1, 10):
            why = f"{name} is HDF5 {major}.{minor}.{release}; 1.10 or later is needed"
            continue
        lib.H5open()
        lib.H5Eset_auto2.argtypes = [hid, ctypes.c_void_p, ctypes.c_void_p]
        lib.H5Eset_auto2(0, None, None)  # H5E_DEFAULT: no error stack on stderr
        lib.H5Fopen.argtypes, lib.H5Fopen.restype = [ctypes.c_char_p, uint, hid], hid
        lib.H5Lexists.argtypes = [hid, ctypes.c_char_p, hid]
        lib.H5Dopen2.argtypes, lib.H5Dopen2.restype = [hid, ctypes.c_char_p, hid], hid
        lib.H5Dget_space.argtypes, lib.H5Dget_space.restype = [hid], hid
        lib.H5Sget_simple_extent_ndims.argtypes = [hid]
        dims = ctypes.POINTER(ctypes.c_ulonglong)
        lib.H5Sget_simple_extent_dims.argtypes = [hid, dims, dims]
        lib.H5Dread.argtypes = [hid, hid, hid, hid, hid, ctypes.c_void_p]
        for close in (lib.H5Fclose, lib.H5Dclose, lib.H5Sclose):
            close.argtypes = [hid]
        native = hid.in_dll(lib, "H5T_NATIVE_INT64_g").value  # set by H5open
        return Hdf5(lib, native), f"HDF5 {major}.{minor}.{release}"
    return None, why


def trajectory_steps(h5: Hdf5, path: Path, groups: list[str]) -> dict[str, list[int] | None]:
    """The `step` dataset of each time-dependent group; None for a group that is not there."""
    f = h5.lib.H5Fopen(str(path).encode(), 0, 0)  # H5F_ACC_RDONLY, H5P_DEFAULT
    if f < 0:
        raise Hdf5Error(f"cannot open {path.name} as HDF5")
    try:
        return {g: _steps(h5, f, g) for g in groups}
    finally:
        h5.lib.H5Fclose(f)


def _steps(h5: Hdf5, f: int, group: str) -> list[int] | None:
    lib, name = h5.lib, f"{group}/step"
    parts = name.split("/")
    for i in range(len(parts)):  # H5Lexists needs every link on the way to exist
        if lib.H5Lexists(f, "/".join(parts[: i + 1]).encode(), 0) <= 0:
            return None
    d = lib.H5Dopen2(f, name.encode(), 0)
    if d < 0:
        raise Hdf5Error(f"cannot open {name}")
    try:
        space = lib.H5Dget_space(d)
        if space < 0:
            raise Hdf5Error(f"cannot read the shape of {name}")
        try:
            if lib.H5Sget_simple_extent_ndims(space) != 1:
                raise Hdf5Error(f"{name} is not one-dimensional")
            n = (ctypes.c_ulonglong * 1)()
            lib.H5Sget_simple_extent_dims(space, n, None)
        finally:
            lib.H5Sclose(space)
        buf = (ctypes.c_int64 * n[0])()
        if n[0] and lib.H5Dread(d, h5.native_int64, 0, 0, 0, buf) < 0:  # H5S_ALL, H5P_DEFAULT
            raise Hdf5Error(f"cannot read {name}")
        return list(buf)
    finally:
        lib.H5Dclose(d)


# -- the check ----------------------------------------------------------------------------------


@dataclass
class Findings:
    lines: list[str] = field(default_factory=list)  # everything, in the order of the outputs
    faults: list[str] = field(default_factory=list)  # wrong; running again cannot cure it
    short: list[str] = field(default_factory=list)  # not complete yet
    progress: str = ""  # how far the thermo table is

    def note(self, line: str, kind: list[str] | None = None) -> None:
        self.lines.append(line)
        if kind is not None:
            kind.append(line)

    def series(self, what: str, result: Series) -> None:
        done, _n, _last, wrong = result
        if wrong:
            self.note(f"{what}; {wrong}", self.faults)
        else:
            self.note(what, None if done else self.short)


def check_thermo(f: Findings, out: Path, thermo: dict, steps: int) -> None:
    path, every = out / thermo.get("file", "thermo.tsv"), int(thermo.get("every", 1))
    if not path.is_file():
        f.note(f"{path.name}: missing", f.short)
        return
    try:
        columns, result = read_thermo(path, steps, every)
    except OSError as exc:  # e.g. the EIO of the kernel's ntfs driver on large files
        f.note(f"{path.name}: cannot read: {exc}", f.faults)
        return
    wanted = list(TENSOR_COLUMNS if thermo.get("pressure_tensor") else ())
    wanted += ["pressure_molecular_bar"] if thermo.get("pressure_molecular") else []
    absent = [c for c in wanted if c not in columns]
    if absent:
        f.note(f"{path.name}: no column {', '.join(absent)}, which run.toml asks for", f.faults)
    _done, n, last, _wrong = result
    what = (f"{path.name}: {n} of {row_count(steps, every)} rows, last step {last} "
            f"(complete: {last_row(steps, every)}; every {every} of {steps} steps)")  # fmt: skip
    f.series(what, result)
    f.progress = f"last thermo row at step {last}"


def check_trajectory(f: Findings, out: Path, traj: dict, steps: int, require_hdf5: bool) -> None:
    path, every = out / traj.get("file", "trajectory.h5"), int(traj.get("every", 1))
    if path.suffix == ".xyz":
        f.note(f"{path.name}: not checked (an .xyz trajectory is not read)")
        return
    if not path.is_file():
        f.note(f"{path.name}: missing", f.short)
        return
    asked = {g: key for key, g in TRAJECTORY_GROUPS.items() if traj.get(key)}
    groups = [POSITION, *asked]
    h5, why = load_hdf5()
    if h5 is None:
        names = ", ".join(g.rsplit("/", 1)[1] for g in groups)
        f.note(f"{path.name}: {names} not checked: {why}", f.faults if require_hdf5 else None)
        return
    try:
        found = trajectory_steps(h5, path, groups)
    except Hdf5Error as exc:
        f.note(f"{path.name}: {exc}", f.faults)
        return
    for group, seen in found.items():
        name = group.rsplit("/", 1)[1]
        if seen is None:
            asks = f"run.toml asks for it ({asked[group]} = true); " if group in asked else ""
            what = (f"{path.name}: no {name} group; {asks}an engine build that ignores requested "
                    "outputs (issue #117)")  # fmt: skip
            f.note(what, f.faults)
            continue
        result = compare(seen, steps, every)
        what = (f"{path.name}: {name}: {result[1]} of {row_count(steps, every)} frames, "
                f"last step {result[2]} (complete: {last_row(steps, every)})")  # fmt: skip
        f.series(what, result)


def check(run: Path, exit_status: int | None, require_hdf5: bool = False) -> tuple[int, list[str]]:
    """The verdict (COMPLETE, CONTINUE, FAILED or CANNOT_CHECK) and the lines that explain it;
    the last line is the verdict in words."""
    toml_path = run if run.is_file() else run / "run.toml"
    try:
        doc = tomllib.loads(toml_path.read_text())
        steps = int(doc["run"]["steps"])
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return CANNOT_CHECK, [f"cannot check: no readable run.toml with [run] steps ({exc})"]
    output = doc.get("output", {})
    out = toml_path.parent / output.get("directory", "out")
    f = Findings()
    if output.get("thermo"):
        check_thermo(f, out, output["thermo"], steps)
    if output.get("trajectory"):
        check_trajectory(f, out, output["trajectory"], steps, require_hdf5)
    if not output.get("thermo") and not output.get("trajectory"):
        f.note("no thermo table or trajectory in run.toml: only the exit status counts")
    given = exit_status is not None
    engine = f"engine exit {exit_status}" if given else "no engine exit status (outputs only)"
    lines = [*f.lines, engine]
    ckpt = output.get("checkpoint")
    ckpt_path = out / ckpt.get("file", "checkpoint.ucchk") if ckpt else None

    if f.faults:
        verdict = f"failed: {engine}; " + "; ".join(f.faults)
        return FAILED, [*lines, verdict]
    if exit_status in STOPS:
        stop = f"{STOPS[exit_status]} ({engine})"
        if ckpt_path is None or not ckpt_path.is_file():
            verdict = f"failed: {stop} before the first checkpoint; nothing to continue from"
            return FAILED, [*lines, verdict]
        verdict = (f"not complete, continue: {stop}; {f.progress or 'outputs'}; checkpoint "
                   f"{ckpt_path.name}: submit the same job again (exit 3)")  # fmt: skip
        return CONTINUE, [*lines, verdict]
    if exit_status not in (None, 0):
        verdict = f"failed: {engine}" + (f"; {f.progress}" if f.progress else "")
        return FAILED, [*lines, verdict]
    if f.short:
        verdict = f"failed: {engine} but not complete: " + "; ".join(f.short)
        return FAILED, [*lines, verdict]
    return COMPLETE, [*lines, f"complete: {engine}"]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run", type=Path, help="the run's folder (with run.toml) or its run.toml")
    ap.add_argument("--exit-status", type=int, help="status of the `ucmd run` that just ended")
    ap.add_argument("--require-hdf5", action="store_true",
                    help="fail if the trajectory cannot be read for want of libhdf5")  # fmt: skip
    args = ap.parse_args(argv)
    code, lines = check(args.run, args.exit_status, args.require_hdf5)
    name = args.run.parent.name if args.run.is_file() else args.run.name
    for line in lines[:-1]:
        print(f"  {line}")
    print(f"{name}: {lines[-1]}", flush=True)
    return code


if __name__ == "__main__":
    sys.exit(main())
