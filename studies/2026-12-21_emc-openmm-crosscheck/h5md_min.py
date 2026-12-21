"""A minimal H5MD writer for the plain-OpenMM reference runs of this study.

It writes exactly the groups that `ucmd_analysis.io.read_h5md` and V-1's `com_temperature` read: the package's
`system.json` as `parameters/ucmd/system_json`, per-atom mass, charge and molecule index, and positions (unwrapped),
velocities and box edges as time series. Units are the spec's (nm, ps, amu). Frames are appended and the file is
flushed after each block, so that a run can resume from its last checkpoint (`truncate`). Needs numpy and h5py only.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

SERIES = ("position", "velocity", "box/edges")


def per_atom(doc: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Masses (amu), charges (e) and molecule indices in canonical order (components, instances, template atoms)."""
    masses, charges, mol = [], [], []
    k = 0
    for comp in doc["components"]:
        atoms = doc["molecule_types"][comp["molecule_type"]]["atoms"]
        for _ in range(comp["count"]):
            masses += [a["mass_amu"] for a in atoms]
            charges += [a.get("charge_e") or 0.0 for a in atoms]
            mol += [k] * len(atoms)
            k += 1
    return np.array(masses, dtype=float), np.array(charges, dtype=float), np.array(mol, dtype=np.int64)


def create(path: Path, system_json_text: str, provenance: dict[str, str]) -> None:
    """A new, empty trajectory for the package whose system.json text is given."""
    import h5py

    doc = json.loads(system_json_text)
    masses, charges, mol = per_atom(doc)
    n = len(masses)
    with h5py.File(path, "w") as fh:
        fh.create_group("h5md").attrs["creator"] = "studies/2026-12-21_emc-openmm-crosscheck"
        params = fh.create_group("parameters/ucmd")
        params.create_dataset("system_json", data=system_json_text, dtype=h5py.string_dtype())
        for key, value in provenance.items():
            params.attrs[key] = value
        part = fh.create_group("particles/all")
        part.create_dataset("mass", data=masses)
        part.create_dataset("charge", data=charges)
        part.create_dataset("molecule_index", data=mol)
        for name in SERIES:
            g = part.create_group(name)
            shape = (3, 3) if name == "box/edges" else (n, 3)
            g.create_dataset("step", shape=(0,), maxshape=(None,), dtype=np.int64)
            g.create_dataset("time", shape=(0,), maxshape=(None,), dtype=np.float64)
            g.create_dataset("value", shape=(0, *shape), maxshape=(None, *shape), dtype=np.float32,
                             chunks=(1, *shape))  # fmt: skip


def append(path: Path, steps: list[int], times_ps: list[float], positions_nm: list[np.ndarray],
           velocities_nm_per_ps: list[np.ndarray], boxes_nm: list[np.ndarray]) -> int:  # fmt: skip
    """Append frames; returns the number of frames in the file afterwards."""
    import h5py

    with h5py.File(path, "a") as fh:
        part = fh["particles/all"]
        for name, values in zip(SERIES, (positions_nm, velocities_nm_per_ps, boxes_nm), strict=True):
            g = part[name]
            old = g["step"].shape[0]
            new = old + len(steps)
            for key, data in (("step", steps), ("time", times_ps), ("value", values)):
                g[key].resize(new, axis=0)
                g[key][old:new] = np.asarray(data)
        return int(part["position/step"].shape[0])


def frames(path: Path) -> int:
    import h5py

    with h5py.File(path, "r") as fh:
        return int(fh["particles/all/position/step"].shape[0])


def truncate(path: Path, n_frames: int) -> None:
    """Drop frames after the first n_frames (written after the last checkpoint)."""
    import h5py

    with h5py.File(path, "a") as fh:
        for name in SERIES:
            g = fh["particles/all"][name]
            for key in ("step", "time", "value"):
                g[key].resize(n_frames, axis=0)
