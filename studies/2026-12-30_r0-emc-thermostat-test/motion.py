"""Kinetic temperature by kind of motion: molecule centres, whole-molecule rotation, internal motion (README §3)."""

from __future__ import annotations

import numpy as np

KB = 0.00831446261815324  # kJ mol⁻¹ K⁻¹


def temperatures(x: np.ndarray, v: np.ndarray, m: np.ndarray, mol: np.ndarray, com_removed: bool) -> dict[str, float]:
    """x (nm, molecules whole), v (nm/ps) and m (amu) per atom, a Drude particle counted in its atom; mol: 0..n−1.
    `com_removed`: the box momentum is held at zero, which takes three degrees of freedom from the centres."""
    n = int(mol.max()) + 1
    big = np.bincount(mol, weights=m, minlength=n)

    def total(a: np.ndarray) -> np.ndarray:
        return np.stack([np.bincount(mol, weights=a[:, k], minlength=n) for k in range(3)], axis=1)

    xc, vc = total(m[:, None] * x) / big[:, None], total(m[:, None] * v) / big[:, None]
    dx, dv = x - xc[mol], v - vc[mol]
    k_com = 0.5 * float((big[:, None] * vc**2).sum())
    ang = total(m[:, None] * np.cross(dx, dv))
    r2 = (dx**2).sum(axis=1)
    inertia = np.empty((n, 3, 3))
    for a in range(3):
        for b in range(3):
            inertia[:, a, b] = np.bincount(mol, weights=m * ((a == b) * r2 - dx[:, a] * dx[:, b]), minlength=n)
    k_rot = 0.5 * float(np.einsum("ia,ia->", ang, np.linalg.solve(inertia, ang[..., None])[..., 0]))
    k_all = 0.5 * float((m[:, None] * v**2).sum())
    free = 3 if com_removed else 0
    return {
        "centres_K": 2 * k_com / ((3 * n - free) * KB),
        "rotation_K": 2 * k_rot / (3 * n * KB),
        "internal_K": 2 * (k_all - k_com - k_rot) / ((3 * len(m) - 6 * n) * KB),
        "all_K": 2 * k_all / ((3 * len(m) - free) * KB),
    }


def block_mean(a: np.ndarray, blocks: int = 10) -> tuple[float, float]:
    means = [float(b.mean()) for b in np.array_split(np.asarray(a, dtype=float), blocks)]
    return float(np.mean(means)), float(np.std(means, ddof=1) / np.sqrt(blocks))
