"""Way C: power spectra of the stored velocities of the dense run, own code (numpy only).

    spectrum.py trajectory.h5 system.json b_modes.json SPECIES OUT.npz          (ucmd-analysis/.venv, one species per call)

Frames from 10 ps on. Segments of N frames, Hann taper, |FFT|^2 normalised so that the sum over the bins of a one-sided spectrum is
<m v^2> of the segment (Parseval), i.e. kT per degree of freedom at equipartition. Written in units of K per bin (divided by k_B).
- total: all atoms, per element (segments of 4096 frames, bins of 4.07 cm^-1)
- com: molecular centres; rot: I^(-1/2) L of the rigid rotation; int: what is left
- mode: velocities projected on the mass-weighted normal modes of way B (segments of 2048 frames), after a mass-weighted Kabsch
  rotation of every frame; methyl hydrogens are relabelled once per segment (cyclic permutation closest to the reference)
"""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import h5py
import numpy as np

KB = 0.00831446261815324  # kJ/mol/K
C_CM_PS = 0.0299792458
START, STOP = 5000, 30000
METHYL = {"DMC": [(6, 7, 8), (9, 10, 11)], "EMC": [(7, 8, 9), (12, 13, 14)]}
ELEMENT = {1.008: "H", 6.941: "Li", 12.011: "C", 15.999: "O", 15.9994: "O", 18.998: "F", 30.974: "P"}


def spectrum(y: np.ndarray) -> np.ndarray:
    """One-sided power of y (frames, ...) along axis 0; the sum over bins is the taper-weighted <y^2>. Units of y^2."""
    n = len(y)
    w = np.sin(np.pi * (np.arange(n) + 0.5) / n) ** 2
    f = np.fft.rfft(y * w.reshape(-1, *[1] * (y.ndim - 1)), axis=0)
    p = (f.real**2 + f.imag**2) / (n * (w**2).sum())
    p[1:-1] *= 2  # n even
    return p


def load(g, name, a, b, atoms, n):
    x = g[f"{name}/value"][a:b, atoms[0] : atoms[1]].astype(np.float32)
    return x.reshape(b - a, -1, n, 3)


def rotations(x, ref, m):
    """Rotation R (.., 3, 3) with x_rel ~ ref @ R (rows), mass-weighted Kabsch."""
    h = np.einsum("a,ai,...aj->...ij", m, ref, x)
    u, _, vt = np.linalg.svd(h)
    det = np.sign(np.linalg.det(u @ vt))
    u[..., :, 2] *= det[..., None]
    return u @ vt


def main() -> int:
    traj, sysjson, bjson, sp, out = sys.argv[1:6]
    doc = json.loads(Path(sysjson).read_text())
    b = json.loads(Path(bjson).read_text())["species"].get(sp)
    off = 0
    for comp in doc["components"]:
        n = len(doc["molecule_types"][comp["molecule_type"]]["atoms"])
        if comp["molecule_type"] == sp:
            break
        off += n * comp["count"]
    atoms, m = (off, off + n * comp["count"]), np.array([a["mass_amu"] for a in doc["molecule_types"][sp]["atoms"]])
    el = np.array([ELEMENT[q] for q in m])
    res = {"count": comp["count"], "m": m, "el": el}
    with h5py.File(traj) as h:
        g = h["particles/all"]
        N = 4096
        acc: dict[str, list] = {}
        for a in range(START, STOP - N + 1, N):
            v = load(g, "velocity", a, a + N, atoms, n)
            sm = np.sqrt(m)[:, None].astype(np.float32)
            for e in np.unique(el):
                acc.setdefault("total_" + e, []).append(spectrum((v * sm)[:, :, el == e]).sum(-1).mean((1, 2)) * (el == e).sum() / KB)
            if n > 1:
                x = load(g, "position", a, a + N, atoms, n).astype(float)
                v = v.astype(float)
                M = m.sum()
                vc = np.einsum("a,tmai->tmi", m, v) / M
                xr = x - np.einsum("a,tmai->tmi", m, x)[:, :, None] / M
                vr = v - vc[:, :, None]
                L = np.einsum("a,tmai->tmi", m, np.cross(xr, vr))
                inert = np.einsum("a,tma->tm", m, (xr**2).sum(-1))[..., None, None] * np.eye(3) - np.einsum("a,tmai,tmaj->tmij", m, xr, xr)
                w, q = np.linalg.eigh(inert)
                u = np.einsum("tmij,tmj,tmkj,tmk->tmi", q, w**-0.5, q, L)
                acc.setdefault("com", []).append(spectrum(vc * np.sqrt(M)).sum(-1).mean(1) / KB)
                acc.setdefault("rot", []).append(spectrum(u).sum(-1).mean(1) / KB)
        for k, v in acc.items():
            res[k] = np.array(v)
        res["nu"] = np.fft.rfftfreq(N, 0.002) / C_CM_PS
        if b and "mode" not in sys.argv[6:7]:
            N = 2048
            c = max(b["conformers"], key=lambda q: q["count"])
            ref = np.array(c["x_nm"])
            ref = ref - m @ ref / m.sum()
            vec = np.array(c["vectors"]).reshape(-1, n, 3)
            res["nu_b"] = np.array(c["nu_cm1"])
            perms = [np.arange(n)]
            for tri in METHYL.get(sp, []):
                new = []
                for p, s in itertools.product(perms, range(3)):
                    q = p.copy()
                    q[list(tri)] = [p[tri[(i + s) % 3]] for i in range(3)]
                    new.append(q)
                perms = new
            spec, keep = [], []
            for a in range(START, STOP - N + 1, N):
                x = load(g, "position", a, a + N, atoms, n).astype(float)
                v = load(g, "velocity", a, a + N, atoms, n).astype(float)
                x -= np.einsum("a,tmai->tmi", m, x)[:, :, None] / m.sum()
                mid = x[N // 2]
                rms = []
                for p in perms:
                    y = mid[:, p]
                    r = rotations(y, ref, m)
                    rms.append(np.einsum("a,mai->m", m, (y - ref @ r) ** 2) / m.sum())
                rms = np.array(rms)
                best = np.array(perms)[rms.argmin(0)]
                take = np.take_along_axis
                x = take(x, best[None, :, :, None], 2)
                v = take(v, best[None, :, :, None], 2)
                ok = np.sqrt(rms.min(0)) < 0.03  # nm: drops other conformers (EMC gauche)
                x, v = x[:, ok], v[:, ok]
                r = rotations(x, ref, m)
                vb = np.einsum("tmai,tmji->tmaj", v, r)  # into the molecule's frame
                qd = np.einsum("kaj,a,tmaj->tmk", vec, np.sqrt(m), vb, optimize=True)
                spec.append(spectrum(qd).mean(1) / KB)
                keep.append(float(ok.mean()))
            res["mode"], res["mode_nu"], res["mode_kept"] = np.array(spec), np.fft.rfftfreq(N, 0.002) / C_CM_PS, np.array(keep)
    np.savez(out, **res)
    tot = sum(v.sum() for k, v in ((k, res[k].mean(0)) for k in res if k.startswith("total_")))
    print(sp, comp["count"], "T(all) = %.2f K" % (tot / (3 * n)), *(f"T({k}) = {res[k].mean(0).sum() / 3:.2f}" for k in ("com", "rot") if k in res),
          "kept", np.round(res.get("mode_kept", [1]), 2)[:4])  # fmt: skip
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
