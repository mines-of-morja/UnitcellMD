"""VDOS of the Gruber spectra segment, split into Li⁺-bound and free molecules (README §3).

    ucmd-analysis/.venv/bin/python analyze.py RUN_DIR STRUCTURE.json OUT.json [--window-ps 10] [--skip-ps 10]

- Windows of `window-ps` after `skip-ps`. Per window, each molecule of EC, DMC, EMC, VC is bound if its
  carbonyl O is within the Li–O cutoff of some Li⁺ in every checked frame (every 0.1 ps), free if in
  none; PF₆⁻ is paired if its P is within the Li–P contact-pair cutoff. Mixed molecules are dropped
  for that window. The cutoffs are the first minima of g(r) from the transport segments
  (`analyze_structure.py`, STRUCTURE.json).
- VDOS per molecule: S(ν) = Σ_atoms m_a |FFT(w(t) v_a(t))|², Hann window w, summed over x, y, z,
  averaged over the molecules of a class (so bound and free are on one scale per molecule).
- Bands: peaks of the free spectrum inside the band windows of BANDS; the peak position is the vertex
  of a parabola through the three highest points of the class-averaged spectrum near it. The shift
  bound − free is given per window and as mean ± s.e. over windows.

A VDOS has no Raman intensities; positions are those of the force field. Reads the trajectory in
window-sized chunks (never all frames at once).
"""

from __future__ import annotations

import argparse
import json
import tomllib
from pathlib import Path

import h5py
import numpy as np

# Speed of light, exact by the SI definition (not a measured or rounded value).
C_CM_PER_PS = 299792458.0 * 100.0 * 1e-12

# Band search windows in the force field's spectrum (cm⁻¹), chosen around the experimental Raman
# bands of docs/research/li-shell-experiments.md and the carbonyl stretch; the force-field band can
# sit elsewhere, so each window is wide. Fixed before the run (README §3).
BANDS = {
    "EC": {"ring_715": (640, 800), "ring_893": (820, 980), "C=O": (1650, 1950)},
    "DMC": {"O-CH3_915": (820, 1000), "C=O": (1650, 1950)},
    "EMC": {"O-C_930": (850, 1010), "C=O": (1650, 1950)},
    "VC": {"C=O": (1650, 1950)},
    "PF6": {"nu1_741": (650, 830)},
}
REPRESENTATIVE = {"EC": ("O", 1), "DMC": ("O", 1), "EMC": ("O", 1), "VC": ("O", 1), "PF6": ("P", None)}


CHUNK_ATOMS = 400  # atoms per FFT call (memory: 5000 frames × 8 padding × 400 × 3 × 16 B ≈ 0.8 GB)
PAD = 8  # zero padding of the FFT: the spectrum on an 8× finer grid, so the peak vertex is not bin-biased


def vdos(v: np.ndarray, masses: np.ndarray, dt_ps: float) -> tuple[np.ndarray, np.ndarray]:
    """(ν in cm⁻¹, S) of velocities v (frames, atoms, 3) in nm/ps with masses (atoms,) in amu.

    S(ν) = Σ_a m_a Σ_xyz |FFT(w v)|², with a Hann window w over the frames. Units are arbitrary but
    the same for every call with the same length, so classes can be compared per molecule. The FFT
    is zero-padded to PAD·n points: this interpolates the same spectrum, it adds no resolution."""
    n = v.shape[0]
    w = np.hanning(n)[:, None, None]
    f = np.fft.rfft(v * w, n=PAD * n, axis=0)
    s = (np.abs(f) ** 2).sum(axis=2) @ masses
    nu = np.fft.rfftfreq(PAD * n, d=dt_ps) / C_CM_PER_PS
    return nu, s


def peak_position(nu: np.ndarray, s: np.ndarray, lo: float, hi: float) -> float:
    """Vertex of the parabola through the highest point of s in [lo, hi] and its two neighbours."""
    idx = np.nonzero((nu >= lo) & (nu <= hi))[0]
    k = int(idx[np.argmax(s[idx])])
    if k == 0 or k == len(s) - 1:
        return float(nu[k])
    y0, y1, y2 = s[k - 1], s[k], s[k + 1]
    den = y0 - 2.0 * y1 + y2
    off = 0.0 if den == 0 else 0.5 * (y0 - y2) / den
    return float(nu[k] + off * (nu[1] - nu[0]))


def bound_mask(xs: np.ndarray, boxes: np.ndarray, li: np.ndarray, sites: np.ndarray,
               r_cut: float) -> np.ndarray:  # fmt: skip
    """(frames, sites) bool: the site is within r_cut of some Li⁺ (minimum image)."""
    out = np.empty((len(xs), len(sites)), dtype=bool)
    for f, (x, h) in enumerate(zip(xs, boxes, strict=True)):
        d = x[sites][:, None, :] - x[li][None, :, :]
        s = d @ np.linalg.inv(h)
        s -= np.round(s)
        out[f] = (np.linalg.norm(s @ h, axis=-1) < r_cut).any(axis=1)
    return out


def classify(mask: np.ndarray) -> np.ndarray:
    """Per site: 1 bound in every frame, 0 free in every frame, −1 mixed."""
    return np.where(mask.all(axis=0), 1, np.where(~mask.any(axis=0), 0, -1))


def _molecule_atoms(doc: dict) -> dict[str, list[np.ndarray]]:
    """Atom indices of every molecule, by molecule type, in canonical order."""
    types = doc["molecule_types"]
    out: dict[str, list[np.ndarray]] = {}
    start = 0
    for comp in doc["components"]:
        name = comp["molecule_type"]
        n_atoms = len(types[name]["atoms"])
        for _ in range(comp["count"]):
            out.setdefault(name, []).append(np.arange(start, start + n_atoms))
            start += n_atoms
    return out


def _site(doc: dict, name: str, atoms: np.ndarray) -> int:
    """Index of the representative atom of a molecule: carbonyl O (one bond) or P."""
    element, bonds = REPRESENTATIVE[name]
    t = doc["molecule_types"][name]
    elements = [a["element"] for a in t["atoms"]]
    count = np.zeros(len(elements), dtype=int)
    for b in t.get("bonds", []):
        i, j = b["atoms"] if isinstance(b, dict) else b[:2]
        count[i] += 1
        count[j] += 1
    for k, e in enumerate(elements):
        if e == element and (bonds is None or count[k] == bonds):
            return int(atoms[k])
    raise ValueError(f"no {element} site in {name}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("structure", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--window-ps", type=float, default=10.0)
    ap.add_argument("--skip-ps", type=float, default=10.0)
    ap.add_argument("--check-every-ps", type=float, default=0.1)
    a = ap.parse_args()
    cfg = tomllib.loads((a.run_dir / "run.toml").read_text())
    path = a.run_dir / cfg["output"]["directory"] / cfg["output"]["trajectory"]["file"]
    st = json.loads(a.structure.read_text())["rdf"]
    cut = {m: st[f"{m}:O:1"]["r_cut_nm"] for m in ("EC", "DMC", "EMC", "VC")}
    cut["PF6"] = st["PF6:P"]["r_cut_nm"]
    with h5py.File(path, "r") as fh:
        doc = json.loads(fh["parameters/ucmd/system_json"][()])
        pos, vel = fh["particles/all/position/value"], fh["particles/all/velocity/value"]
        steps = fh["particles/all/position/step"][()]
        if not np.array_equal(steps, fh["particles/all/velocity/step"][()]):
            raise SystemExit("positions and velocities at different steps")
        masses = np.asarray(fh["particles/all/mass"][()], dtype=np.float64).reshape(-1)
        box = np.asarray(fh["particles/all/box/edges/value"][0], dtype=np.float64)
        dt_ps = float(cfg["run"]["timestep_fs"]) * 1e-3 * (steps[1] - steps[0])
        per_win = round(a.window_ps / dt_ps)
        first = round(a.skip_ps / dt_ps)
        n_win = (len(steps) - first) // per_win
        check = max(1, round(a.check_every_ps / dt_ps))
        mols = _molecule_atoms(doc)
        li = np.array([m[0] for m in mols["Li"]])
        sites = {n: np.array([_site(doc, n, m) for m in mols[n]]) for n in BANDS}
        spectra: dict[str, dict[str, list]] = {n: {"bound": [], "free": [], "nb": [], "nf": []}
                                                for n in BANDS}  # fmt: skip
        nu = None
        for w in range(n_win):
            sl = slice(first + w * per_win, first + (w + 1) * per_win)
            v = np.asarray(vel[sl], dtype=np.float64)
            xs = np.asarray(pos[sl][::check], dtype=np.float64)
            boxes = np.repeat(box[None], len(xs), axis=0)
            for n in BANDS:
                cls = classify(bound_mask(xs, boxes, li, sites[n], cut[n]))
                for label, val in (("bound", 1), ("free", 0)):
                    chosen = [mols[n][k] for k in np.nonzero(cls == val)[0]]
                    spectra[n]["nb" if val else "nf"].append(len(chosen))
                    if not chosen:
                        spectra[n][label].append(None)
                        continue
                    idx = np.concatenate(chosen)
                    s = 0.0
                    for c in range(0, len(idx), CHUNK_ATOMS):  # S is additive over atoms
                        part = idx[c : c + CHUNK_ATOMS]
                        nu, s_part = vdos(v[:, part], masses[part], dt_ps)
                        s = s + s_part
                    spectra[n][label].append(s / len(chosen))
            print(f"window {w + 1}/{n_win} done", flush=True)
    res: dict = {"run": str(a.run_dir), "dt_ps": dt_ps, "window_ps": a.window_ps,
                 "windows": n_win, "cutoffs_nm": cut, "species": {}}  # fmt: skip
    for n, d in spectra.items():
        good = [k for k in range(n_win) if d["bound"][k] is not None and d["free"][k] is not None]
        r: dict = {"bound_per_window": d["nb"], "free_per_window": d["nf"], "bands": {}}
        if good:
            sb = np.mean([d["bound"][k] for k in good], axis=0)
            sf = np.mean([d["free"][k] for k in good], axis=0)
            for band, (lo, hi) in BANDS[n].items():
                pf = peak_position(nu, sf, lo, hi)
                pb = peak_position(nu, sb, pf - 40, pf + 40)
                shifts = []
                for k in good:
                    f_k = peak_position(nu, d["free"][k], pf - 25, pf + 25)
                    b_k = peak_position(nu, d["bound"][k], pf - 40, pf + 40)
                    shifts.append(b_k - f_k)
                se = float(np.std(shifts, ddof=1) / np.sqrt(len(shifts))) if len(shifts) > 1 else None
                r["bands"][band] = {"free_cm1": pf, "bound_cm1": pb, "shift_cm1": pb - pf,
                                    "shift_windows_mean": float(np.mean(shifts)),
                                    "shift_windows_se": se, "windows_used": len(good)}  # fmt: skip
            m = (nu > 300) & (nu < 2100)
            r["spectrum"] = {"nu_cm1": nu[m].round(2).tolist(), "bound": sb[m].tolist(),
                             "free": sf[m].tolist()}  # fmt: skip
        res["species"][n] = r
    a.out.write_text(json.dumps(res, indent=1))
    print(json.dumps({n: res["species"][n]["bands"] for n in BANDS}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
