"""README section 10: synthetic trajectories with a known answer for the Green–Kubo/Einstein gap of C2.

    ucmd-analysis/.venv/bin/python ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/synthetic.py OUT.json

Two generators, used by `test_gap.py` and by the calibration run of `main`:

- `caged_trajectory`: the summed current of each ion species is a stationary Gaussian process with a chosen
  spectrum, drawn on a 1 fs grid (spectral synthesis); the positions are its trapezoid integral on that grid, which
  is what velocity Verlet writes (README section 10, part A); every `every`-th point is a frame. The cation's
  current carries a cage oscillation (a band at `nu0_thz`) whose integral is nearly zero, plus a slow part, so its
  running integral must cancel a first lobe many times the plateau, as Li⁺'s does. The exact L is known. The band
  positions, widths and areas are a scan, not values for the electrolyte.
- `nhc_corrugated`: particles in a smooth periodic potential, integrated with the bridge's Nosé–Hoover-chain
  splitting O(½) B(½) A(1) F B(½) O(½) and its five-stage Suzuki–Yoshida chain update (ucmd-engine
  bridge/src/ucmd_bridge/integrators.py; Martyna, Tuckerman, Tobias, Klein, Mol. Phys. 87, 1117 (1996)), with the
  centre-of-mass velocity removed at the start of every 100th step as OpenMM's CMMotionRemover does. It returns
  the velocities as the bridge writes them (after the closing O(½)) and also as they were before that half-step.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from ucmd_analysis import constants as c
from ucmd_analysis.io import Trajectory, system_from_json

HERE = Path(__file__).resolve().parent
T_K = 293.15
BOX_NM = 78.485 ** (1 / 3)  # the volume of the 1 M box (README section 2); only sets the unit of L
H_FINE_PS = 0.001  # the 1 fs time step of the runs


def _analyze():
    spec = importlib.util.spec_from_file_location("sc2_analyze", HERE / "analyze.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def lobe_spectrum(nu: np.ndarray, *, c_fast: float, fast_width_ps: float, plateau: float,
                  slow_width_ps: float) -> np.ndarray:  # fmt: skip
    """Spectrum of C(t) = A₁ g₁(t) − A₂ (g₂(t) − g₁(t)), g_i = exp(−t²/2s_i²), s₂ > s₁: a positive lobe of height
    A₁ = c_fast and a slower negative lobe that vanishes at t = 0 (the current reversing as the cage pushes back);
    A₂ is set by ∫₀^∞ C dt = `plateau` (nm²/ps per component). Non-negative for every ν when plateau > 0: g₂'s
    spectrum decays fastest, and at ν = 0 the sum is the plateau."""
    k = math.sqrt(math.pi / 2)
    a2 = (c_fast * fast_width_ps * k - plateau) / ((slow_width_ps - fast_width_ps) * k)
    if plateau <= 0 or a2 < 0:
        raise ValueError("needs 0 < plateau < c_fast·s₁·√(π/2)")
    g = math.sqrt(2 * math.pi)

    def gs(s: float) -> np.ndarray:
        return s * g * np.exp(-2 * (math.pi * s * nu) ** 2)

    return (c_fast + a2) * gs(fast_width_ps) - a2 * gs(slow_width_ps)


def rattle_spectrum(nu: np.ndarray, *, c0: float, nu0_thz: float, osc_width_ps: float) -> np.ndarray:
    """The cage oscillation as the velocity of a bound coordinate q: S_v(ν) = (2πν)² S_q(ν), S_q two Gaussian bands
    at ±ν₀ of width σ = 1/(2π s_o). It has no weight at ν = 0 (a rattling ion's velocity integrates to zero) and
    C(0) = c0."""
    sigma = 1.0 / (2 * math.pi * osc_width_ps)
    bands = np.exp(-0.5 * ((nu - nu0_thz) / sigma) ** 2) + np.exp(-0.5 * ((nu + nu0_thz) / sigma) ** 2)
    # ∫ ν² (bands) dν = 2 σ √(2π) (ν₀² + σ²)
    return c0 * nu**2 * bands / (2 * sigma * math.sqrt(2 * math.pi) * (nu0_thz**2 + sigma**2))


def ion_spectrum(nu: np.ndarray, *, c0: float, lobe: dict, rattle: dict | None = None) -> np.ndarray:
    """A species current: the lobes, plus a cage oscillation that carries the rest of C(0) = c0."""
    s = lobe_spectrum(nu, **lobe)
    if rattle is not None:
        s = s + rattle_spectrum(nu, c0=c0 - lobe["c_fast"], **rattle)
    elif abs(lobe["c_fast"] - c0) > 1e-12 * c0:
        raise ValueError("without a cage oscillation the lobe carries all of C(0)")
    return s


def gaussian_currents(rng: np.random.Generator, spectra: list[np.ndarray], m: int) -> list[np.ndarray]:
    """One (m, 3) stationary Gaussian series per spectrum, on the grid ν_k = k/(m h), periodic with period m h.

    Circulant embedding: y = FFT(√(S(ν_k)/(h m)) (a + i b)) has Re y and Im y independent, each with the
    autocovariance (1/(m h)) Σ_k S(ν_k) e^{2πiν_k t}, the Riemann sum of ∫S(ν) e^{2πiνt} dν = C(t)."""
    out = []
    for s in spectra:
        amp = np.sqrt(np.clip(s, 0.0, None) / (H_FINE_PS * m))
        series = np.empty((m, 3))
        z = amp[:, None] * (rng.standard_normal((m, 2)) + 1j * rng.standard_normal((m, 2)))
        y = np.fft.fft(z, axis=0)
        series[:, 0], series[:, 1], series[:, 2] = y[:, 0].real, y[:, 0].imag, y[:, 1].real
        out.append(series)
    return out


def _doc() -> dict:
    """One pseudo-atom per ion species (it carries the species' summed current) and a static heavy particle that
    pins the barycentre, as in ucmd-analysis's Green–Kubo tests."""

    def one(element: str, q: int, mass: float) -> dict:
        return {"formal_charge_e": q, "atoms": [{"name": "X", "element": element, "mass_amu": mass,
                                                 "charge_e": float(q)}], "bonds": []}  # fmt: skip

    return {
        "molecule_types": {"Li": one("Li", 1, 7.0), "PF6": one("F", -1, 145.0), "S": one("Xe", 0, 1.0e12)},
        "components": [{"molecule_type": n, "count": 1} for n in ("Li", "PF6", "S")],
    }


def l_per_integral() -> float:
    """1/(J m s) per nm²/ps of ∫₀^∞ ⟨J(0)·J(t)⟩ dt: L = that integral / (3 k_B T V)."""
    v_m3 = BOX_NM**3 * c.NM_IN_M**3
    return c.NM2_PER_PS_IN_M2_PER_S / (3 * c.BOLTZMANN_J_PER_K * T_K * v_m3)


def caged_trajectory(rng: np.random.Generator, *, frames: int, every: int, cation: dict, anion: dict,
                     cation_velocity_scale: float = 1.0, cation_extra_walk_nm2_per_ps: float = 0.0,
                     ) -> tuple[Trajectory, dict]:  # fmt: skip
    """A trajectory of `frames` frames, `every` fine steps apart, and the exact L₊₊ and L₋₋ of its process.

    Defects for the tests: `cation_velocity_scale` multiplies the stored cation velocities (not the positions);
    `cation_extra_walk_nm2_per_ps` adds to the stored cation positions a random walk with that diffusion coefficient
    per component that the velocities do not carry (then Einstein exceeds Green–Kubo by 3 D_w in units of the
    integral)."""
    need = (frames - 1) * every + 1
    m = 1 << max(10, math.ceil(math.log2(need)))
    nu = np.fft.fftfreq(m, d=H_FINE_PS)
    s_cat = ion_spectrum(nu, **cation)
    s_an = ion_spectrum(nu, **anion)
    j_cat, j_an = gaussian_currents(rng, [s_cat, s_an], m)
    sel = slice(0, need, every)
    v, x = [], []
    for j in (j_cat, j_an):
        path = np.zeros_like(j[:need])
        path[1:] = np.cumsum(0.5 * (j[1:need] + j[: need - 1]), axis=0) * H_FINE_PS
        v.append(j[:need][sel])
        x.append(path[sel])
    if cation_extra_walk_nm2_per_ps:
        dt = every * H_FINE_PS
        steps = rng.normal(0.0, math.sqrt(2 * cation_extra_walk_nm2_per_ps * dt), (frames, 3))
        steps[0] = 0.0
        x[0] = x[0] + np.cumsum(steps, axis=0)
    v[0] = v[0] * cation_velocity_scale
    zero = np.zeros((frames, 1, 3))
    vel = np.concatenate([v[0][:, None], v[1][:, None], zero], axis=1)
    pos = np.concatenate([x[0][:, None], x[1][:, None], zero], axis=1) + BOX_NM / 2
    times = np.arange(frames) * every * H_FINE_PS
    traj = Trajectory(system_from_json(_doc()), np.arange(frames) * every, times, pos,
                      np.tile(np.eye(3) * BOX_NM, (frames, 1, 1)), {}, velocities_nm_per_ps=vel)  # fmt: skip
    # ∫₀^∞ ⟨J·J⟩ dt = 3 · S(0)/2 per species (S per component); the heavy particle moves the barycentre by 1e-11
    exact = {"L_pp": 1.5 * float(s_cat[0]) * l_per_integral(), "L_mm": 1.5 * float(s_an[0]) * l_per_integral()}
    return traj, exact


# --- the bridge's Nosé–Hoover chain on a toy system -----------------------------------------------------------


def suzuki_yoshida5() -> list[float]:
    w = 1.0 / (4.0 - 4.0 ** (1.0 / 3.0))
    return [w, w, 1.0 - 4.0 * w, w, w]


class Chain:
    """thermostat.rs / integrators.py `_chain`, step by step: Q₁ = N_f kT τ², Q_j = kT τ²."""

    def __init__(self, dof: float, kt: float, tau_ps: float, length: int = 3) -> None:
        self.dof, self.kt, self.m = dof, kt, length
        self.q = [dof * kt * tau_ps**2] + [kt * tau_ps**2] * (length - 1)
        self.xi = [0.0] * length
        self.vxi = [0.0] * length

    def _g(self, j: int, two_k: float) -> float:
        if j == 0:
            return (two_k - self.dof * self.kt) / self.q[0]
        return (self.q[j - 1] * self.vxi[j - 1] ** 2 - self.kt) / self.q[j]

    def half_step(self, two_k: float, dt: float) -> float:
        """Propagate over dt/2; returns the factor every velocity is scaled by."""
        scale, m, vxi = 1.0, self.m, self.vxi
        for w in suzuki_yoshida5():
            t = w * 0.5
            vxi[m - 1] += 0.5 * t * dt * self._g(m - 1, two_k)
            for j in range(m - 2, -1, -1):
                s = math.exp(-0.25 * t * dt * vxi[j + 1])
                vxi[j] = (vxi[j] * s + 0.5 * t * dt * self._g(j, two_k)) * s
            s1 = math.exp(-t * dt * vxi[0])
            scale *= s1
            two_k *= s1 * s1
            for j in range(m):
                self.xi[j] += t * dt * vxi[j]
            for j in range(m - 1):
                s = math.exp(-0.25 * t * dt * vxi[j + 1])
                vxi[j] = (vxi[j] * s + 0.5 * t * dt * self._g(j, two_k)) * s
            vxi[m - 1] += 0.5 * t * dt * self._g(m - 1, two_k)
        return scale


def corrugated_force(x: np.ndarray, u0: float, period_nm: float) -> np.ndarray:
    """F = −∇U for U = u0 cos(kx) cos(ky) cos(kz), k = 2π/period (kJ/mol/nm); not separable, so chaotic."""
    k = 2 * math.pi / period_nm
    cx, cy, cz = np.cos(k * x[:, 0]), np.cos(k * x[:, 1]), np.cos(k * x[:, 2])
    sx, sy, sz = np.sin(k * x[:, 0]), np.sin(k * x[:, 1]), np.sin(k * x[:, 2])
    return u0 * k * np.stack([sx * cy * cz, cx * sy * cz, cx * cy * sz], axis=1)


def nhc_corrugated(rng: np.random.Generator, *, n_cation: int, n_anion: int, steps: int, every: int,
                   dt_ps: float = 0.001, tau_ps: float = 0.1, u0: float = 2.0, period_nm: float = 0.25,
                   start_temperature_K: float = T_K, remove_com_every: int = 100) -> dict:  # fmt: skip
    """Particles of mass 7 and 145 amu in the corrugated potential under the bridge's chain at 293.15 K.

    Returns frames every `every` steps: positions x, velocities v as written (after the closing O(½)), v_pre (the
    same before it), accelerations a (kJ/mol/nm/amu = nm/ps²), masses, and `trajectory`, the frames as a
    Trajectory of the two ion species."""
    masses = np.array([7.0] * n_cation + [145.0] * n_anion)
    n = len(masses)
    kt = c.BOLTZMANN_KJMOL_PER_K * T_K
    x = rng.uniform(0, 4 * period_nm, (n, 3))
    v = rng.normal(size=(n, 3)) * np.sqrt(c.BOLTZMANN_KJMOL_PER_K * start_temperature_K / masses)[:, None]
    v -= (masses[:, None] * v).sum(0) / masses.sum()
    chain = Chain(3 * n - 3, kt, tau_ps)
    a = corrugated_force(x, u0, period_nm) / masses[:, None]
    out = {k: [] for k in ("x", "v", "v_pre", "a")}

    def record(v_pre: np.ndarray) -> None:
        out["x"].append(x.copy())
        out["v"].append(v.copy())
        out["v_pre"].append(v_pre.copy())
        out["a"].append(a.copy())

    record(v)
    for step in range(steps):
        if remove_com_every and step % remove_com_every == 0:  # updateContextState: first in the step
            v -= (masses[:, None] * v).sum(0) / masses.sum()
        v *= chain.half_step(float((masses[:, None] * v * v).sum()), dt_ps)  # O(½)
        v += 0.5 * dt_ps * a  # B(½)
        x += dt_ps * v  # A(1)
        a = corrugated_force(x, u0, period_nm) / masses[:, None]  # F
        v += 0.5 * dt_ps * a  # B(½)
        v_pre = v.copy()
        v *= chain.half_step(float((masses[:, None] * v * v).sum()), dt_ps)  # O(½)
        if (step + 1) % every == 0:
            record(v_pre)
    res = {k: np.array(val) for k, val in out.items()}
    res["masses"] = masses
    doc = {
        "molecule_types": {
            "Li": {"formal_charge_e": 1, "atoms": [{"name": "X", "element": "Li", "mass_amu": 7.0,
                                                    "charge_e": 1.0}], "bonds": []},
            "PF6": {"formal_charge_e": -1, "atoms": [{"name": "X", "element": "F", "mass_amu": 145.0,
                                                      "charge_e": -1.0}], "bonds": []},
        },
        "components": [{"molecule_type": "Li", "count": n_cation}, {"molecule_type": "PF6", "count": n_anion}],
    }  # fmt: skip
    frames = len(res["x"])
    box = 4 * period_nm * 10
    res["trajectory"] = Trajectory(system_from_json(doc), np.arange(frames) * every,
                                   np.arange(frames) * every * dt_ps, res["x"],
                                   np.tile(np.eye(3) * box, (frames, 1, 1)), {},
                                   velocities_nm_per_ps=res["v"])  # fmt: skip
    return res


# --- the calibration run (README section 10, part D) ----------------------------------------------------------

# The real design: 1 ns analysed, frames every 10 fs, five blocks, the window 5–10 ps, lags to 10 ps.
DESIGN = {"frames": 100001, "every": 10, "plateau_ps": (5.0, 10.0), "max_lag_ps": 10.0}
KT_KJMOL = c.BOLTZMANN_KJMOL_PER_K * T_K


def model(osc_width_ps: float, slow_width_ps: float = 0.6) -> tuple[dict, dict]:
    """The two species currents, matched to the 1 ns run where it can be read off (README section 9 and
    `result/sc2_a15_long.json`), the rest a scan:
    - C(0) per component: 47 ions × k_B T / m, m = 6.94 and 144.96 amu (standard atomic weights of Li and P + 6 F);
      the distinct parts of the real currents are left out.
    - Plateaus: L₊₊ 13.0 and L₋₋ 13.4 × 10³⁶ (J m s)⁻¹.
    - First lobes: the running integrals reach about 2.0 × 10³⁸ (L₊₊) and 2.5 × 10³⁸ (L₋₋) by 0.1–0.25 ps and come
      down to the plateau within 2–3 ps; the lobe widths 0.1 ps (cation), from C(0) (anion), and the negative
      lobe's `slow_width_ps` are chosen to give that shape.
    - Cage oscillation of the cation: a band at 12 THz (400 cm⁻¹, the order-of-magnitude estimate of README
      section 4) of width `osc_width_ps` (a scan)."""
    per = 3 * l_per_integral()  # 1/(J m s) per nm²/ps of the per-component integral
    k = math.sqrt(math.pi / 2)
    c_cat, c_an = 47 * KT_KJMOL / 6.94, 47 * KT_KJMOL / 144.96
    cation = {"c0": c_cat,
              "lobe": {"c_fast": 2.0e38 / per / (0.1 * k), "fast_width_ps": 0.1, "plateau": 13.0e36 / per,
                       "slow_width_ps": slow_width_ps},
              "rattle": {"nu0_thz": 12.0, "osc_width_ps": osc_width_ps}}  # fmt: skip
    anion = {"c0": c_an,
             "lobe": {"c_fast": c_an, "fast_width_ps": 2.5e38 / per / (c_an * k), "plateau": 13.4e36 / per,
                      "slow_width_ps": slow_width_ps}}  # fmt: skip
    return cation, anion


def one_replica(args: tuple[int, float, float]) -> dict:
    seed, osc_width_ps, slow_width_ps = args
    an = _analyze()
    cation, anion = model(osc_width_ps, slow_width_ps)
    rng = np.random.default_rng(seed)
    traj, exact = caged_trajectory(rng, frames=DESIGN["frames"], every=DESIGN["every"], cation=cation, anion=anion)
    res = {"seed": seed, "exact": exact}
    for nb in (5, 20):
        g = an.gap_terms(traj, T_K, "Li", "PF6", plateau_ps=DESIGN["plateau_ps"], max_lag_ps=DESIGN["max_lag_ps"],
                         n_blocks=nb)  # fmt: skip
        res[str(nb)] = {
            name: {k: {"mean": t["mean"], "sem": t["sem"], "blocks": t["blocks"]} for k, t in terms.items()}
            for name, terms in g["terms"].items()
            if name in ("L_pp", "L_mm")
        }
    # stride study on the frames: Green–Kubo window means at 10, 20 and 40 fs, all blocks pooled
    gk_stride = {}
    from ucmd_analysis.green_kubo import running_integral, species_current

    j = species_current(traj, traj.system.species["Li"])
    pre = l_per_integral()
    for stride in (1, 2, 4):
        dt = DESIGN["every"] * H_FINE_PS * stride
        n_lag = round(DESIGN["max_lag_ps"] / dt) + 1
        lags = np.arange(n_lag) * dt
        inside = (lags >= 5.0 - 1e-9) & (lags <= 10.0 + 1e-9)
        size = len(traj) // 5
        vals = [pre * running_integral(j[k * size:(k + 1) * size][::stride], j[k * size:(k + 1) * size][::stride],
                                       dt, n_lag)[inside].mean() for k in range(5)]  # fmt: skip
        gk_stride[str(stride * DESIGN["every"])] = float(np.mean(vals))
    res["gk_stride_L_pp"] = gk_stride
    return res


def t4_two_sided(t: float) -> float:
    """P(|T| > t) for Student's t with 4 degrees of freedom (closed form)."""
    x = t * t / (4 + t * t)
    # 1 − I_x(1/2, 2), I the regularised incomplete beta: for ν = 4, P(|T|>t) = 1 − (3/2)√x (1 − x/3)
    return float(1 - 1.5 * math.sqrt(x) * (1 - x / 3))


def summarise(reps: list[dict]) -> dict:
    out: dict = {"replicas": len(reps)}
    for name in ("L_pp", "L_mm"):
        exact = float(np.mean([r["exact"][name] for r in reps]))
        row: dict = {"exact": exact}
        for nb in ("5", "20"):
            t = np.array([r[nb][name]["total"]["mean"] / r[nb][name]["total"]["sem"] for r in reps])
            # per replica: the block spread of GK − Einstein against that of GK itself. The 1 ns run's L++ value is
            # 0.24 (0.36 / 1.49); the threshold 0.22 below came from 5.6 % of Einstein's L over 25.7 % of GK's
            # (README section 10 D). It is kept so that this code reproduces result/synthetic_gap.json.
            ratio = np.array([np.std(r[nb][name]["total"]["blocks"], ddof=1) / np.std(r[nb][name]["gk"]["blocks"],
                                                                                        ddof=1) for r in reps])
            terms = {k: np.array([r[nb][name][k]["mean"] for r in reps]) for k in
                     ("gk", "einstein", "kernel", "edge", "consistency", "total")}  # fmt: skip
            blocks = {k: np.concatenate([r[nb][name][k]["blocks"] for r in reps]) for k in
                      ("gk", "kernel", "edge", "consistency", "total")}  # fmt: skip
            row[nb] = {
                "bias_rel": {k: [float(v.mean() / exact), float(v.std(ddof=1) / np.sqrt(len(v)) / exact)]
                             for k, v in terms.items()},
                "block_std_rel": {k: float(v.std(ddof=1) / exact) for k, v in blocks.items()},
                "share_of_total_variance": {k: float(np.var(blocks[k]) / np.var(blocks["total"]))
                                            for k in ("kernel", "edge", "consistency")},
                "corr_kernel_total": float(np.corrcoef(blocks["kernel"], blocks["total"])[0, 1]),
                "fraction_abs_t_above": {str(x): float(np.mean(np.abs(t) > x)) for x in (2.0, 3.0, 3.7)},
                "max_abs_t": float(np.abs(t).max()),
                "spread_ratio_total_over_gk": {"median": float(np.median(ratio)),
                                               "fraction_at_or_below_0.22": float(np.mean(ratio <= 0.22))},
            }
        out[name] = row
    out["t4_two_sided"] = {str(x): t4_two_sided(x) for x in (2.0, 3.0, 3.7)}
    out["gk_stride_L_pp_rel"] = {
        k: float(np.mean([r["gk_stride_L_pp"][k] for r in reps]) / out["L_pp"]["exact"]) for k in ("10", "20", "40")
    }
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--replicas", type=int, default=200)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--osc-width-ps", type=float, default=0.037)
    ap.add_argument("--slow-width-ps", type=float, nargs="+", default=[0.6, 1.0])
    ap.add_argument("--seed", type=int, default=20261224)
    args = ap.parse_args(argv)
    result: dict = {"design": {k: list(v) if isinstance(v, tuple) else v for k, v in DESIGN.items()}, "models": {}}
    with ProcessPoolExecutor(args.workers) as pool:
        for k, slow in enumerate(args.slow_width_ps):
            seeds = [(args.seed + 100000 * k + i, args.osc_width_ps, slow) for i in range(args.replicas)]
            reps = list(pool.map(one_replica, seeds))
            cation, anion = model(args.osc_width_ps, slow)
            key = f"osc_{args.osc_width_ps}ps_slow_{slow}ps"
            result["models"][key] = {"cation": cation, "anion": anion, **summarise(reps)}
            print(key, json.dumps(result["models"][key]["L_pp"]["5"]), flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
