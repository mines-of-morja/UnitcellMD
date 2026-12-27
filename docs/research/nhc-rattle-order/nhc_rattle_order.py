"""Toy port of the engine's constrained velocity-Verlet splitting with an O(½) thermostat.

Question (docs/design/E2.5.md §7): does the order O(½) B(½) A S F B(½) O(½) R of E2.5 §2, in which
the thermostat reads the kinetic energy before R, hold the displayed temperature low by
⟨K_n⟩/(N_f k_B) ≈ ΔT_c/2, and does the order ... B(½) R O(½) remove that?

Model (test values, no physical claim): N rigid triatomics shaped like rigid water (masses 16, 1, 1
amu; bonds 0.1 nm at the tetrahedral angle), three distance constraints each, every atom tied to
its own fixed site by U = κ|Δ|²/2 + η|Δ|⁴/4. The H sites lie δ outside the bond ends, so the
constraints carry a mean tension, as the O–H bonds of liquid water do from hydrogen bonds.
Molecules do not interact; one thermostat acts on all of them.

Ported from ucmd-engine origin/main: dynamics.rs `step_with` (non-middle branch),
thermostat.rs `NoseHooverChain::apply` and `Csvr::apply`. SHAKE and RATTLE are solved exactly
per molecule (Newton / one linear solve), the converged limit of the engine's Gauss–Seidel.

Usage: nhc_rattle_order.py run OUT.json
Units: nm, ps, amu, kJ/mol, K.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time

import numpy as np

# k_B N_A from the exact SI values of CODATA 2018, in kJ/(mol K)
BOLTZMANN_KJMOL_K = 1.380649e-23 * 6.02214076e23 / 1000.0

MASSES = np.array([16.0, 1.0, 1.0])
PAIRS = ((0, 1), (0, 2), (1, 2))
_ANGLE = math.acos(-1.0 / 3.0)
LENGTHS = np.array([0.1, 0.1, 2.0 * 0.1 * math.sin(0.5 * _ANGLE)])
# S[a, c] = +1 if atom a is the first atom of constraint c, −1 if the second
S = np.zeros((3, 3))
for _c, (_i, _j) in enumerate(PAIRS):
    S[_i, _c], S[_j, _c] = 1.0, -1.0
# W[c, c'] = S[i_c, c']/m_i − S[j_c, c']/m_j: how λ_c' r_c' changes the relative motion of c
W = np.array([[S[i, cc] / MASSES[i] - S[j, cc] / MASSES[j] for cc in range(3)] for i, j in PAIRS])


def bond_vectors(x: np.ndarray) -> np.ndarray:
    """r_c = x_i − x_j per molecule and constraint, shape (N, 3, 3)."""
    return np.stack([x[:, i] - x[:, j] for i, j in PAIRS], axis=1)


def _apply(lam: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Σ_c S[a, c] λ_c r_c per atom (a force-like vector)."""
    return S @ (lam[..., None] * r)


def kinetic(v: np.ndarray) -> float:
    return 0.5 * float((MASSES[None, :, None] * v * v).sum())


def shake(model: Model, x_new: np.ndarray, x_old: np.ndarray, tol: float = 1e-13):
    """Positions onto the constraints, corrections along the old bond vectors (engine SHAKE).
    Returns the corrected positions and the displacement."""
    r_old = bond_vectors(x_old)
    r_u = bond_vectors(x_new)
    lam = np.zeros((x_new.shape[0], 3))
    for _ in range(50):
        r = r_u + W @ (lam[..., None] * r_old)
        f = (r * r).sum(-1) - LENGTHS**2
        if np.abs(f / LENGTHS**2).max() < tol:
            break
        gram = r @ r_old.transpose(0, 2, 1)
        jac = 2.0 * W[None] * gram
        lam -= np.linalg.solve(jac, f[..., None])[..., 0]
    else:
        raise RuntimeError("SHAKE did not converge")
    dx = _apply(lam, r_old) / MASSES[None, :, None]
    return x_new + dx, dx


def rattle(x: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Velocities onto the constraint tangent space: the mass-weighted orthogonal projection."""
    r = bond_vectors(x)
    a = W[None] * (r @ r.transpose(0, 2, 1))
    b = -(r * bond_vectors(v)).sum(-1)
    mu = np.linalg.solve(a, b[..., None])[..., 0]
    return v + _apply(mu, r) / MASSES[None, :, None]


def constraint_forces(x: np.ndarray, v: np.ndarray, f: np.ndarray) -> np.ndarray:
    """Exact constraint forces g (kJ/mol/nm) per atom: |v_c|² + r_c·(a_i − a_j) = 0 with
    a = (F + g)/m, as `Constraints::constraint_forces` of the engine."""
    r = bond_vectors(x)
    vc = bond_vectors(v)
    ac = bond_vectors(f / MASSES[None, :, None])
    a = W[None] * (r @ r.transpose(0, 2, 1))
    b = -(vc * vc).sum(-1) - (r * ac).sum(-1)
    lam = np.linalg.solve(a, b[..., None])[..., 0]
    return _apply(lam, r)


class Model:
    """Tethered rigid triatomics. dof = 6 per molecule (no momentum conservation, no COM term)."""

    def __init__(self, x0, sites, kappa, eta):
        self.x0, self.sites, self.kappa, self.eta = x0, sites, kappa, eta
        self.dof = 6.0 * x0.shape[0]

    @classmethod
    def tethered(cls, n_mol, rng, delta=0.02, kappa=3.0e4, eta=1.0e7):
        half = 0.5 * _ANGLE
        body = np.array([[0.0, 0.0, 0.0],
                         [0.1 * math.sin(half), 0.0, 0.1 * math.cos(half)],
                         [-0.1 * math.sin(half), 0.0, 0.1 * math.cos(half)]])  # fmt: skip
        body -= (MASSES[:, None] * body).sum(0) / MASSES.sum()
        out = body.copy()
        out[1:] += delta * (body[1:] - body[0]) / 0.1  # H sites δ beyond the bond ends
        # The O site balances the pull of the two H sites, so that the start geometry is a
        # stationary point (no net force, and by symmetry no torque): κa + ηa³ = |F_H1 + F_H2|.
        pull = (kappa + eta * delta**2) * delta * (body[1:] - body[0]).sum(0) / 0.1
        a = float(np.max(np.roots([eta, 0.0, kappa, -np.linalg.norm(pull)]).real))
        out[0] -= a * pull / np.linalg.norm(pull)
        q, _ = np.linalg.qr(rng.standard_normal((n_mol, 3, 3)))
        x0 = body @ q.transpose(0, 2, 1)
        sites = out @ q.transpose(0, 2, 1)
        return cls(x0, sites, kappa, eta)

    def forces(self, x):
        d = x - self.sites
        d2 = (d * d).sum(-1, keepdims=True)
        f = -(self.kappa + self.eta * d2) * d
        u = float((0.5 * self.kappa * d2 + 0.25 * self.eta * d2 * d2).sum())
        return f, u


def _masses_flat(n_mol):
    return np.tile(MASSES, n_mol)


def _k(v, m):
    return 0.5 * float((m[:, None] * v.reshape(-1, 3) ** 2).sum())


class NoseHooverChain:
    """thermostat.rs NoseHooverChain::apply, line by line."""

    def __init__(self, temperature_k, tau_ps, chain_length):
        self.t, self.tau = temperature_k, tau_ps
        self.xi = [0.0] * chain_length
        self.v = [0.0] * chain_length

    def _q(self, dof):
        kt = BOLTZMANN_KJMOL_K * self.t
        return dof * kt * self.tau**2, kt * self.tau**2

    def apply(self, velocities, masses, dof, dt):
        kt = BOLTZMANN_KJMOL_K * self.t
        q1, qj = self._q(dof)
        q = [q1] + [qj] * (len(self.v) - 1)
        m, v, xi = len(self.v), self.v, self.xi
        twice_k = 2.0 * _k(velocities, masses)
        k_start = 0.5 * twice_k

        def force(j):
            if j == 0:
                return (twice_k - dof * kt) / q1
            return (q[j - 1] * v[j - 1] ** 2 - kt) / q[j]

        w = 1.0 / (4.0 - 4.0 ** (1.0 / 3.0))
        scale = 1.0
        for wk in (w, w, 1.0 - 4.0 * w, w, w):
            tt = wk * dt
            v[m - 1] += 0.5 * tt * force(m - 1)
            for j in range(m - 2, -1, -1):
                s = math.exp(-0.25 * tt * v[j + 1])
                v[j] *= s
                v[j] += 0.5 * tt * force(j)
                v[j] *= s
            s = math.exp(-tt * v[0])
            scale *= s
            twice_k *= s * s
            for j in range(m):
                xi[j] += tt * v[j]
            for j in range(m - 1):
                s = math.exp(-0.25 * tt * v[j + 1])
                v[j] *= s
                v[j] += 0.5 * tt * force(j)
                v[j] *= s
            v[m - 1] += 0.5 * tt * force(m - 1)
        velocities *= scale
        return 0.5 * twice_k - k_start

    def bath_energy(self, dof):
        kt = BOLTZMANN_KJMOL_K * self.t
        q1, qj = self._q(dof)
        kin = 0.5 * q1 * self.v[0] ** 2 + sum(0.5 * qj * x * x for x in self.v[1:])
        return kin + dof * kt * self.xi[0] + kt * sum(self.xi[1:])


class Csvr:
    """thermostat.rs Csvr::apply (Bussi, Donadio, Parrinello 2007)."""

    def __init__(self, temperature_k, tau_ps, rng):
        self.t, self.tau, self.rng = temperature_k, tau_ps, rng

    def apply(self, velocities, masses, dof, dt):
        k = _k(velocities, masses)
        target = 0.5 * dof * BOLTZMANN_KJMOL_K * self.t
        c = math.exp(-dt / self.tau)
        r1 = self.rng.standard_normal()
        rest = self.rng.chisquare(dof - 1.0) if dof > 1.0 else 0.0
        new_k = (k + (1.0 - c) * (target * (r1 * r1 + rest) / dof - k)
                 + 2.0 * r1 * math.sqrt(c * (1.0 - c) * k * target / dof))  # fmt: skip
        new_k = max(new_k, 0.0)
        velocities *= math.sqrt(new_k / k)
        return new_k - k

    def bath_energy(self, dof):
        return None


class Simulation:
    """O(½) B(½) A S F B(½), then 'current' = O(½) R (E2.5 §2) or 'r-first' = R O(½)."""

    def __init__(self, model, thermostat, dt, order, seed):
        assert order in ("current", "r-first")
        self.model, self.thermostat, self.dt, self.order = model, thermostat, dt, order
        self.m = _masses_flat(model.x0.shape[0])
        rng = np.random.default_rng(seed)
        sigma = np.sqrt(BOLTZMANN_KJMOL_K * 298.15 / MASSES)[None, :, None]
        self.x = model.x0.copy()
        self.v = rattle(self.x, sigma * rng.standard_normal(self.x.shape))
        self.f, self.u = model.forces(self.x)
        self.work = 0.0
        self.k_n = 0.0  # K of the normal part of the velocities before the second O(½)

    def kinetic(self):
        return kinetic(self.v)

    def step(self):
        dt, mm, dof = self.dt, MASSES[None, :, None], self.model.dof
        v = self.v.copy()
        self.work += self.thermostat.apply(v, self.m, dof, 0.5 * dt)
        v += 0.5 * dt * self.f / mm
        x, dx = shake(self.model, self.x + dt * v, self.x)
        v += dx / dt
        f, u = self.model.forces(x)
        v += 0.5 * dt * f / mm
        vt = rattle(x, v)
        self.k_n = kinetic(v) - kinetic(vt)
        if self.order == "current":
            self.work += self.thermostat.apply(v, self.m, dof, 0.5 * dt)
            v = rattle(x, v)
        else:
            v = vt
            self.work += self.thermostat.apply(v, self.m, dof, 0.5 * dt)
        self.x, self.v, self.f, self.u = x, v, f, u


def _blocks(series, n=10):
    a = np.asarray(series, dtype=float)
    a = a[: a.size - a.size % n].reshape(n, -1).mean(1)
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(n))


def run_arm(kind, order, dt_fs, *, n_mol=512, t0=298.15, tau=0.1, equil_ps=1.0, prod_ps=10.0,
            seed=20261227, every=10):  # fmt: skip
    model = Model.tethered(n_mol, np.random.default_rng(seed))
    dt = dt_fs * 1e-3
    thermo = (NoseHooverChain(t0, tau, 3) if kind == "nhc"
              else Csvr(t0, tau, np.random.default_rng(seed + 1)))  # fmt: skip
    sim = Simulation(model, thermo, dt, order, seed + 2)
    nk = model.dof * BOLTZMANN_KJMOL_K
    m_mol = MASSES.sum()
    n_eq, n_prod = round(equil_ps / dt), round(prod_ps / dt)
    t_on, t_com, resid, kn_t, h, dtc = [], [], [], [], [], []
    for s in range(n_eq + n_prod):
        sim.step()
        if s < n_eq:
            continue
        k = sim.kinetic()
        vcom = (MASSES[None, :, None] * sim.v).sum(1) / m_mol
        t_on.append(2.0 * k / nk)
        t_com.append(m_mol * float((vcom * vcom).sum()) / (3 * n_mol * BOLTZMANN_KJMOL_K))
        kn_t.append(sim.k_n / nk)  # the predicted deficit of this step, K
        resid.append(t_on[-1] - (t0 - kn_t[-1]))
        bath = thermo.bath_energy(model.dof)
        h.append(k + sim.u + (bath if bath is not None else -sim.work))
        if s % every == 0:
            g = constraint_forces(sim.x, sim.v, sim.f)
            dtc.append(dt**2 / 4.0 * float((g * g / MASSES[None, :, None]).sum()) / nk)
    time_ps = np.arange(len(h)) * dt
    slope = np.polyfit(time_ps, np.array(h), 1)[0]  # kJ/mol/ps
    t_on_m = _blocks(t_on)
    return {
        "thermostat": kind, "order": order, "dt_fs": dt_fs, "n_mol": n_mol, "dof": model.dof,
        "T0_K": t0, "tau_ps": tau, "equil_ps": equil_ps, "prod_ps": prod_ps,
        "T_on_K": t_on_m,
        "T_on_minus_T0_K": [t_on_m[0] - t0, t_on_m[1]],
        "T_com_K": _blocks(t_com),
        "T_com_minus_T_on_K": _blocks(np.array(t_com) - np.array(t_on)),
        "Kn_over_Nf_k_K": _blocks(kn_t),
        "dT_c_exact_K": _blocks(dtc),
        "T_on_minus_prediction_K": _blocks(resid),
        "conserved_drift_K_per_ns": 2.0 * slope * 1e3 / nk,
    }  # fmt: skip


ARMS = [(k, o, d) for k in ("nhc", "csvr") for d in (2.0, 1.0) for o in ("current", "r-first")]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("out")
    args = p.parse_args(argv)
    results = []
    for kind, order, dt_fs in ARMS:
        t_start = time.time()
        res = run_arm(kind, order, dt_fs)
        res["wall_s"] = round(time.time() - t_start, 1)
        results.append(res)
        print(f"{kind:5s} {order:8s} {dt_fs} fs: T_on−T0 {res['T_on_minus_T0_K'][0]:+.3f} "
              f"± {res['T_on_minus_T0_K'][1]:.3f}  ⟨K_n⟩/(N_f k) {res['Kn_over_Nf_k_K'][0]:.3f}  "
              f"ΔT_c/2 {0.5 * res['dT_c_exact_K'][0]:.3f}  resid {res['T_on_minus_prediction_K'][0]:+.3f} "
              f"± {res['T_on_minus_prediction_K'][1]:.3f}  T_com−T_on {res['T_com_minus_T_on_K'][0]:+.3f} "
              f"± {res['T_com_minus_T_on_K'][1]:.3f}  drift {res['conserved_drift_K_per_ns']:+.2f} K/ns  "
              f"({res['wall_s']} s)", flush=True)  # fmt: skip
    meta = {
        "script": "docs/research/nhc-rattle-order/nhc_rattle_order.py",
        "numpy": np.__version__,
        "python": sys.version.split()[0],
        "ported_from": "ucmd-engine origin/main 6e87668: dynamics.rs step_with, thermostat.rs",
    }
    with open(args.out, "w") as fh:
        json.dump({"meta": meta, "arms": results}, fh, indent=1)


if __name__ == "__main__":
    main()
