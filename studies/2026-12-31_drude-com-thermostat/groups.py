"""A Nosé–Hoover thermostat with one chain for the molecule centres and one for the motion inside the molecules (README §2).

Works on the velocities between steps of an OpenMM integrator. A Drude particle belongs to its core: the core–Drude relative
velocity is left alone (its own cold thermostat holds it). Units: nm, ps, amu, kJ/mol, K.
"""

from __future__ import annotations

import numpy as np

KB = 0.00831446261815324  # kJ mol⁻¹ K⁻¹
_W = 1.0 / (4.0 - 4.0 ** (1.0 / 3.0))
SUZUKI_YOSHIDA = (_W, _W, 1.0 - 4.0 * _W, _W, _W)


class Chain:
    """Nosé–Hoover chain for `dof` degrees of freedom; masses Q₁ = dof·kT·τ², Q_j = kT·τ², as the engine's."""

    def __init__(self, dof: int, temperature: float, tau: float, length: int = 3):
        self.dof, self.kt = dof, KB * temperature
        self.q = np.array([dof * self.kt * tau**2] + [self.kt * tau**2] * (length - 1))
        self.xi, self.v = np.zeros(length), np.zeros(length)

    def _kick(self, j: int, kinetic: float, h: float) -> None:
        """Half a substep of the chain velocity j: drag of the next one, force, drag."""
        gain = 2.0 * kinetic - self.dof * self.kt if j == 0 else self.q[j - 1] * self.v[j - 1] ** 2 - self.kt
        drag = np.exp(-0.25 * h * self.v[j + 1]) if j + 1 < len(self.q) else 1.0
        self.v[j] = (self.v[j] * drag + 0.5 * h * gain / self.q[j]) * drag

    def propagate(self, kinetic: float, dt: float) -> float:
        """Advance the chain by dt (Martyna et al. 1996) and return the factor for the group's velocities."""
        scale, n = 1.0, len(self.q)
        for w in SUZUKI_YOSHIDA:
            h = w * dt
            for j in reversed(range(n)):
                self._kick(j, kinetic * scale**2, h)
            scale *= np.exp(-h * self.v[0])
            self.xi += h * self.v
            for j in range(n):
                self._kick(j, kinetic * scale**2, h)
        return float(scale)

    def energy(self) -> float:
        """The chain's part of the conserved energy."""
        return float(0.5 * (self.q * self.v**2).sum() + self.kt * (self.dof * self.xi[0] + self.xi[1:].sum()))


class GroupThermostat:
    """`masses` of all particles; `owner[p]` the atom a particle belongs to (itself, or a Drude particle's core); `mol` per atom."""

    def __init__(self, masses, owner, mol, temperature: float, tau: float, com_removed: bool = True):
        self.m, self.owner, self.mol = np.asarray(masses, float), np.asarray(owner), np.asarray(mol)
        self.m_atom = np.bincount(self.owner, weights=self.m)
        self.m_mol = np.bincount(self.mol, weights=self.m_atom)
        n_atom, n_mol = len(self.m_atom), len(self.m_mol)
        self.centres = Chain(3 * n_mol - (3 if com_removed else 0), temperature, tau)
        self.internal = Chain(3 * n_atom - 3 * n_mol, temperature, tau)

    def split(self, v):
        """(velocity of each molecule's centre, of each atom in its molecule's frame), with kinetic energies of both."""
        va = np.stack([np.bincount(self.owner, weights=self.m * v[:, k]) for k in range(3)], axis=1) / self.m_atom[:, None]
        vm = np.stack([np.bincount(self.mol, weights=self.m_atom * va[:, k]) for k in range(3)], axis=1) / self.m_mol[:, None]
        vi = va - vm[self.mol]
        return vm, vi, 0.5 * float((self.m_mol[:, None] * vm**2).sum()), 0.5 * float((self.m_atom[:, None] * vi**2).sum())

    def apply(self, v, dt: float):
        """New particle velocities after both chains have acted for the time dt."""
        vm, vi, k_centres, k_internal = self.split(v)
        a, b = self.centres.propagate(k_centres, dt), self.internal.propagate(k_internal, dt)
        change = (a - 1.0) * vm[self.mol] + (b - 1.0) * vi  # per atom; the same for a core and its Drude particle
        return v + change[self.owner]

    def energy(self) -> float:
        return self.centres.energy() + self.internal.energy()

    def state(self) -> list:
        return [[c.xi.tolist(), c.v.tolist()] for c in (self.centres, self.internal)]

    def set_state(self, state: list) -> None:
        for c, (xi, v) in zip((self.centres, self.internal), state, strict=True):
            c.xi, c.v = np.array(xi), np.array(v)
