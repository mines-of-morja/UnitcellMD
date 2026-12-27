"""What a configurational thermometer reads under velocity Verlet (ADR 0020, task RV-5).
NumPy only, no data, no random numbers, about a second:

    python3 docs/research/timestep/conf_thermometer.py

T_conf = <|grad_s U|^2> / <lap_s U> over a set s of coordinates (k_B = 1), as in
docs/research/water-pressure/tconf.py.

1. One harmonic mode. On-step points follow x_n = A cos(n phi), cos(phi) = 1 - w^2 dt^2/2, and
   v_n = (x_{n+1} - x_{n-1})/(2 dt) = -A sin(n phi) sin(phi)/dt, where
   sin^2(phi) = w^2 dt^2 (1 - w^2 dt^2/4). So m<v^2> = m w^2 <x^2> (1 - w^2 dt^2/4) on every orbit,
   hence in every mixture of orbits: T_conf = T_on/(1 - w^2 dt^2/4). The half-step velocity
   (x_{n+1} - x_n)/dt has the amplitude 2 A sin(phi/2)/dt = A w, so T_conf = T_half as well.
   Here w dt = 2 sin(pi/n): the orbit closes after n steps and the averages are exact.

2. Many modes: the thermometer reads the coordinates it is given. Shadow Hamiltonian sampled at T*
   (V-3 README, "Why", item 1), momenta integrated out, two integrations by parts; to O(dt^2):
     T_conf,s = T* [1 + (dt^2/12) sum_{i in s, all j} <U_ij^2>/m_j / sum_{i in s} <U_ii>].
   One mode: T* (1 + w^2 dt^2/12) = T* + dT_half/3 = T_half, as in 1. For molecule centres, d/dx_i
   shifts the whole molecule: the bonds inside it drop out of U_ij, and only the soft forces
   between molecules are left. Checked on a harmonic ring of two-atom molecules with a stiff bond.
   Its stationary covariance is exact at any dt: mode k has the shadow Hamiltonian
   c_k [p^2/2m + m w^2 (1 - w^2 dt^2/4) x^2/2], with c_k from the frequency phi_k/dt.

3. The same formula for one anharmonic coordinate, by quadrature over the O(dt^2) shadow
   Hamiltonian.

Parts 2 and 3 assume, as ADR 0020 does, that all modes share one T* of the shadow Hamiltonian.
"""

import numpy as np


def one_mode(n: int, m: float = 1.7, w: float = 2.3) -> tuple[float, float, float, float]:
    """w dt, T_on, T_half and T_conf of one closed orbit of n velocity Verlet steps."""
    dt = 2 * np.sin(np.pi / n) / w
    x, v = 0.8, 0.3
    on = half = xx = 0.0
    for _ in range(n):
        on, xx = on + m * v * v / n, xx + x * x / n
        v -= 0.5 * dt * w * w * x
        half += m * v * v / n
        x += dt * v
        v -= 0.5 * dt * w * w * x
    return w * dt, on, half, (m * w * w) ** 2 * xx / (m * w * w)


def ring(w_bond_dt: float, mols: int = 32) -> dict[str, float]:
    """Temperatures of the ring, in units of T*, and how well the covariance is stationary."""
    heavy, light, bond, soft, site = 12.0, 1.0, 40.0, 1.0, 0.1  # masses, springs
    dt = w_bond_dt / np.sqrt(bond * (1 / heavy + 1 / light))
    n = 2 * mols
    mass = np.tile([heavy, light], mols)
    k = np.zeros((n, n))
    for i in range(mols):
        h, li, nxt = 2 * i, 2 * i + 1, (2 * i + 2) % n
        for a, b, spring in ((h, li, bond), (h, nxt, soft), (li, nxt, soft)):
            k[a, a] += spring
            k[b, b] += spring
            k[a, b] -= spring
            k[b, a] -= spring
        k[h, h] += site
    w2, modes = np.linalg.eigh(k / np.sqrt(np.outer(mass, mass)))
    modes = modes / np.sqrt(mass)[:, None]  # x = modes q, unit mass
    a = w2 * dt**2 / 4
    c = 2 * np.arcsin(np.sqrt(a)) / dt / np.sqrt(w2 * (1 - a))
    xx = (modes / (c * w2 * (1 - a))) @ modes.T
    vv = (modes / c) @ modes.T
    kick = -0.5 * dt * k / mass[:, None]
    one = np.eye(n)
    half = np.block([[one, 0 * one], [kick, one]])
    step = half @ np.block([[one, dt * one], [0 * one, one]]) @ half
    cov = np.block([[xx, 0 * one], [0 * one, vv]])
    centre = np.kron(np.eye(mols), np.ones(2))  # sums over the atoms of a molecule

    def conf(s: np.ndarray) -> tuple[float, float]:
        """T_conf over the rows of s, and the formula of part 2."""
        sk = s @ k
        lap = np.trace(sk @ s.T)
        return np.trace(sk @ xx @ sk.T) / lap, 1 + dt**2 / 12 * (sk**2 / mass).sum() / lap

    t_on = (mass * np.diag(vv)).sum() / n
    centres, centres_formula = conf(centre)
    atoms, atoms_formula = conf(one)
    return {
        "stationary": np.abs(step @ cov @ step.T - cov).max() / np.abs(cov).max(),
        "T_on": t_on,
        "T_half": t_on + dt**2 / 4 * np.trace(k @ xx @ k / mass) / n,
        "T_com": np.trace(centre * mass @ vv @ (centre * mass).T) / (heavy + light) / mols,
        "T_conf, centres": centres,
        "  formula": centres_formula,
        "T_conf, all atoms": atoms,
        "   formula": atoms_formula,
    }


def anharmonic(dt: float, m: float = 1.0) -> tuple[float, float]:
    """T_conf - 1 of U = x^2/2 + x^4/4 at T* = 1 over the shadow Hamiltonian, and the formula."""
    x = np.linspace(-6, 6, 20001)
    u, u1, u2 = x**2 / 2 + x**4 / 4, x + x**3, 1 + 3 * x**2
    p = np.exp(-u + dt**2 / 24 * u1**2 / m) / np.sqrt(1 + dt**2 / 6 * u2 / m)
    p0 = np.exp(-u)
    return (p @ u1**2) / (p @ u2) - 1, dt**2 / 12 / m * (p0 @ u2**2) / (p0 @ u2)


def main() -> None:
    print("1. one harmonic mode: T_conf/T_on (expected 1/(1 - w^2 dt^2/4)) and T_conf/T_half")
    for n in (3, 4, 6, 10, 30, 100):
        wdt, on, half, conf = one_mode(n)
        want = 1 / (1 - wdt**2 / 4)
        print(f"   w dt = {wdt:.4f}: {conf / on:.12f} ({want:.12f}), {conf / half:.12f}")
        assert abs(conf / on / want - 1) < 1e-12 and abs(conf / half - 1) < 1e-12
    print("2. ring of molecules with a stiff bond, T* = 1")
    left = []
    for wdt in (0.6, 0.3, 0.15):
        r = ring(wdt)
        print(f"   w_bond dt = {wdt}: " + ", ".join(f"{k.strip()} {v:.6g}" for k, v in r.items()))
        assert r["stationary"] < 1e-12
        left.append(r["T_conf, all atoms"] - r["   formula"])
    print(f"   rest of the formula (all atoms) per halving of dt: / {left[0] / left[1]:.1f}, "
          f"/ {left[1] / left[2]:.1f} (16 for O(dt^4))")  # fmt: skip
    print("3. one anharmonic coordinate: T_conf - T* and the formula")
    for dt in (0.2, 0.1, 0.05):
        got, formula = anharmonic(dt)
        print(f"   dt = {dt}: {got:.4e}, {formula:.4e}, rest {got - formula:+.1e}")


if __name__ == "__main__":
    main()
