"""Monte Carlo barostat with cold Drude oscillators: which particles may a volume move scale?

A polarizable ideal gas: N atoms, each a core and a Drude particle on the OPLS&Pol spring
(k = 2 K_D = 418 400 kJ mol^-1 nm^-2, spec/units.md §5), no interaction between atoms.
The atoms run at T, the Drude relative motion at T_D (DrudeNoseHooverIntegrator), and OpenMM's
MonteCarloBarostat sets the volume at pressure P. The exact answer for the atoms is the ideal gas,
<V> = (N + 1) k_B T / P (the MC acceptance carries N ln V', so the +1 is exact).

- rigid=True  (default): every core-Drude pair is one molecule; the core-Drude vector is not scaled.
- rigid=False (OpenMM >= 8.6): every particle is scaled, the core-Drude vector included, and the
  acceptance counts 2N particles at temperature T although N of those degrees of freedom are at T_D.

Prediction (README.md of this folder, §2): with n scaled units in the acceptance and the spring
energy U_s of the scaled core-Drude vectors (U_s -> mu^2 U_s under a move by mu = (V'/V)^(1/3)),

    <V> = [(n + 1) k_B T - (2/3) <U_s>] / P.

rigid=True: n = N, U_s does not enter: the ideal gas. rigid=False: n = 2N; the ideal gas only if
<U_s> = (3/2) N k_B T, i.e. only if the Drude oscillators are at the barostat's temperature.

Run (CPU, seconds): tools/oracle/.venv/bin/python -I mc_jacobian.py [out.json]
"""

import json
import math
import random
import sys

import openmm as mm
from openmm import unit as u

N = 64  # atoms
T = 300.0  # K
P_BAR = 1000.0  # bar, keeps the ideal-gas box small (about 4 nm^3)
K_SPRING = 418_400.0  # kJ mol^-1 nm^-2, OPLS&Pol K_D = 500 kcal mol^-1 A^-2, k = 2 K_D
Q_DRUDE = -1.0  # e; with no interaction between atoms only k = k_e q^2 / alpha matters
COULOMB = 138.93545764438196  # kJ mol^-1 nm e^-2, spec/units.md §2
ALPHA = COULOMB * Q_DRUDE**2 / K_SPRING  # nm^3
M_ATOM, M_DRUDE = 12.011, 0.4  # amu
KB = 0.00831446261815324  # kJ mol^-1 K^-1
BAR = 16.605390671738466  # bar per kJ mol^-1 nm^-3


def run(rigid: bool, t_drude: float, steps: int, seed: int) -> dict:
    system = mm.System()
    box = (N * KB * T / (P_BAR / BAR)) ** (1 / 3)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box, 0, 0), mm.Vec3(0, box, 0), mm.Vec3(0, 0, box))
    drude = mm.DrudeForce()
    for _ in range(N):
        c = system.addParticle(M_ATOM - M_DRUDE)
        d = system.addParticle(M_DRUDE)
        drude.addParticle(d, c, -1, -1, -1, Q_DRUDE, ALPHA, 1.0, 1.0)
    system.addForce(drude)
    # a periodic force with zero energy, so that the system is periodic (ideal gas)
    zero = mm.CustomNonbondedForce("0")
    zero.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    zero.setCutoffDistance(0.4)
    for _ in range(2 * N):
        zero.addParticle([])
    system.addForce(zero)
    baro = mm.MonteCarloBarostat(P_BAR * u.bar, T * u.kelvin, 1)
    baro.setScaleMoleculesAsRigid(rigid)
    baro.setRandomNumberSeed(seed)
    system.addForce(baro)
    system.addForce(mm.CMMotionRemover())
    integ = mm.DrudeNoseHooverIntegrator(
        T * u.kelvin,
        0.1 / u.picosecond,
        t_drude * u.kelvin,
        0.02 / u.picosecond,
        0.0005 * u.picoseconds,
    )
    integ.setMaxDrudeDistance(0.0)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("Reference"))

    rng = random.Random(seed)
    pos = []
    for _ in range(N):
        r = mm.Vec3(rng.random() * box, rng.random() * box, rng.random() * box)
        pos += [r, r + mm.Vec3(0.001, 0, 0)]
    ctx.setPositions(pos)
    ctx.setVelocitiesToTemperature(T * u.kelvin, seed)
    integ.step(steps // 5)  # equilibration
    vols, ud = [], []
    for _ in range(steps // 10):
        integ.step(10)
        st = ctx.getState(getEnergy=True)
        vols.append(st.getPeriodicBoxVolume().value_in_unit(u.nanometer**3))
        ud.append(st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
    n = len(vols)
    mean = sum(vols) / n
    # block error over 10 blocks
    b = n // 10
    blocks = [sum(vols[i * b : (i + 1) * b]) / b for i in range(10)]
    bm = sum(blocks) / 10
    err = math.sqrt(sum((x - bm) ** 2 for x in blocks) / 90)
    v_ideal = (N + 1) * KB * T / (P_BAR / BAR)
    return {
        "rigid": rigid,
        "T_drude_K": t_drude,
        "steps": steps,
        "V_mean_nm3": mean,
        "V_block_err_nm3": err,
        "V_over_ideal": mean / v_ideal,
        "spring_energy_per_drude_over_kTd": sum(ud) / n / N / (KB * t_drude),
        # <V> = [(n + 1) kT - (2/3) <U_s>] / P with the measured <U_s> (rigid: U_s does not enter)
        "predicted_V_over_ideal": 1.0
        if rigid
        else (2 * N + 1 - (2 / 3) * (sum(ud) / n) / (KB * T)) / (N + 1),
        # the same if the oscillators were at T_D in equipartition, <U_s> = (3/2) N k_B T_D
        "predicted_V_over_ideal_equipartition": 1.0
        if rigid
        else (2 * N + 1 - N * t_drude / T) / (N + 1),
    }


def main() -> None:
    steps = 100_000
    rows = [
        run(True, 1.0, steps, 11),
        run(False, 1.0, steps, 12),
        run(False, T, steps, 13),
    ]
    out = {
        "openmm": mm.__version__,
        "N_atoms": N,
        "T_K": T,
        "P_bar": P_BAR,
        "k_kjmol_nm2": K_SPRING,
        "V_ideal_nm3": (N + 1) * KB * T / (P_BAR / BAR),
        "rows": rows,
    }
    text = json.dumps(out, indent=1)
    print(text)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as f:
            f.write(text + "\n")


if __name__ == "__main__":
    main()
