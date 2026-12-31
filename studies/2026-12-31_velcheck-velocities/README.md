# 2026-12-31 — Do the molecules move as fast as they should? (velocity check)

Written by Claude (agent "velocities"), for the author to check. The author's question (2026-12-31): do the M1 results
come from a systematic program error such as underestimated velocities? Sections 1 and 2 were committed before any velocity was
analysed here. One thing was known before: the coordinator's pilot (one run each at 25, 45, -20 °C) had centre-of-mass speeds of
0.986 to 1.010 of the expected value.

## 1. What is expected, and where it comes from

**Speeds.** Classical equipartition: ⟨M V²⟩ = 3 k T (1 − M/M_tot) for a molecule of mass M (the bracket: the box as a whole does not
move), each component Gaussian. M comes from IUPAC atomic masses and the formula, not from our files.
Nothing else enters: not the force field, the charge, the density or the pressure.

**Which temperature, at 1 fs (ADR 0020).** Velocity Verlet does not sample the exact Hamiltonian but one shifted by O(Δt²). A mode of
frequency ω that sits at T* shows the kinetic temperature T*(1 − ω²Δt²/6) with the stored (on-step) velocities, and T*(1 + ω²Δt²/12) with
half-step velocities (plain-OpenMM cross-check runs). The thermostat target was lowered so that T* is the wanted temperature T₀.
`expect.py` turns this into numbers from the stored **forces** of the `dthalf` runs, D = Δt²⟨ΣF²/m⟩/(4 n k), T_on = T₀ − (2/3) D:

| kind of motion, 25 °C (T₀ = 298.15 K) | (2/3) D | expected T_on |
|---|---|---|
| molecule centres, all species with a rotation | 0.01 K | 298.14 K |
| Li⁺ (rattles in its shell) | 0.28 K | 297.87 K |
| rotation, all species | 0.01–0.02 K | 298.13 K |
| internal: EC / DMC / EMC / VC / PF₆⁻ | 4.1 / 4.4 / 4.7 / 4.0 / 0.9 K | 294.1 / 293.7 / 293.4 / 294.1 / 297.3 K |
| H / C / O / F / P | 6.2 / 2.1 / 0.7 / 0.5 / 1.7 K | 292.0 / 296.1 / 297.4 / 297.7 / 296.4 K |
| all atoms (what the log shows) | 3.53 K | 294.6 K = the target in run.toml |

All temperatures: `expected_dT.json`. So H atoms *must* look about 6 K too cold; that is the time step, not an error.

**Time axis.** Displacement = ∫v dt. The files give v in nm/ps, x in nm and the time in ps, so the slope of Δx against ∫v dt must be 1,
and the mean squared displacement of the centres must start as (3kT/M) t². In a run with coarse frames the exact relation is
d/dτ MSD(τ) = 2 ⟨Δx(τ)·v(0)⟩.

**Pressure.** Kinetic part ⟨ΣMV²⟩/(3V) = (N_mol − 1) kT/V. NVT runs sit at the mean NPT volume with T* = T₀, so their mean pressure should be
1 bar, within the error that the volume error makes.

## 2. What counts as a finding (fixed before the analysis)

- **Speeds:** a species, or all together, off by more than 4 standard errors **and** more than 0.5 K (the tolerance of ADR 0020), or a chi-square
  over all runs and species with p < 0.001. Shape: p < 0.001 against the Gaussian of the expected width.
- **Rotation, internal, elements:** more than 1 K from the table (ADR 0020 leaves scatter of that size open).
- **Time axis:** slope off 1 by more than 4 standard errors and more than 0.5 %.
- **Pressure:** kinetic part as for speeds; the virial recomputed by an independent route differs from the recorded value by more than the
  noise of the method.
- **Size that would matter:** to make M1's viscosity 2.3 times too high through a wrong temperature alone, the liquid would have to be
  about 19 to 28 K too cold (Arrhenius with 30 to 20 kJ/mol), i.e. molecules 3.3 to 4.8 % too slow. A wrong time axis would have to be
  wrong by a factor of about 2.
