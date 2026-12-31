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

## 3. Method

| script | what it does |
|---|---|
| `expect.py` → `expected_dT.json` | expected temperatures from stored forces |
| `runs.tsv`, `run_all.sh`, `speeds.py`, `combine.py` → `speeds.json` | 77 runs of ucmd or plain OpenMM (45 of them the A1 control) and 4 special ones: temperature of the centres, the rotation, the internal motion and each element; distribution of the centre velocities in 40 bins against the *expected* width, nothing fitted |
| `dense.py` → `dense.json` | time axis at 2 fs, 25 °C |
| `timeaxis.py`, `timeaxis_table.py` → `timeaxis.json` | time axis of the production runs themselves |

All code is new and uses nothing of `ucmd-analysis`. Masses come from the formula and IUPAC values. A synthetic Maxwell sample on a real
configuration gave the drawn temperature in all three kinds of motion, and a rigid rotation went to "rotation" only.

## 4. Result: speeds

**The molecules move exactly as fast as temperature and mass demand.** No finding by the rules of section 2.

| | measured − expected temperature, all 77 runs (K at 25 °C) | speed, measured/expected |
|---|---|---|
| Li⁺ | +0.04 ± 0.10 | 1.0001(2) |
| PF₆⁻ | −0.23 ± 0.10 | 0.9996(2) |
| EC | −0.07 ± 0.05 | 0.9999(1) |
| DMC | −0.01 ± 0.05 | 1.0000(1) |
| EMC | −0.12 ± 0.06 | 0.9998(1) |
| VC | 0.0 ± 0.2 | 1.0000(4) |
| **all centres** | **−0.07 ± 0.03** | **0.99988(5)**, χ² = 434 for 420, p = 0.30 |
| rotation, all | −0.05 ± 0.03 | χ² = 355 for 349, p = 0.40 |
| internal: EC, DMC, EMC, VC, PF₆⁻ | +0.03, −0.07, +0.02, −0.07, +0.07 | errors 0.03 to 0.3 K |
| H, C, O, F, P | +0.01, −0.10, −0.11, −0.01, −0.6 | errors 0.02, 0.02, 0.02, 0.08, 0.3 K |

- **No pattern:** ions −0.03 ± 0.02 %, neutral molecules −0.02 ± 0.01 % in T; every temperature from −20 to 45 °C within 0.07 %; box, thermostat time and
  run type make no difference. One of 420 values stands out: DMC in the 1 ns temperature check at −20 °C of 2026-12-16 (−1.3 K, 4.3 standard errors; all
  centres of that run −0.8 K, 0.15 % in speed). It is known from the project's own check, and a repeat is prepared. Its sister run and all A1 runs at −20 °C are right.
- **Shape:** Gaussian for every species. χ² for 40 bins between 22 and 62 (lowest p 0.016 among 12), kurtosis 2.999 to 3.002, x, y and z equal within 0.15 %.
- **H atoms look 6.2 K too cold, as predicted** (292.0 K at 25 °C, to 0.02 K). In plain OpenMM, which stores half-step velocities, they look 3 K too *warm*,
  also as predicted (300.9 to 301.5 K against 301.2 K). This is a second, independent test of the step: the effect goes as (force/mass)·Δt².
- The internal temperatures and elements scatter more than their errors (p = 0.003 and less), because energy moves slowly between stiff modes and a run has few
  independent samples of it. The deviations stay below 0.2 K, for P 0.6 K; the limit fixed in advance was 1 K.
- **Masses** in the files: equal to IUPAC for H and C, within 0.003 % for O, F, P and 0.014 % for Li (6.941 against 6.94).
- **Not in the average, known:** R0 (Drude) molecule centres are 5.0 and 5.9 K too warm; another session works on it. Water/NaCl runs, one of them with the Rust
  engine on the CPU: centres of water at 298.1 (CPU) and 297.7 K (GPU), wanted 298.15.

## 5. Result: time axis

| test | result | excludes |
|---|---|---|
| dense run: displacement of the centres against ∫v dt, 4 to 800 fs | slope 1.00004 to 1.00000 (Li⁺ 1.0009, predicted 1.0009 from the time step) | 0.01 % |
| dense run: ballistic MSD from **positions only**, against (3kT/M)t² | 1.005 ± 0.003 | 1.5 % in speed × time |
| A1 viscosity runs (1 ps frames): MSD growth against displacement × velocity, 1 to 9 ps | 0.999 ± 0.003 (45, 25, 10 °C); 0.988 ± 0.003 (−5, −20 °C) ᵃ | 2 % |
| A1 NVT runs (2 ps frames), the same, 2 to 10 ps | 1.000(2), 0.994(3), 0.992(4), 0.985(4), 0.971(7) from 45 to −20 °C ᵃ | 4 % |
| step × Δt = time in the files; steps and length as in run.toml | equal to 6·10⁻⁶ ps in 30 ns | – |
| mass × acceleration (dense) against stored forces (`dthalf`) | 0.95 to 1.02, by species | about 5 % in force/(mass × time²) |

ᵃ The integral over the few stored frames is taken with Simpson's rule, which is too large for this curved function: with every second frame of the viscosity runs it
grows by 1.0 to 2.2 %, most in the cold. That is the sign and the size of the deviations, so they are not a sign of a wrong clock.

D, σ and η would all be wrong by the same factor if the time were wrong. The factor needed is 2.4; the production runs exclude more than 2 %, the dense run more than 0.01 %.

## 6. Result: pressure

**For the author.** In a liquid the pressure does not set the speeds: at a given temperature a molecule has the same mean speed in a gas, in a liquid at 1 bar and in one at
1000 bar, because the speed follows from temperature and mass alone. The pressure is the small difference of two large numbers, the push of the moving
molecules (+336 bar here) and the pull between them (−335 bar), so it can check the speeds only through the first of the two.

- **Kinetic part** ⟨ΣMV²⟩/(3V) against N kT/V: 335.7 against 335.4 bar (25 °C), 351.5 / 351.8 (45 °C), 296.0 / 295.9 (−20 °C); over all runs −0.03 ± 0.01 %.
- **Total pressure** of the NVT runs (M1 control): 5.9 ± 7.1, −6.2 ± 3.6, 3.5 ± 1.6, −10 ± 12, −14 ± 16 bar at 45, 25, 10, −5, −20 °C; expected 1 bar.
- **Virial recomputed** by the sister study `velcheck-inputs` (`tensor.json`, plain OpenMM in double precision): molecular pressure within 1 to 3 bar of the recorded value in four
  frames, tensor components within 2 bar. Not repeated here.
- **Atomic pressure tensor** (Green–Kubo runs): its mean must lie Σ Δt²F²/(4m)/(3V) below the true pressure, −57 to −68 bar from the forces. Found
  −60 ± 5, −66 ± 8, −70 ± 7, −89 ± 9, −75 ± 20 bar (45 to −20 °C). It is a constant offset of the diagonal; the viscosity uses the fluctuations.
- **What pressure can tell:** speeds 5 % too low would lower the kinetic part by 34 bar at unchanged forces; the error of the mean pressure is 2 to 16 bar,
  so it would be seen above about 1 to 5 % in speed. The direct test above is 100 times sharper. It cannot tell which species is wrong, nor anything about times.

## 7. Detection limits (4 standard errors)

| test | smallest error it would have shown |
|---|---|
| mean speed, all centres / one species / one run | 0.02 % / 0.04 to 0.07 % (VC 0.14 %) / 0.06 to 0.3 % |
| shape: molecules with different temperatures | a spread of 3 to 4 % in T between molecules |
| rotation, internal motion | 0.04 %, 0.1 to 0.5 K |
| time axis | 0.01 % (dense run), 2 % (viscosity runs), 4 % (NVT runs) |
| pressure | 1 to 5 % in speed |

**Limits.** The test sees the velocities that are stored. That the engine uses the same ones follows from the slope test (they move the atoms) and from the predicted step-size
effect. T₀ is taken from the study plans; a wrong k_B or a wrong temperature scale would need an error in the kelvin of the thermostat, which is the quantity tested.
**Consequence:** a speed error of 3.3 to 4.8 % would be needed to explain the viscosity; the measured one is 0.012 ± 0.005 %. Which motion *is* slow: `MOTION.md`.
