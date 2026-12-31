# Velocity check, part "inputs": is the simulated model the printed one, and what did the 22 fixed bugs touch?

Written by Claude, for the author to check. Branch `claude/velcheck-inputs`. Model: M1, 1 M LiPF6 in EC:DMC:EMC + VC, the packages and runs of
`studies/2026-12-21_gruber-m1-control-A1` ("A1").

## 1. Question

(1) Do the numbers in the A1 packages, and the way the engine uses them, equal the printed force field, composition and constants?
The earlier test against plain OpenMM read the same package, so it cannot answer this. (2) Is the sentence "energies and forces of normal periodic
boxes with default settings were not affected" by the 22 bugs true, and what did the bugs do to velocities, thermostat, pressure and analysis?

## 2. Expectation, fixed before the comparison (2026-12-31)

| # | what | expected value and its source | a finding is |
|---|---|---|---|
| E1 | charges | solvents as printed (EC: Caleman 2012 topology; DMC, EMC, VC: LigParGen output), unscaled; Li+ and PF6- times 0.75; sum zero | any atom off by > 1e-6 e, or net charge > 1e-6 e |
| E2 | LJ | sigma(nm) = printed A / 10, epsilon(kJ/mol) = 4.184 x printed kcal/mol; sigma, not Rmin/2 | relative difference > 1e-4 |
| E3 | mixing | geometric for sigma and for epsilon (OPLS-AA, Jorgensen 1996), also in the engine that ran | any other rule for any pair |
| E4 | 1-2, 1-3, 1-4 | 1-2 and 1-3 excluded, 1-4 once at 0.5 for LJ and for Coulomb; pair list from the bond graph by my own code | a missing, double or extra pair |
| E5 | torsions | every torsion of the printed list once; energy from the Fourier form with V/2 equals the RB form | per-term energy off by > 1e-4 relative |
| E6 | one molecule, one pair | own OpenMM or numpy evaluation from the printed numbers against the package through `tools/oracle`, per term | > 1e-4 relative (terms below 1e-3 kJ/mol: > 1e-6 kJ/mol) |
| E7 | cutoffs | 1.4 nm, no switch, LJ tail in energy and pressure, PME 1e-5 (A1 README) in every run.toml that ran | another setting, or a tail that differs from my analytic one by > 1e-3 relative |
| E8 | composition | 30:35:35 vol %, 1.5 wt % VC of the whole, 1.00 mol/L at the measured 25 C density (Gruber SI1) | a count off by more than 1 molecule; molarity off by > 1 %; VC off by > 0.1 wt % |
| E9 | constants | CODATA 2018, also the values derived in builder, engine, bridge, analysis | relative difference > 1e-6 |
| E10 | measured values | the numbers in our comparison equal Gruber SI1 at 1 M and the same temperature, same unit | any difference beyond the printed digits |
| E11 | the claim about the bugs | true if no reported number changes | a reported number that changes by more than its own error |

A viscosity error of a factor 2.4 needs a large input error, not one in the fifth digit. These limits are far tighter than needed.

### Part 3, fixed 2026-12-31 before any stress was split: which force carries the viscosity?

η = V/(k_B T) ∫⟨P_ab(0) P_ab(t)⟩dt. If P is a sum of parts, η is the sum of η_part = V/(k_B T) ∫⟨P_part(0) P_total(t)⟩dt, exactly.
**Stress used: the molecular one** (forces act on the molecule's centre of mass; symmetrized, traceless): it has no intramolecular part and gives the same η
as the atomic one. Data: stored 1 ps frames of A1's `gk` runs that pass the temperature check. Parts: Lennard-Jones and Coulomb between molecules, for each
pair of the groups EC(+VC), linear (DMC, EMC), ions (Li+, PF6-); kinetic. Lag 0 to 1 ps is not resolved by 1 ps frames; **shares are of the slow part, lag ≥ 1 ps**
up to the project's own cut (61.3 ps at 25 °C).

| # | expected | a finding is, or what it would mean |
|---|---|---|
| E12 | my atomic tensor from the same forces equals the logged one on frames that have both | off by > 1 % of the tensor's rms |
| E13 | the parts add up to the total | > 1e-9 relative |
| E14 | slow part of η from 1 ps frames equals ∫ from 1 ps to the cut of the logged 3 fs tensor | off by > 2 SE of the difference |
| E15 | my guess: LJ larger than Coulomb; pairs with a linear carbonate 60 to 80 %, near their share of the volume pairs (0.70 of the volume, so 0.49 linear-linear, 0.42 linear-other, 0.09 rest) | - |

| E16 | neat EMC (3 runs of `2026-11-28_v1-viscosity-gk`, also × 2.8 too viscous; added before the first number was seen): no ion, no EC. If LJ is the carrier here too, its share is above half | Coulomb above half: then the EMC error is not an LJ matter |

**What would speak AGAINST "the LJ attraction of DMC and EMC makes the liquid viscous":** (a) LJ of the pairs with at least one linear molecule carries less than half of
the slow η; (b) Coulomb plus everything that involves an ion carries more than half; (c) from 45 to −20 °C that LJ share falls and the ions' grows, by more than 2 SE
(then the growing error on cooling comes from the ions); (d) linear-linear carries less than its 0.49 of the volume pairs, by more than 2 SE.
**For it:** none of the four. **A share is not a cause:** the structure is made by all forces together. The causal test is a run with one term changed.

## 3. Method

| script → result | what |
|---|---|
| `printed_ff.py`, `check_terms.py` → `terms.json` | force field from the printed files (LigParGen's LAMMPS output, CL&P il.ff, Caleman's topology), own energies, against the package read by `tools/oracle` |
| `check_box.py` → `box.json` | whole boxes with own Ewald, LJ, tail against the engine's first logged energy, 8 runs |
| `extract_frames.py`, `check_tensor.py` → `tensor.json` | own pressure tensor and kinetic energy on stored frames against the log |
| `check_composition.py` → `composition.json` | counts, molarity, constants, Gruber's SI1 table |
| `check_step.py` → `step.json` | the temperature deficit that the 1 fs step must give |
| `scan_runs.py`, `scan_keys.py`, `scan_outputs.py` → `scan.json`, `keys.json`, `outputs.json` | all recorded runs: conditions of the fixed bugs; settings the engine build did not know; asked against realized |
| `stress.c`, `stress_split.py`, `check_split.py` → `split_check.json` | molecular stress of a stored frame by species pair and term; check against the log |
| `shares.py` → `shares.json` | share of each part in the slow viscosity, errors by jackknife over the runs |

The third-party source files are not committed; `printed_ff.py` names them. LigParGen was asked again on 2026-12-31.

## 4. Result, part 1: the simulated model is the printed model

| # | result | largest difference |
|---|---|---|
| E1, E2 | pass: charges, σ, ε, masses of all six species; ions × 0.75, solvents unscaled | 2e-16 relative; net charge 1e-16 e |
| E3, E4 | pass: geometric mixing; 1-4 once at 0.5 (pairs DMC 10, EMC 19, VC 7, EC 14, PF6 0) | none missing, none double |
| E5, E6 | pass: torsions DMC 10, EMC 19, VC 12, EC 19, each once; 5 single molecules of each kind, all 21 species pairs | 7e-6 (DMC torsion, printed rounding); pairs 3e-14 |
| E7 | pass: 65 of 65 `run.toml`: 1.4 nm, PME 1e-5, tail on, no switch; whole box, 8 runs | 6.5e-7 relative in the energy |
| - | pressure tensor, 4 frames of 3 `gk` runs, all six components; molecular pressure, 4 `nvt` frames | 2 bar and 3.3 bar on values up to 1700 bar |
| E8 | pass: 187 EC, 173 DMC, 141 EMC, 9 VC, 44 LiPF6; 0.998 mol/L at the measured density, 0.997 at the simulated one (25 °C) | VC 0.07 wt % low (rounding to 9) |
| E9 | pass: k_B, Coulomb constant, bar, in builder, bridge, analysis | none; engine's own constants read, not run |
| E10 | pass: η, ρ, σ of our comparison are SI1's, all five temperatures on its grid | none. SI1 does not say at which temperature "1 M" was made up; 5 % in c is about 6 % in η |

**The logged temperature is low on purpose, and by the right amount.** The NPT runs log 4.3 to 5.6 K below their target and the NVT and viscosity runs aim at 294.63 K
instead of 298.15 K. This may be what looks like "velocities too low". It is the 1 fs step: stiff bonds show too little kinetic energy at full steps. From the printed bond and
angle constants I get a deficit of 1.68 % (lower bound); found 1.68 to 1.76 %. For the viscosity runs theory asks for two thirds of it, 1.12 to 1.17 %; used is 1.18 %.
The slow motion is then at 298.15 K, which the velocities study measures (T_com).

Not verified at the original print: Li+ (2.87 Å, 0.0005 kcal/mol, Jensen and Jorgensen 2006); the value comes from the library's citation note.

## 5. Result, part 2: the 22 fixed bugs and the silently ignored settings (tables: `bugs.md`)

**The A1 runs do not contain the fixes** (engine of 4 December, fixes of 27 and 28 December). None of the 65 runs meets the condition of a bug; `scan_runs.py` looked at 384 runs.

**The claim is true for the numbers in the report, but too narrow.** The 22 also touch velocities (17) and viscosity (analysis 26). Two repairs *outside* the 22 did change numbers:
- **engine 28:** with rigid molecules the Nosé-Hoover thermostat counted velocities that the constraints then removed. The old NaCl run is 17.6 K too cold (scan: −17.55 K). It was cancelled and is not a result.
  M1 has no constraints. This is the one real "velocities too low" bug, and it did not touch M1.
- **issue 117:** the bridge dropped `velocities = true` without a word; 14 M1 runs of 3 to 16 December have no velocities, so their T_com was never checked. A1 has them.

**Asked against realized** (`scan_outputs.py`, 374 runs with a log): steps, time step, intervals, pressure tensor, temperature and pressure agree with `run.toml` except for the stopped runs,
the 14 runs above, the NaCl run, the CPU engine's NPT runs (see below) and the Langevin runs, which log 1.7 to 2 % too cold as the 1 fs step demands (section 4).

The logged *atomic* mean pressure is about 60 bar too low in the viscosity runs (−65 bar against −6 bar for the molecular pressure of the NVT runs at the same volume). It is the time step again:
number density × kT × 1.7 % = 62 bar. It is isotropic, so it does not enter the shear stress. The CPU engine's NPT water reads −115 to −137 bar, probably for the same reason (not computed).

Seven suspicions of the same kind are listed with their place in the code in `bugs.md`; none of them changes an A1 number. One is open: the run log does not record the bridge's commit.

## 6. Result, part 3: which force carries the viscosity?

**The parts add up** (E12, E13): on 5 frames at three temperatures the split stress equals the logged tensor within 1.7 bar (0.8 % of the shear rms of about 210 bar); the sum of the parts equals the
total to rounding. **E14:** slow η from the frames 4.1(5), 4.3(1.4), 35.9(2.8) mPa s at 45, 25, −20 °C; from the log 4.18(27), 5.19(61), 33.1(2.8). It passes at 45 and 25 °C and for EMC, and **fails by
the letter at −20 °C** (+2.8(9), 8 %). The same quantity taken from all points of the log is −0.07, so I read this as noise of the 1 ps frames; that is inference.
With the 0 to 1 ps part the totals are 5.0, 6.1 and 1.8 (EMC) mPa s against the project's 4.5(5), 6.9(6) and 1.80(13). At −20 °C the cut at 81 ps keeps 34 of 50 mPa s; twice the cut gives the same shares.

The frames alone were too noisy (seen on the first runs), so the table uses the logged stress as the second factor. **This estimator was chosen after the first look**; the frames-only shares are in `shares.json` and agree within their errors.

| share of the slow η, (error over runs in the last digits) | 45 °C, 6 runs | 25 °C, 5 runs | −20 °C, 6 runs | neat EMC 25 °C, 3 runs |
|---|---|---|---|---|
| **Lennard-Jones between molecules** | 0.13(10) | 0.14(8) | 0.70(15) | 0.33(18) |
| of it r⁻¹² (repulsion) / r⁻⁶ (attraction) | 1.30(12) / −1.18(7) | 1.13(37) / −0.98(30) | 1.28(14) / −0.58(7) | 2.07(65) / −1.74(48) |
| **electrostatics between molecules** | 0.86(10) | 0.86(8) | 0.30(15) | 0.68(17) |
| kinetic | 0.01 | 0.00 | 0.00 | −0.01(1) |
| intramolecular | 0 by construction | 0 | 0 | 0 |
| pairs linear-linear: LJ / electrostatics | 0.36(8) / −0.21(7) | 0.39(12) / −0.10(11) | 0.36(7) / 0.04(6) | as above |
| pairs EC-linear, all | 0.26(19) | 0.03(21) | 0.12(7) | - |
| pairs EC-EC, all | 0.04(7) | 0.05(10) | 0.02(7) | - |
| pairs ion-linear, all | 0.43(21) | 0.28(43) | 0.11(15) | - |
| pairs ion-EC, all | −0.17(22) | 0.16(21) | 0.20(8) | - |
| pairs ion-ion, all | 0.29(25) | 0.19(31) | 0.14(8) | - |
| (a) LJ, pairs with a linear molecule | 0.09(30) | 0.25(30) | 0.71(19) | - |
| (b) electrostatics, and LJ with an ion | 0.54(11) | 0.47(12) | 0.44(10) | - |
| (c) everything with an ion | 0.54(18) | 0.63(8) | 0.46(12) | - |

**The four conditions of section 2, by the letter.** (a) is met at 45 and 25 °C by the central value only (1.4 and 0.8 errors), not at −20 °C. (b) is met at 45 °C by the central value only.
(c) is not met: that LJ share rises on cooling (+0.62(36)) and the ions' does not grow (−0.09(22)). (d) is met at 45 °C (linear-linear 0.15(10) against 0.49), not at 25 and −20 °C.
E16: electrostatics carries 0.68(17) in neat EMC, above half by 1.1 errors; the three runs scatter from 0.29 to 0.92.

**Do the shares change with temperature?** LJ against electrostatics does: LJ + 0.57(18) from 45 to −20 °C, 3.1 errors. One −20 °C run (`s1a`, the most viscous) gives 1.54 and the other five 0.49 to 0.60;
without it the share is 0.55 and the trend stays. The shares of the species pairs do not change within their errors.

**What follows:** the stress that decays slowly in M1 is not carried by the LJ attraction of DMC and EMC alone: at 25 °C and above, and by the central value in neat EMC, most of it is electrostatic, the r⁻⁶ part
counts negative everywhere, and about half of it involves an ion. **What does not follow:** which term is wrong or which change would make M1 fluid, because all forces together make the
structure; terms that nearly cancel (r⁻¹² and r⁻⁶, ion-ion and ion-linear) make the split partly a matter of bookkeeping.
It fits the finding of another session of this check (not verified here) that neat EMC with R0's charges and polarization and nearly the same LJ (ε × 0.976) diffuses 2.4 times faster than M1: LJ holds most of the cohesion energy without being the proven cause.

## 7. Limits

- Part 1 would see a wrong parameter of 1e-4 relative, a wrong energy term of 1e-6 of the box energy and a stress error of about 2 bar. It says nothing about whether the printed force field is right for the liquid.
- Part 2 tests the conditions of known bugs. An unknown bug that acts only over time (integrator, thermostat) is the subject of the sister studies.
- Part 3: 5 or 6 runs of 1 to 2 ns, 3 of 0.6 ns for EMC; errors from so few runs are themselves uncertain by about a third. Single pair shares below 0.3 are not resolved. The 1 ps before the slow part is not split.
- Not done: 10 and −5 °C; a run with one term changed (another agent prepares it). A sharper split needs new viscosity runs that store frames every 0.1 ps, or the split stress in the engine's log; more 1 ps frames help little.
