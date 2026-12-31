# 2026-12-31 — Do the molecules vibrate at the frequencies they should?

Written by Claude, for the author to check. Part "vibrations" of the systematic-error investigation of 2026-12-31. No new MD run: the
data are the stored dense run of `2026-12-08_gruber-vc-spectra` (1 M LiPF₆ in EC:DMC:EMC + VC, 60 ps, 1 fs, x and v every 2 fs).

## 1. Question

A wrong mass, force constant, unit or time axis would show in the vibration frequencies: ν ∝ √(k/m)/(time unit). Three independent ways to the
same frequencies (EC, DMC, EMC, VC, PF₆⁻):

- **A** printed OPLS-AA constants (kcal/mol, K(x − x₀)² form of the original tables) → own Hessian code (`modes.py`, numpy only);
- **B** the package that was simulated → OpenMM Hessian;
- **C** the trajectory → own power spectrum of the velocities.

## 2. Expectation and what counts as a finding (fixed before the comparison)

Seen before: the band positions in the 2026-12-08 README (EC 664, 871, 1612; PF₆⁻ 683 cm⁻¹ …). Nothing else of the trajectory.

**E1. Constants.** k(file) = 2·K(source)·4.184 (·100 for bonds, Å⁻² → nm⁻²). Expected ratio 1 to 1e-4. A wrong convention gives 2 or ½ in k
(frequency 1.414 or 0.707), kcal/kJ 4.184 (2.045 or 0.489), degree/radian 57.3². *Finding:* any ratio off by more than 1e-3.

**E2. A against B.** Same function, two codes: every mode within 0.05 cm⁻¹ (rounded masses and constants). *Finding:* any mode off by more
than 0.5 cm⁻¹ or a different number of modes.

**E3. B against C.** Velocity Verlet runs a harmonic mode ω at ω̃ = (2/Δt)·arcsin(ωΔt/2) (derivation in §3). At 1 fs:

| ν (cm⁻¹) | 200 | 700 | 900 | 1300 | 1610 | 2900 | 3000 | 3100 |
|---|---|---|---|---|---|---|---|---|
| ν̃ − ν (cm⁻¹) | 0.0 | 0.5 | 1.1 | 3.3 | 6.2 | 37.3 | 41.4 | 45.8 |
| ⟨mv²⟩ on step / kT* | 1.000 | 0.997 | 0.995 | 0.990 | 0.985 | 0.950 | 0.946 | 0.943 |

- *Direct (replay):* two velocity Verlet steps from a stored frame (x, v) with the package's forces from OpenMM must give the next stored
  frame. Fit x(t+2) − x(t) = λ_x·(replayed), v(t+2) − v(t) = λ_v·(replayed). Expected λ = 1. A time axis wrong by a factor f gives
  λ_x = f, λ_v = f. *Finding:* |λ − 1| > 1e-3.
- *Spectral:* one factor a in ν(C) = a·ν̃(B) over all assigned bands above 300 cm⁻¹. Expected a = 1; the liquid and anharmonicity shift single
  bands by up to about 1 % (assumed, not sourced), so *finding:* |a − 1| > 1 % and > 3 standard errors.
- The missing factor in the viscosity is 2.3 to 4.6. A wrong time axis alone would need f of that size.

**E4. Energy per mode.** The velocities are stored on step. With slow modes at T* the kinetic energy of a mode is ½kT*·s√(1−s²)/arcsin s,
s = ωΔt/2 (second row of the table). T* = 298.15 K (ADR 0020), thermostat mean 294.63 K. *Finding:* a band more than 1 % and more than 3
standard errors from this curve, after its number of modes is counted from B. In particular no band may be "cold" in a way that heats others.

**E5. Model against nature.** Ratio model/QM per mode, assigned by eigenvector overlap. Known weakness of the bonded terms: scattered ratios
of 0.85 to 1.1, different for each kind of motion, the same for the same bond type in all solvents. Error in our files: a ratio near 0.71, 1.41,
0.49 or 2.05, or an element-wise factor √(m/m′), or a constant that differs from the printed source (E1).

**E6. 0 to 200 cm⁻¹.** No expected number before the literature search. A cage that is too stiff would show as a rattling/libration band at a higher
frequency than measured. *Finding:* band maximum more than 15 % above a measured far-IR, Raman/OKE or neutron band of the same liquid. If no such
data are found, the reading is "not testable", not "passed".

## 3. Method

| step | file |
|---|---|
| A: own Hessian code, constants typed in from the original tables (kcal/mol, Å) | `modes.py`, `test_modes.py` |
| B: package through OpenMM; E1 ratios; conformers of the liquid frame | `package_modes.py` → `result/a_against_b.json` |
| replay of two steps from five stored frames | `slice_frames.py`, `replay.py` → `result/replay.json` |
| C: velocity spectra, projected on the modes of B; positions and energies | `spectrum.py`, `compare.py`, `test_spectra.py` → `result/b_against_c.json` |
| kinetic temperature of single stretches, bends, torsions in 3 × 30 ns (A1 control, 25 °C) | `equip.py` → same file |
| displacement in 2 ps, all temperatures | `msd2ps.py` → `result/msd2ps.json` |

*Frequency shift.* One velocity Verlet step of x″ = −ω²x is a linear map with trace 2 − ω²Δt², i.e. a rotation by the angle ω̃Δt with
cos ω̃Δt = 1 − ω²Δt²/2, so sin(ω̃Δt/2) = ωΔt/2. *Energy.* The map conserves p²/2m + ½kx²(1 − s²), s = ωΔt/2; the sampled (shadow) energy is ω̃
times the action, which gives ⟨p²/m⟩ = kT·s√(1 − s²)/arcsin s. `test_spectra.py` checks both on an integrated oscillator.

## 4. Result, E1 to E4

| | reading | verdict |
|---|---|---|
| E1 constants | all 49 bonds and 80 angles, k, r₀ and θ₀: ratio 1.0000000. K(x − x₀)² of the OPLS and AMBER tables → k = 2K, kcal → kJ, Å → nm are right | no finding |
| E2 A against B | EC, VC, PF₆⁻ within 0.008 cm⁻¹. DMC and EMC: **one mode** (C=O out of plane) at 743 and 746 instead of 709 cm⁻¹, others within 5 | **finding by the letter** (below) |
| E3 replay | λ_x = 0.999987 to 1.000004, λ_v = 0.999985 to 1.000005 (five frames); per element H, Li, C, O, F, P the same within 5e-6 | no finding |
| E3 spectral factor | 112 bands above 300 cm⁻¹: a = 1.0082 ± 0.0011; above 1100 cm⁻¹ 1.0009 to 1.0067 | no finding (limit 1 %) |
| E4 energy per mode | dense run, projected on modes: 0–300 cm⁻¹ 0.984 ± 0.003, C–H 1.015 ± 0.002, C=O range 0.986 ± 0.007 (2 se), others within 0.6 % | **two findings by the letter**, traced to my projection (below) |
| E4, exact estimator (added afterwards) | 28 coordinates, 25 °C, 3 × 30 ns: ratio 0.9996 ± 0.0006, χ² = 20 for 28; C–H stretch 283.1 ± 0.3 K (expected 282.7), centres 297.7 ± 0.4 K (298.15) | no deviation |

- **E2, the one difference.** The improper of the carbonyl carbon is written (OS, C, O, OS) in the LigParGen templates of DMC and EMC, (O, C, OS, OS) in
  OPLS (GROMACS `improper_O_C_X_Y`) and in EC and VC. With the template's order way A agrees to 1e-4 cm⁻¹, so the builder copies its source
  faithfully. Effect: one mode 5 % higher. No effect on the liquid is expected (inference). The raw LigParGen files were not opened again.
- **The limit on a wrong time axis (the main number of this study).**
  - *Dense run:* |f − 1| < 2e-5, from positions, velocities, forces and masses of the same frames. The remaining 1.5e-5 follows the thermostat.
  - *From the bands alone:* |f − 1| < 1 %.
  - *Production runs* (only 2 ps frames): the displacement in 2 ps is 1.024 ± 0.009 times smaller than in the dense run; a box half as large
    explains about 0.01. So their label is right within about 3 %.
  - The viscosity would need f = 2.3 to 4.6. **A wrong clock, wrong masses and wrong force units are excluded.**
- **The bands of the liquid** lie above the shifted gas-phase modes: 1.7 % at 300–700 cm⁻¹, 0.9 % at 700–1100, 0.1 % at 1100–1700, 0.7 % for C–H. Neighbours that push
  on every atom do this (largest for slow modes and light atoms). *Post hoc:* with one such term each for H and heavy atoms the factor is 1.0047 ± 0.0009.
- **E4 in detail.** The projection uses a *fixed* reference geometry, which mixes slow motion into stretches when the molecule is deformed. The estimator with
  the actual geometry (`equip.py`), chosen after the two ranges had failed, gives in the *same* dense run C–H 1.005 ± 0.004 and torsions and centres within
  their errors. That the projection is the cause is an inference from this. No mode is cold or hot by more than about 0.5 % in the long runs.
  C–H at 1 fs shows 5 % less *on-step* kinetic energy, as the formula says; ADR 0020 corrects for it.
- **Against `ucmd-analyze` (A9 core, 2026-12-08):** 57 peaks, mine minus theirs −0.1 cm⁻¹ on average, 1.7 cm⁻¹ spread (my bins are 4 cm⁻¹).

## 5. Result, E5: model against nature

All in cm⁻¹. A = gas phase, printed constants; C = band in the liquid of the dense run.

| motion | A | C | measured | C/measured |
|---|---|---|---|---|
| EC, ring O–C stretch (93 % O) | 665 | 664 | 715 ᵃ | 0.93 |
| EC, ring breathing | 862 | 872 | 893 ᵃ | 0.98 |
| DMC, O–CH₃ / C–O stretch, cis-cis | 902 | 914 | 916 ᵇ | 1.00 |
| EMC, same | 907, 927 | 916, 935 | 928, 937 ᵃ | 0.99 to 1.00 |
| DMC, C=O stretch | 1597 | 1605 | 1748 ᶜ | 0.92 |
| PF₆⁻, symmetric stretch ν₁ | 678 | 683 | 741 ᵃᵈ | 0.92 |
| PF₆⁻, ν₂ stretch | 678 | 683 | 567 ᵈ | 1.20 |
| PF₆⁻, ν₃ stretch | 1121 | 1124 | 838 ᵈ | 1.34 |
| PF₆⁻, bends ν₄, ν₅ | 479 to 518 | – | 558, 470 ᵈ | – |

ᵃ band ledger of Phelan 2025 as used in `2026-12-08_gruber-vc-spectra`; ᵇ Uchida 2021; ᶜ Katon & Cohen 1975, value seen only in a search extract, not in the paper;
ᵈ set listed in arXiv:1807.03539.

- **Verdict: no finding of a wrong constant, unit or mass.** No common factor: the ratios run from 0.92 to 1.34, both signs, inside one ion (ν₁ 8 % low, ν₃ 34 % high).
  None sits at 0.71, 1.41, 0.49 or 2.05.
- **Why the bands lie 3 to 10 % low.** The printed constants already give these numbers (A), and package and trajectory only repeat them (B, C). OPLS uses
  K(C=O) = 570 kcal/mol/Å², the AMBER value for carbonyls in general; the bonded terms have no stretch–stretch coupling, so ν₁ and ν₂ of PF₆⁻ coincide by construction.
