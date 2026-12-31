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

A: `modes.py` (own Hessian, constants typed in from the original tables). B and E1: `package_modes.py`. Replay: `slice_frames.py`, `replay.py`. C: `spectrum.py`
(velocity spectra projected on the modes of B), `compare.py`. Temperatures of single stretches, bends, torsions: `equip.py`. Displacement in 2 ps: `msd2ps.py`. Shapes:
`conformers_md.py`, `methyl_md.py`, `jumps.py`, `torsion_scan_mm.py`. Results in `result/`, 9 tests in `test_modes.py` and `test_spectra.py`.

*Frequency shift.* One velocity Verlet step of x″ = −ω²x is a linear map with trace 2 − ω²Δt², i.e. a rotation by the angle ω̃Δt with
cos ω̃Δt = 1 − ω²Δt²/2, so sin(ω̃Δt/2) = ωΔt/2. *Energy.* The map conserves p²/2m + ½kx²(1 − s²), s = ωΔt/2; the sampled (shadow) energy is ω̃
times the action, which gives ⟨p²/m⟩ = kT·s√(1 − s²)/arcsin s. `test_spectra.py` checks both on an integrated oscillator.

## 4. Result, E1 to E4

| | reading | verdict |
|---|---|---|
| E1 constants | all 49 bonds and 80 angles, k, r₀ and θ₀: ratio 1.0000000. K(x − x₀)² of the OPLS and AMBER tables → k = 2K, kcal → kJ, Å → nm are right | no finding |
| E2 A against B | EC, VC, PF₆⁻ within 0.008 cm⁻¹. DMC and EMC: **one mode** (C=O out of plane) at 743 and 746 instead of 705 and 706 cm⁻¹, others within 2 | **finding by the letter** (below) |
| E3 replay | λ_x = 0.999987 to 1.000004, λ_v = 0.999985 to 1.000005 (five frames); per element H, Li, C, O, F, P the same within 5e-6 | no finding |
| E3 spectral factor | 112 bands above 300 cm⁻¹: a = 1.0082 ± 0.0011; above 1100 cm⁻¹ 1.0009 to 1.0067 | no finding (limit 1 %) |
| E4 energy per mode | dense run, projected on modes: 0–300 cm⁻¹ 0.984 ± 0.003, C–H 1.015 ± 0.002, C=O range 0.986 ± 0.007 (2 se), others within 0.6 % | **two findings by the letter**, traced to my projection (below) |
| E4, exact estimator (added afterwards) | 28 coordinates, 25 °C, 3 × 30 ns: ratio 0.9996 ± 0.0006, χ² = 20 for 28; C–H stretch 283.1 ± 0.3 K (expected 282.7), centres 297.7 ± 0.4 K (298.15) | no deviation |

- **E2, the one difference.** QM has this mode at 799 in DMC. The improper of the carbonyl carbon is written (OS, C, O, OS) in the LigParGen templates of DMC and EMC, (O, C, OS, OS) in
  OPLS (GROMACS `improper_O_C_X_Y`) and in VC (EC has none, §5). With the template's order way A agrees to 1e-4 cm⁻¹, so the builder copies its source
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

In cm⁻¹. A = gas phase, printed constants; C = liquid, dense run; QM = B3LYP/def2-SVP, harmonic, unscaled (`qm_modes.py`). Paired with QM by eigenvector overlap
(in brackets; `result/qm_compare.json`).

| motion | A | C | QM (overlap) | measured | A/QM | C/measured |
|---|---|---|---|---|---|---|
| EC, ring breathing (all ring C–O in phase) | 665 | 664 | 909 (0.63) | 893 ᵃ | **0.73** | **0.74** |
| EC, ring deformation | 577 | 587 | 728 (0.69) | 715 ᵃ | 0.79 | 0.82 |
| EC, C–C stretch | 862 | 872 | 966 (0.85) | – | 0.89 | – |
| EC, C=O out of plane | 406 | 435 | 771 (0.85) | – | **0.53** | – |
| EC, C=O stretch | 1607 | 1612 | 1958 (0.92) | – | 0.82 | – |
| EC, C–H stretches | 2908 to 2983 | – | 3048 to 3133 (0.73 to 0.84) | – | 0.95 | – |
| DMC cis-cis, symmetric stretch of all C–O | 709 | 724 | 945 (0.81) | 916 ᵃ | **0.75** | 0.79 |
| DMC, O–CH₃ stretch, antisymmetric / symmetric | 879 / 1012 | 886 / 1027 | 1032 (0.59) / 1172 (0.67) | – | 0.85 / 0.86 | – |
| DMC, C=O stretch | 1597 | 1605 | 1852 (0.97) | 1748 ᶜ | 0.86 | 0.92 |
| PF₆⁻ ν₁ / ν₂ / ν₃ stretches | 678 / 678 / 1121 | 683 / 683 / 1124 | ᵈ | 741 / 567 / 838 ᵉ | – | 0.92 / 1.20 / 1.34 |
| PF₆⁻ ν₄ / ν₅ bends ᶠ | 479 / 518 | 483 / 521 | ᵈ | 558 / 470 ᵉ | – | 0.86 / 1.11 |

ᵃ Raman, Phelan 2025 and Uchida 2021 (894; DMC 916), paired with the QM mode by position (inference); ᶜ Katon & Cohen 1975, value seen only in a search extract; ᵈ my QM run for
PF₆⁻ failed a symmetry check (the three ν₅ modes must be equal; it gives 452, 560 and an imaginary one) and is not used; ᵉ set listed in arXiv:1807.03539; ᶠ by the rule
ν₅/ν₆ = √2 of such a force field (517.7/366.1 = 1.414).

- **Correction.** Before the QM modes existed I paired by nearest frequency (EC 664 with 715, 872 with 893, DMC 914 with 916: ratios 0.93, 0.98, 1.00). The eigenvectors show that this was wrong. The table of
  `2026-12-08_gruber-vc-spectra` pairs the same way ("by position only", as it says); its main reading, no band shift on Li⁺ binding, does not depend on it.
- **By the letter two kinds of ratio are suspicious** (0.73 and 0.75 near 0.71, 0.53 near 0.49), so both were traced:
  - *Symmetric C–O stretch of EC and DMC:* K = 214 kcal/mol/Å², the same in the OPLS table, in GROMACS (179075.2 kJ/mol/nm²) and in the topology file EC came from. No lost factor 2.
  - *C=O out of plane:* EC has **no improper** on its carbonyl carbon, DMC, EMC and VC have one. The published topology (Caleman 2012, `96-49-1.top`) has none either.
- **Verdict: no wrong constant, unit or mass in our files; the source's bonded terms are poor.** No common factor: 0.53 to 1.34, both signs, inside one molecule or ion.
- **Why most bands lie low.** The printed constants already give these numbers (A); package and trajectory repeat them (B, C). OPLS uses one generic K for all carbonyls (570) and a soft
  ester C–O (214), and has no stretch–stretch coupling, so ν₁ and ν₂ of PF₆⁻ coincide by construction. The earlier "3 to 10 % low" holds for C=O, C–H and PF₆⁻ ν₁; the symmetric C–O stretch of EC and DMC is 21 to 26 % low.
  EMC and VC were not run in QM.

## 6. Are the molecules too rigid inside?

A1 production runs, 3 × 29 ns per temperature, 173 DMC and 141 EMC; "trans" = one C–O–C=O turned by 180°.

| T (°C) | −20 | −5 | 10 | 25 | 45 |
|---|---|---|---|---|---|
| DMC trans (%) | 0 | 0 | 0.04 | 0.09 | 0.16 |
| DMC cis→trans jumps in 15 molecule-µs | 0 | 0 | 0 | 1 | 6 |
| EMC trans (%) | 0.24 | 0.24 | 0.43 | 0.06 | 0.06 |
| EMC ethyl group anti (%) | 95.8 | 95.1 | 94.4 | 93.5 | 92.5 |
| EMC ethyl jumps per molecule and ns | 18 | 23 | 29 | 36 | 45 |

- **Population.** Measured for DMC at 25 °C (Uchida 2021, Table S V): 3.4 % neat, 5.2 % at x_EC = 0.35, about 10 % in 1 mol/kg LiPF₆. M1 has 0.09 % in its electrolyte: **40 to
  100 times too few.** Below 45 °C the count is what the packing left behind (1 or 2 molecules), not an equilibrium; at 45 °C (6 jumps) it is roughly one.
- **Barriers, relaxed scans in the gas (kJ/mol, from cis).** QM: DMC B3LYP-D3BJ/def2-SVP (stored in `tools/qm`), EMC M06-2X/aug-cc-pVTZ (other session, not yet committed there).

| | M1 barrier | QM barrier | M1 trans | QM trans |
|---|---|---|---|---|
| DMC C–O–C=O | 54.8 | 40.0 | 28.6 | 10.8 |
| EMC, methyl side | 54.2 | 41.6 | 27.5 | 12.6 |
| EMC, ethyl side | 55.3 | 42.9 | 29.1 | 14.2 |

  The dihedral term makes 52 of the 55. In the liquid the measured gap is 8.0 ± 0.4 (Bohets & van der Veken 1999, abstract). Not compared: methyl rotors (M1 7.3 and 12.4),
  no QM scan stored. EMC's ethyl gauche lies at +8.0 in M1, at +0.2 in M06-2X (`2026-12-21_m1-conformers-qm`): the group is too straight.
- **Inside the cis well M1 is not stiffer in a way that counts:** 81 against 74 kJ/mol/rad² (from the 15° points); rms angle 10.2° against 10.9°.
- **Does it make the liquid more viscous? No (inference).** Freezing torsions does raise the viscosity of n-alkanes (Braga & Travis 2012, abstract), because there the chain
  bends while it flows. DMC does not: with the QM barrier and transition-state theory it jumps once per 0.3 to 0.7 µs, or per 15 to 60 ns if the liquid lowers the barrier by
  6 to 8 kJ/mol as counted in M1 (`jumps.py`). Diffusion over 0.5 nm, (0.5 nm)²/6D, takes 0.02 ns in neat DMC (D = 24.8e-10 m²/s, Uchida 2021). Real and model DMC flow with a *fixed* mix of shapes; only the mix differs.
- **A repaired torsion would move M1 the wrong way (inference).** Trans is polar (3.76 against 0.34 D, Borodin in Uchida 2021). If each trans molecule acts like one EC, whose measured
  effect is +1.5 to +1.9 in ln η per mole fraction (Uchida 2021), the viscosity rises by 5 to 8 % neat and about 20 % in the electrolyte (upper bound); scaled with the squared
  dipole 2 to 3 % and 9 %. It cannot explain a viscosity 2.3 to 4.6 times too high. It is a real error for Li⁺ coordination and conductivity.
- **EMC's straight ethyl group** is an error of M1 with unknown sign for η; DMC has no ethyl group and the same excess, so it is not the main cause.

## 7. Result, E6: 0 to 200 cm⁻¹ (the cage)

Dense run, 25 °C, in cm⁻¹ (`lowfreq.py`, bins of 4). Maximum of the spectrum, and √⟨ν²⟩ below 600 cm⁻¹, a measure of how stiff the cage is.

| | EC | DMC | EMC | VC | PF₆⁻ |
|---|---|---|---|---|---|
| centre of mass, maximum / rms | 29 / 77 | 29 / 85 | 29 / 82 | 29 / 75 | 20 / 58 |
| rotation, maximum / rms | 49 / 88 | 61 / 103 | 57 / 102 | 49 / 87 | 20 / 54 |

- Li⁺ rattles in one broad band, median about 350 cm⁻¹.
- **Verdict: not testable** (by the rule in §2, not "passed"). Five searches found no far-IR, OKE, low-frequency Raman or neutron band of liquid EC, DMC or EMC.
  A cage that is too stiff is therefore **not excluded** by this study.
- *What would test it:* the displacement in 2 ps grows by about 1.14 % per K in M1 (DMC 0.67 Å² at −20 °C, 1.14 at 25 °C, 1.41 at 45 °C). If M1 behaved like the real liquid about
  30 K colder, the real value would be about 1.4 times larger: visible to quasi-elastic neutron scattering on DMC or EMC, hardly in the band position.

## 8. Do the frequencies matter for the viscosity, and limits

- **No (inference).** At 25 °C a C=O bond vibrates by √(kT/k) = 0.0023 nm; 20 % in k changes that by 0.0002 nm, against contacts of 0.3 nm. EC's soft
  C=O out-of-plane motion makes EC floppier, which should not raise the viscosity (inference), and DMC has the excess without it. The period is below 0.05 ps. For
  flexible water the *equilibrium* bond length and angle control diffusion and permittivity at fixed force constants (Wu, Tepper & Voth 2006): geometry, not frequency.
- *Covered:* clock, masses, force units, bonded constants, equipartition. *Not covered:* whether σ, ε, charges or their mixing are physically right, long-time dynamics, the
  Green–Kubo analysis, constraints or time steps other than 1 fs.
- The replay used five frames of one run at one temperature. The production runs have no 2 fs frames; there the clock is known to 3 % only.
- The mode-projected temperatures of §4 failed twice by the letter; the explanation came afterwards.
- Trans counts are small numbers (6 jumps: 95 % limits 2.2 to 13). The liquid's lowering of the barrier is taken from M1 and assumed for the real molecule.
