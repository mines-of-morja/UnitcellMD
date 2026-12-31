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
