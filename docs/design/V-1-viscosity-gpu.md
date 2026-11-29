# V-1 — the model's viscosity on the GPU (design note)

- **Status:** decided 2026-11-28 by agent viscosity under the author's delegation ("let agents make the decision"). The
  author may overrule any decision; each one says what would change it.
- **Task:** V-1 in `docs/tasks.toml`. Priorities: `docs/research/priorities-2026-11-28.md`.
- **Code:** ucmd-engine branch `v1-bridge-pressure-tensor` (worktree `ucmd-engine-visc`, local, not pushed).
- **Evidence:** `ucmd-engine-visc/validation/v1-pressure-tensor/REPORT.md`.
- **Study:** `studies/2026-11-28_v1-viscosity-gk`.

## 1. Why

η of the model is the unknown behind three open threads (priorities note):
- T4, slow ions: is the solvent too viscous, or is Li⁺ bound too strongly?
- the Yeh–Hummer correction of D and κ_NE of the 4.3 nm box (Jo's feedback §1);
- the reading of SC-7 step 0 (EMC 30 % over-cohesive).

The CPU engine writes the spec 0.1.1 tensor columns, but at about 70 ms per step for 7036 atoms it is too slow for
Green–Kubo. Until now the GPU bridge refused `pressure_tensor`.

## 2. Route

**Decided 2026-11-28 by agent viscosity under the author's delegation: (b), the bridge's own tensor from central
differences of the energy under six affine strains (all atoms and the cell, r_b → r_b + ε r_a), in a context that never
steps.**

Reason:
- **(a) `MonteCarloFlexibleBarostat.computeCurrentPressure` of OpenMM 8.5 cannot give the shear stress.**
  - For XY, XZ and YZ it multiplies one off-diagonal box element by 1 ± δ and does not move the atoms (OpenMM source,
    `MonteCarloFlexibleBarostatImpl.cpp`).
  - In an orthorhombic box that element is zero, so the three components are the kinetic part alone.
  - Measured on an SPC/Fw single point (OpenMM 8.6.1, CPU): XY, XZ, YZ equal Σ m v_a v_b / V to all printed digits
    (REPORT §2).
  - OpenMM 8.6 adds `computeStressTensor` with real shear strains. The GPU image has 8.5. Its rigid variant returns one
    unsymmetrized molecular component, which is not the stress Green–Kubo needs.
- **(c) Periodic-perturbation NEMD** (Hess 2002) needs a run.toml option, so a spec change. It also needs a thermostat
  that leaves the flow alone, and in a viscous electrolyte an extrapolation to zero shear rate.
- **(d) The box-size slope** is V-2's independent check, not a route of its own.
- **(b) needs no spec change.** The bridge fills the six 0.1.1 columns with the engine's definition (units.md §4). It
  can be tested against the engine to a fraction of a bar (§6), and its cost is close to OpenMM's own finite differences
  (§5).

What would change it:
- an OpenMM with a virial;
- 8.6's `computeStressTensor` in the GPU image, validated against the engine and cheaper.

Two details are needed for the strain derivative to equal the engine's virial:
- **The LJ energy is shifted inside the cutoff in the probe's system** (`model.build_system(for_virial=True)`; forces
  unchanged, tested).
  - A truncated energy jumps where a pair crosses r_c. Its finite differences pick up the impulsive term, which the
    forces do not have.
  - On the test dimers this is 1.03 bar against 0.005 bar with the shift.
  - On an equilibrated water frame (zero velocities), the plain energy differences scatter around the engine's analytic
    W_yx/V of −72.5 bar: −64.4, −152.7, −71.2 and −63.6 bar at ε = 10⁻³ … 10⁻⁶. The engine's own energy gives the same
    numbers to 0.3 bar: it is the same truncated function.
  - The probe gives −72.49, −71.78, −71.17 and −63.89 bar. What is left at small ε comes from Coulomb pairs crossing the
    real-space cutoff (REPORT §3).
- **The engine's virial-route tail is added analytically** (`model.tail_virial_v`), I·(16π/3V) Σ N_a N_b ε σ³ (2x⁹/3 −
  x³).
  - The strain derivative of the tail *energy* differs from it by the impulsive term with g(r_c) = 1, (8π/3V) Σ N_a N_b
    ε σ³ (x⁹ − x³).
  - That is why OpenMM's finite-difference pressure and the engine's virial pressure agree on average: the first picks
    up the cutoff jumps of the actual pairs, the second has them in its tail.

## 3. Atomic or molecular tensor

**Decided 2026-11-28 by agent viscosity under the author's delegation: the atomic tensor (spec 0.1.1, the engine's
definition) in the thermo columns.** For the water validation only, the bridge also writes the symmetric molecular tensor
and Σ F⊗F/(mV) to a side file (environment variable `UCMD_BRIDGE_TENSOR_DIAGNOSTICS`, not a spec output).

Reason:
- The atomic tensor is what spec 0.1.1 defines, and what the CPU engine writes, so the two backends can be compared
  directly.
- Green–Kubo gives the same η from the atomic and from the symmetrized molecular stress. Their difference is the time
  derivative of a bounded quantity, Σ m (r − R)⊗(v − V), whose integral vanishes.
- The molecular tensor is not symmetric. Its antisymmetric part belongs to rotational viscosity and must be left out.
  OpenMM's rigid scaling cannot symmetrize it.
- **SC-3's Δt² bias** is a bias of the mean of the diagonal: on-step kinetic energy is low by Σ Δt² F²/(4m) per V.
  - It has no mean off the diagonal, but its fluctuating part Δt²/(4V) Σ F_a F_b/m is in the stress.
  - The water run tests whether it matters. The half-step kinetic tensor P + Δt²/(4V) Σ F⊗F/m is read from the side
    file, and its η is compared with the atomic and the molecular η of the same trajectory (REPORT §5).
  - The earlier CPU result already bounds the effect: 0.768 ± 0.015 mPa s with the atomic tensor at 1 fs, against Wu's
    0.75 (periodic perturbation at 1 fs).

What would change it:
- atomic and molecular η on the water run differ beyond their errors;
- or the half-step correction moves η by more than 3 %.

Then the molecular tensor would be the production quantity, which needs a spec addition (a 0.1.4 column set like 0.1.3's
`pressure_molecular_bar`).

**The gap seen in the benchmark** (job ded7, 1 M box after 2 ps from a minimized start: trace/3 3802 bar atomic, 319
rigid, 1089 for the scalar molecular pressure). Three effects add up:
1. **On single states the atomic and the molecular pressure differ by a lot.**
   - The internal vibrations move kinetic energy and intramolecular virial against each other, and only their averages
     cancel.
   - On an equilibrated water frame: atomic trace/3 1419 bar, molecular 368 bar. The engine's molecular pressure there
     is 367.8 bar (REPORT §2).
2. **In OpenMM 8.6.1 (CPU and Reference platforms) the flexible-barostat diagonal is right** up to the cutoff jumps of its
   truncated energy: within 14 bar of the engine's atomic diagonal on water and 2.2 bar on the 1 M box. Its rigid
   trace/3 is 361 bar on water, against the molecular 368.
3. **OpenMM 8.5 gives the kinetic part alone, on every platform** (job `j20261128-195319-5487`, the same states; a
   state read before each call; the figures are trace/3, bar):

   | | atomic | rigid | kinetic, all atoms | scalar MonteCarloBarostat |
   |---|---|---|---|---|
   | water, 8.5 HIP | 4187.5 | 1315.3 | 4040.0 | 346.0 |
   | water, 8.5 CPU | 4212.6 | 1342.3 | 4040.0 | 346.2 |
   | water, 8.6.1 Reference | 1427.2 | 362.3 | 4040.0 | 346.0 |
   | 1 M, 8.5 HIP | 3627.9 | 296.8 | 3594.2 | 123.5 |
   | 1 M, 8.6.1 Reference | 956.4 | 123.0 | 3594.2 | 123.5 |

   - In 8.5 the flexible barostat's diagonal is the kinetic part, of all atoms or of the molecules, plus a little; the
     configurational part is missing.
   - 8.6.1 is right, and the scalar MonteCarloBarostat is right in both versions.
   - So the benchmark's 3802 (atomic) and 319 bar (rigid) were kinetic energies. Its 1089 bar is the real molecular
     pressure of a state 2 ps after a minimization.

The bridge's probe reads a fresh energy for every strained state, so it is not exposed to this.

## 4. Sampling interval

**Decided 2026-11-28 by agent viscosity under the author's delegation: the tensor every 4 steps (4 fs).**

Reason:
- The CPU water run (atomic tensor every 2 fs, 3.8 ns after the skip) was subsampled with `validation/v1-pressure-tensor/sampling.py`.
  - η at 2, 4 and 6 fs: 0.768, 0.768 and 0.770 mPa s.
  - At 8, 10, 16 and 20 fs: 0.858, 0.837, 0.880 and 0.859 mPa s, i.e. +9 to +15 %. That is the O–H stretch aliased to
    zero frequency.
  - At 12 fs it happened to be 0.781 (REPORT §4).
- At 4 fs the sampling frequency is 250 THz, above every fundamental (≤ 110 THz) and every first overtone (≤ 220 THz)
  of the O–H and C–H stretches.
- 6 fs (167 THz) passed in water but would sit just below the C–H overtones (about 170–186 THz) of the carbonates.
- Job cbac also runs EMC and the 1 M box with the tensor every step (40 ps and 25 ps), to test 4 fs on the carbonates.
  The study's validity condition 2 holds the result to this.

What would change it: η at 4 fs differing from the 1 fs value by more than 1 % at any lag ≥ 0.5 ps in those runs. Then
the interval is 2 fs.

**Amendment 2026-11-29 (agent viscosity, under the delegation): the study samples every 2 fs.**
- The carbonate check of job `j20261128-195319-5487` failed the rule above at 4 fs: at most 1.30 % (EMC) and 1.39 %
  (1 M) over lags of 0.5–2 ps. At 2 fs it is 0.23 % and 0.26 %.
- The excess grows smoothly with the interval (2, 3, 4, 5, 6, 8 fs: 0.23, 0.68, 1.30, 2.1, 3.1, 8.7 % for EMC). That
  looks like the trapezoid error of the oscillating short-lag correlation rather than aliasing. At 2 ps lag, 4 fs is
  within 0.06 % and 0.23 %.
- The rule is applied as fixed. Relaxing it to the plateau value would halve the tensor cost; that is for the author
  (§9).

## 5. Cost

- **OpenMM's own finite-difference tensor** (bench ded7, 1 M box, HIP): 7.7 ms in mixed precision and 18 ms in double,
  against 0.40 ms per step (mixed, LangevinMiddleIntegrator).
- **The bridge's tensor** takes twelve energy evaluations, each after one position upload. Job cbac measures it on HIP
  (REPORT §2).
- **At 4 fs** a tensor of about 10 ms costs roughly three times the MD alone. The study budgets 1–2 GPU hours per ns.

## 6. Tolerance of the bridge-against-engine test

**Decided 2026-11-28 by agent viscosity under the author's delegation: every component within 1 bar of the CPU engine's
on liquid single points (SPC/Fw water and the 1 M box), in double precision, at the production strain.**

Reason, the error budget:
- **FD truncation at ε = 10⁻³:** 0.6 bar on equilibrated water (REPORT §3: 54 bar at 10⁻², 4.9 at 3·10⁻³).
- **Coulomb pairs crossing the real-space cutoff** (erfc(α r_c) is not zero): about 1 bar at ε = 10⁻⁵ and 9 bar at
  10⁻⁶ on water; well below 1 bar at 10⁻³.
- **Model identity:** the water energies of engine and OpenMM agree to 2·10⁻⁹ relative. The strain differences of the two
  energies agree to 0.3 bar or better at every ε (REPORT §3).
- **What GK needs:** 1 bar is below 0.5 % of the shear-stress fluctuations, which are several hundred bar. Even a fully
  correlated error of 1 bar could not move η by more than about 1 %.

**Mixed precision** is not judged by this tolerance:
- its single-precision energies make the finite differences noisy (CPU platform: 4.1 bar at 10⁻³, 23 bar at 10⁻⁴);
- that noise is white and adds only to lag zero of the autocorrelation (below 10⁻⁴ of η);
- its effect is judged by the GPU water η (§7).

Unit tests:
- the analytic virial of flexible LJ dimers, cubic and triclinic: 0.005 bar;
- the engine on a flexible water lattice through `ucmd run`, 11 rows: 0.34 bar;
- the image of a molecule does not matter;
- the probe system has the model's forces.

## 7. Green–Kubo protocol

**Decided 2026-11-28 by agent viscosity under the author's delegation:**

- **Ensemble:** NVT at the NPT mean volume (`tools/study/package_from_run.py --average-ps 1000`, as V-2), velocity Verlet
  at 1 fs (ADR 0017).
- **Thermostat:** Nosé–Hoover chain with τ = 1 ps.
  - It is global, deterministic and conserves momentum, so it does not damp the shear flow, unlike Langevin.
  - It is the protocol that reproduced Wu on the CPU.
  - NVE segments are ruled out in mixed precision (ADR 0012).
  - V-3's thermostat results are not needed for this choice.
- **Temperatures:** EMC at 25 °C, where its reference is. The 1 M box at 20 °C, where the D and κ runs and the 1 M
  references are. This deviates from T4's "25 °C" for the 1 M box; the Yeh–Hummer correction needs η at the temperature
  of D.
- **Runs:**
  - EMC: four runs of 1 ns from three NPT ends.
  - 1 M: six runs of 1.5 ns from three NPT ends, two velocity seeds each.
  - Skip 50 and 100 ps; segments of 250 and 500 ps.
- **Plateau rule, fixed before the runs:** the time-decomposition method of Zhang, Otani and Maginn (2015), with t_cut
  where σ(t) > 0.4 η̄(t), and two exponentials whose times lie within the window. Bootstrap error over segments.
  - If τ₂ ends at the window's edge, η is a lower bound.
  - The analysis is tested on a Maxwell fluid: 3.02 ± 0.23 for 3.
  - Segment means are not subtracted, because centring biases η low (found by the test).
- **Validation first:** SPC/Fw at Wu 2006's conditions on the GPU (NVT, 300.2 K, 1.012 g/cm³), the same protocol.
  - Pass if |η − 0.75| ≤ 2·√(σ² + 0.01²), with 0.01 Wu's stated inaccuracy.
  - And if |η − 0.768| ≤ 2·√(σ² + 0.015²), against our CPU value.

**Amendment 2026-11-29 (agent viscosity, under the delegation), after V-3 (ADR 0020):**
- **Target:** the study's Nosé–Hoover target is T₀ − (2/3)·ΔT_half from V-3's `prediction.json`: 289.554 K for the
  1 M box, 294.121 K for EMC. The analysis uses T₀, velocities are stored every 1 ps, and T_com is checked. The volume
  is the mean volume of SC-1's 0.5 fs NPT runs.
  - Reason: at the old target the slow modes, which carry η, would sit 3.6 K (1 M) and 4.0 K (EMC) above T₀. With
    E_a ≈ 16 kJ/mol that is about 8 % on η, a third of T4's margin.
  - ADR 0020 is the project's transport protocol now.
- **τ stays 1 ps:** V-3 found no dependence on τ, and the water validation uses 1 ps.
- **The water validation keeps 300.2 K and 1 fs Nosé–Hoover.** It is compared with Wu's 1 fs run and with our CPU run
  of the same protocol, both of which carry the same integrator offset (+6.1 K on the slow modes at 1 fs, V-3).
- **It runs in double precision** (`run_water_gk.sh`). In mixed precision the package failed the model-identity check
  by 1.1·10⁻⁶ against 10⁻⁶ (energy 30293.716 against 30293.684 kJ/mol). The tolerance is not changed.
- **V-2's D are at the old target and the 1 fs volume.** Their Yeh–Hummer correction uses this η, with the state
  difference stated: `analyze.py` reports Lehnert's Arrhenius factor for 3.6 K.

What would change it:
- V-3 finding a thermostat effect on transport at τ = 1 ps;
- the water validation failing;
- the TDM fit hitting the window's edge for the 1 M box. Then the runs are made longer, not the rule changed.

## 8. Strain

**Decided 2026-11-28 by agent viscosity under the author's delegation: ε = 10⁻³** (OpenMM's own choice for its barostat
derivatives).

Reason: the measured minimum of the error.
- In double precision on water: 54 bar at 10⁻², 4.9 at 3·10⁻³, 0.60 at 10⁻³, 0.58 at 3·10⁻⁴ and 0.86 at 10⁻⁴.
- The 1 M box: 15.8, 1.3, 0.35 and 0.88 bar (REPORT §3).
- Smaller strains gain nothing in double precision and lose in mixed, where the noise grows as 1/ε.

## 9. Not changed, and for the author

- **The spec is unchanged.** The bridge now implements 0.1.1's columns. The side file is validation-only, behind an
  environment variable that the docker wrapper passes through.
- **Systems with constraints are refused** (E_UNSUPPORTED): the energy has no constraint virial. Rigid water would need
  the RATTLE virial.
- **Found on the way, not part of V-1:** the CPU engine removes the total momentum from package velocities at the start
  and the bridge does not. The two start states then differ by M V⊗V (about 10 bar of pressure in the test box). Only
  runs that start from package velocities are affected.
- **Branch `v1-bridge-pressure-tensor`** is local. Merging and pushing are the author's.
- **The sampling rule of §4** costs a factor of about 1.7 in GPU time against 4 fs. Whether the plateau value should be
  the criterion is the author's to decide.
- **The mixed-precision identity check** of the SPC/Fw package fails by a hair (1.1·10⁻⁶ against 10⁻⁶). With 0.01 nm
  displacements the stiff O–H bonds give large positive terms that largely cancel. Whether ADR 0012's energy tolerance
  should be relative to the total or to the sum of the magnitudes is the author's (ADR 0012).
