# 0032 — Gas phase for Drude packages: Born–Oppenheimer dynamics with Langevin BAOAB (amends ADR 0020)

- **Status:** accepted. **Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-31).** The author accepted
  the draft as written, Q32.1–Q32.4 included: option (b); the tolerance 10⁻³ kJ/mol/nm and the cap of 100 iterations;
  the machine-profile key until the spec key of item 4 exists; the two ΔH_vap corrections of item 5 as separate rows,
  and check C before an R1 verdict. Check B passed on 2026-12-31 (#193). The spec key itself is a later spec change. Written
  2026-12-30 by Claude Opus 5.5 (`claude-opus-5-5`) for the fix "drude-gas" (proposals A §1–§2 and B §2 step 3 of
  2026-12-22). Amends ADR 0020 item 1 for Drude packages. Adds one exception to the decision of 2026-12-22
  ([delegated-2026-12-22.md](delegated-2026-12-22.md), B1) that Drude packages run only with OpenMM's
  `DrudeNoseHooverIntegrator`: a non-periodic package (one molecule in the gas phase) may run Born–Oppenheimer dynamics.
- **Context:**
  - ΔH_vap = ⟨U_gas⟩ − ⟨U_liq⟩/N + RT needs the energy of one molecule in the gas phase. For fixed-charge models the CPU
    engine provides it: one molecule, non-periodic, direct Coulomb, Langevin BAOAB at 1 fs, γ = 5 ps⁻¹, 10 ns, three
    seeds (`studies/2026-11-27_emc-dhvap-baseline`, `studies/2026-11-27_dmc-dhvap-calibration`).
  - No polarizable model can get a ΔH_vap today. The engine refuses Drude dynamics (`refuse_drude`). The bridge runs
    Drude packages only with `DrudeNoseHooverIntegrator` or NVE and refuses Langevin. C0 leaves ΔH_vap out for this
    reason (its README §4), and R1's neat-solvent gate (forcefield-iteration.md §4, gate 2; T7: ±1 kJ/mol) needs it.
  - ADR 0020's lesson: what the thermostat holds decides the temperature of the sampled configurations. ΔH_vap
    subtracts two phases, so both must sample at the same temperature. Item 1 achieves that for fixed-charge models
    with one scheme (BAOAB) in both phases. A Drude liquid cannot use BAOAB: it runs `DrudeNoseHooverIntegrator`, with
    targets from the anchor's T_com (ADR 0020, review of 2026-12-22).

## What the bridge does today (checked 2026-12-30)

The bridge (ucmd-engine a404a1d) runs a non-periodic, single-molecule Drude package with `DrudeNoseHooverIntegrator`
through `ucmd run` (engine eb50e42). Test: one EC of the bridge's fixture `drude-ec2-lipf6` (10 atoms, 6 Drude
particles, OPLS&Pol charges and polarizabilities), direct Coulomb, 298.15 K, Drude particles at 1 K, 2000 steps on OpenMM's Reference
platform. Conformance with the engine 1.5·10⁻¹⁵ (energy) and 7·10⁻¹⁶ (forces); Drude temperature 0.5–1.8 K; largest
core–Drude distance 0.0026 nm. Nothing breaks. What it does not give:

1. **No ergodic thermostat.** Langevin is refused, and a Nosé–Hoover chain on one small molecule is not known to be
   ergodic. Seeds average over start velocities, not over the parts of phase space a trajectory never reaches.
2. **No temperature check.** The thermostat holds the half-step kinetic energy, so the slow modes are expected at the
   target − ΔT_half/3 (ADR 0020 review). One molecule has no T_com to calibrate the target against.
3. **Cosmetic:** OpenMM warns that `DrudeNoseHooverIntegrator` has no centre-of-mass remover (gone with
   `remove_com_every > 0`). The `conserved_energy_kjmol` column wanders by ±3 kJ/mol on one molecule, because OpenMM's
   velocities of this integrator are not on-step.

## Options

| | (a) bridge, `DrudeNoseHooverIntegrator`, many seeds | (b) Born–Oppenheimer: Drude particles relaxed every step, Langevin BAOAB on the atoms | (c) Drude dynamics in the CPU engine (POL-D3e) |
|---|---|---|---|
| temperature of the configurations | slow modes at target − ΔT_half/3; one molecule has no T_com, so the target cannot be set as in the liquid | T₀, as the fixed-charge gas phase (ADR 0020 item 1); harmonic modes exact at any step | depends on the scheme chosen |
| ergodicity | not shown; needs an ergodic reference to be tested, which is (b) | Langevin: ergodic | Langevin possible |
| scheme as the liquid | **yes**: the integrator offset of stiff modes cancels (below) | no: the liquid's offset must be corrected or measured (below) | no |
| Drude temperature as the liquid | yes (1 K) | no: 0 K, a computable offset (below) | either |
| fixed-charge molecule through the same path | no (the bridge runs fixed-charge packages with its own Nosé–Hoover chain) | yes: without Drude particles it is the BAOAB of the existing gas phase | yes |
| cost per 10 ns, one carbonate, one core | ≈ 1 force evaluation per step (exists) | ≈ 5–9 force evaluations per step; 1.2–1.6 h (measured, Evidence) | weeks of work; design gate |
| what changes | nothing | bridge (new integrator, opt-in); profile key until a spec key exists | `ucmd-md` operators, checkpoint format, design document and ADR (invariant 10) |

**Recommended: (b).** It is the only option whose configurations are known to be canonical at T₀, it can be tested
against the existing fixed-charge gas phase, and it costs hours of CPU, not engine work. (a) keeps the liquid's scheme
but rests on an ergodicity nobody can check without (b). (c) stays the long-term route (POL-D3e); it would take over
this protocol unchanged.

## Decision

1. **Protocol for U_gas of a Drude package.** One molecule, non-periodic, direct Coulomb, as the fixed-charge gas
   phase: Langevin BAOAB at 1 fs, γ = 5 ps⁻¹, T₀, three seeds × 10 ns, the first 0.5 ns skipped. The Drude particles
   are massless in effect: before every force kick they are moved to the minimum of the energy at fixed atoms, until
   the norm of the forces on all Drude particles is below `drude_scf_tolerance_kjmol_nm`. Each atom moves with its
   full mass. U_gas is the energy on this Born–Oppenheimer surface.
2. **Where it runs.** In the bridge, on OpenMM's Reference platform (CPU; no GPU), as a `CustomIntegrator`: BAOAB,
   with a preconditioned conjugate-gradient relaxation of the Drude particles after the second drift. Only the force
   terms that depend on a Drude position are evaluated during the relaxation; for a non-periodic package the pair
   kernels are evaluated as explicit pair lists (the same expressions, about ten times faster on the Reference
   platform). The start-up conformance check runs on exactly this system. A relaxation that does not converge within
   the iteration cap (bridge option `--drude-scf-max-iterations`, default 100) stops the run with an emergency
   checkpoint (invariant 7).
3. **Interim configuration, until the spec has a key.** The machine profile's `[backend]` table gets
   `drude_dynamics = "scf"` (default `"extended"`, today's behaviour) and `drude_scf_tolerance_kjmol_nm`; `ucmd run`
   passes them to the bridge (`--drude-dynamics scf --drude-scf-tolerance …`). Without the key every run is as before.
   The bridge refuses the mode for periodic packages, barostats, constraints, the Nosé–Hoover thermostat,
   `remove_com_every > 0` and mixed or single precision, and records it in the run log, the trajectory's backend attributes and the checkpoint (a
   restart in the other mode is refused). Spec 0.2.0 requires `[drude] temperature_K` and `friction_per_ps` with a
   Langevin thermostat; the SCF mode does not use them, and the run log says so.
4. **Spec change this needs (proposed, not made):** `[drude]` gets `dynamics = "extended" | "scf"` (default
   `"extended"`) and, with `"scf"`, `scf_tolerance_kjmol_nm` (> 0, required); with `"scf"` the keys `temperature_K`,
   `tau_ps`, `friction_per_ps` and `max_distance_nm` are not allowed. The thermo column `drude_temperature_K` is 0 in
   that mode. A backend that cannot run it refuses (`E_UNSUPPORTED`). Version 0.3.0 (it adds physics, ADR 0026 point
   5). The profile key goes away once a reader of that version exists.
5. **ΔH_vap of a Drude model** is U_gas from item 1 against a liquid run with `DrudeNoseHooverIntegrator` whose T_com
   is T₀ within 0.5 K or 2 SE (ADR 0020 review), with two corrections reported as separate rows, never folded in
   silently:
   - **Drude temperature.** The liquid's Drude oscillators at T_D hold about (3/2) k_B T_D of potential energy each
     (harmonic estimate); the gas has none. Subtract (3/2) n_D k_B ⟨T_D⟩ per molecule from ⟨U_liq⟩/N, with ⟨T_D⟩ from
     the liquid's `drude_temperature_K`. EMC (7 Drude particles) at 1 K: 0.087 kJ/mol.
   - **Integrator offset of stiff modes.** At its slow-mode temperature a deterministic Verlet-type scheme samples a
     harmonic mode of frequency ω with ⟨U⟩ = (k_B T/2)(1 + ω²Δt²/12) (derivation below); BAOAB samples it exactly.
     Per molecule the liquid then holds δ = (1/6) N_dof k_B ΔT_half more than the gas (ΔT_half per ADR 0020, measured
     in the liquid with forces). EMC at 1 fs: ΔT_half ≈ 6.0 K (ADR 0020: (2/3)ΔT_half = +4.0 K), N_dof = 45, so
     δ ≈ 0.37 kJ/mol, which raises ΔH_vap by that much. This is a harmonic estimate and must be measured before an R1
     verdict on ΔH_vap (check C below).
6. **Amendment of ADR 0020 item 1, for Drude packages only:** "the liquid and the gas phase use the same scheme"
   becomes "the liquid and the gas phase sample the slow modes at the same temperature, and the stiff-mode offset of
   item 5 is measured and stated". Fixed-charge packages keep item 1 as it is.

## Derivation of the stiff-mode offset

Velocity Verlet on a harmonic mode conserves I = p²/2m + (1 − ω²Δt²/4) kx²/2, and its modified Hamiltonian is
H̃ = c·I with c = θ/(ωΔt (1 − ω²Δt²/4)^½), cos θ = 1 − ω²Δt²/2, so c ≈ 1 + ω²Δt²/6. A thermostatted liquid is
canonical in H̃ at a shadow temperature T*, so ⟨kx²/2⟩ = k_B T*/(2c(1 − ω²Δt²/4)) ≈ (k_B T*/2)(1 + ω²Δt²/12). Slow
modes (ωΔt → 0) are at T*, which is what T_com measures; the leapfrog "middle" placement of the thermostat gives the
same ⟨U(x_n)⟩. BAOAB samples the configurations of a harmonic mode exactly at its target, at any step (Leimkuhler &
Matthews 2013, Appl. Math. Res. Express, cited from memory, not in ../Lit; checked numerically here: ⟨U⟩/(k_B T/2) =
1.0003, 0.9998, 0.9999 at ωΔt = 0.3, 0.6, 1.0, against 1.0076, 1.032, 1.103 from the formula above).
Summed over modes, Σ (ω²Δt²/12)(k_B T/2) = (Δt²/24) Σ ω² k_B T = (Δt²/24)⟨Σ F²/m⟩ = (1/6) N_dof k_B ΔT_half. A rough
mode sum over EMC (8 C–H stretches near 3000 cm⁻¹, about 16 bends near 1450 cm⁻¹, the rest lower) gives 0.45 kJ/mol,
the same size. Consistent, not a proof: the 1 fs − 0.5 fs difference of SC-1's EMC liquid energy, 1.04 kJ/mol, has room
for 3 K of slow-mode heating (ADR 0020: +4.0 K at 1 fs, +1.0 K at 0.5 fs) plus 0.28 kJ/mol of this term; the heat
capacity is not known well enough to separate the two.

## Evidence

Prototype of 2026-12-30 (scratch, before the implementation): one EC of the fixture on OpenMM's Reference platform,
1 fs.

- The Drude relaxation is badly conditioned: the eigenvalues of the Drude Hessian divided by the spring constant span
  0.24–1.84 (Thole coupling at full weight on bonded pairs), so a plain fixed-point iteration x_D ← x_D + F_D/k
  converges by only 0.82 per iteration. Conjugate gradients with the spring constant as preconditioner converge in
  10–13 iterations from a first-order prediction of the Drude positions.
- OpenMM's own `DrudeSCFIntegrator` (leapfrog, no thermostat) takes 16 ms per step here.
- One full force evaluation: 332 µs with the pair kernels as `CustomNonbondedForce`, 28 µs as explicit pair lists
  (energies equal to the last bit on the Reference platform). The CPU platform takes 130–180 µs per evaluation on
  systems this small.

Implementation (ucmd-engine branch `claude/fix-drude-gas-phase`, `validation/drude-gas/REPORT.md`, CPU only):

- Relaxation from a second-order prediction: 10.7–11.0 iterations on average, at most 14 (EC, EMC and DMC of R0).
  One core: 146–209 ns/day for these molecules, i.e. 1.2–1.6 h per 10 ns; the fixed-charge EMC through the same
  path 2 100 ns/day.
- NVE on the Born–Oppenheimer surface (EC₂–Li⁺–PF₆⁻ cluster): σ_E/σ_K = 1.14·10⁻³ at 0.5 fs and 2.5·10⁻⁴ at 0.25 fs
  (ratio 4.6, second order), the same with the tolerance at 10⁻⁵ as at 10⁻³; the extended system gives 1·10⁻³ and
  2.4·10⁻⁴.
- BAOAB, one EC, 298.15 K, 80 ps: configurational temperature on the Born–Oppenheimer surface 299.2 ± 4.0 K (the
  full-step kinetic temperature 296.5 K, BAOAB's known velocity bias).
- Conformance with the engine's single point ≤ 2.7·10⁻¹⁵ (energy) and 1.0·10⁻¹⁵ (forces); `ucmd singlepoint` at the
  bridge's relaxed positions finds the Drude forces below the tolerance.
- Fixed-charge EMC through this path, 3 × 1.5 ns: −21.97 ± 0.09 kJ/mol against the CPU engine's −21.84 ± 0.03
  (1.4 combined SE).

## Checks

- **A, on CPU, before the first use (unit tests; done, Evidence):** energies at fixed positions equal `ucmd singlepoint`; the
  relaxation reaches the minimum that OpenMM's L-BFGS finds; NVE energy conservation of second order in Δt; the
  configurational temperature of a short BAOAB run at T₀; a package without Drude particles runs the same trajectory
  as the bridge's plain BAOAB.
- **B, CPU queue:** fixed-charge EMC through this path against the CPU engine's −21.84 ± 0.03 kJ/mol (three seeds ×
  10 ns), then R0 EMC and DMC (OPLS&Pol, the C0 molecules) for C0's missing ΔH_vap. **Run 2026-12-31** (CPU queue jobs
  `j20261230-212445-d228` and `-70d0`, author's go 2026-12-30; ucmd-engine `validation/drude-gas/REPORT.md` §5):
  **passes.** Fixed-charge EMC −21.858 ± 0.045 kJ/mol, 0.32 combined SE from −21.84 ± 0.03. R0 EMC −86.091 ± 0.022
  and R0 DMC −54.634 ± 0.031 kJ/mol (⟨U_gas⟩, SE ≤ 0.05 as required), with no failed relaxation in 9·10⁷ steps
  (9.96 and 10.65 SCF iterations on average for DMC and EMC, at most 13). No ΔH_vap is formed here: the liquid half, with the
  corrections of item 5 or with a liquid run at the gas phase's integrator and time step, is task BW-1.
- **C, GPU, before an R1 ΔH_vap verdict:** the stiff-mode offset of item 5, measured on a fixed-charge twin liquid:
  OpenMM's `NoseHooverIntegrator` with T_com at T₀ against BAOAB at T₀, same box, ⟨U⟩/N compared with δ.

## Questions for the author

- **Q32.1** Option (b) for the gas phase of Drude packages, with (a) and (c) as described?
- **Q32.2** The tolerance 10⁻³ kJ/mol/nm (norm of all Drude forces) and the cap of 100 iterations, proposed defaults
  (NVE: the tolerance adds no measurable error at 10⁻³, Evidence)?
- **Q32.3** The interim machine-profile key until the spec key of item 4 exists, and the spec change itself?
- **Q32.4** The two ΔH_vap corrections of item 5 as separate, reported rows, and check C before an R1 verdict?

## What would change it

- Check C finds the stiff-mode offset of the liquid far from δ: then the liquid's ⟨U⟩ is taken at Δt → 0 (0.5 fs and
  1 fs runs), as SC-7's correction did.
- The engine gains Drude dynamics (POL-D3e): the protocol moves there unchanged.
- (a) is shown ergodic on one molecule against (b): it could replace (b) where the same scheme matters more than cost.
