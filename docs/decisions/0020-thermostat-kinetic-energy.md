# 0020 — Temperature at 1 fs: what the thermostat holds decides the liquid's temperature (amends ADR 0017)

- **Status:** decided 2026-11-28 by agent "consistency" under the author's delegation ("let agents make the
  decision"); for the author's review. Amends ADR 0017, items 2–3. **Reviewed 2026-12-22: stays in force, item 2
  amended** (its target formula holds for a thermostat on the on-step kinetic energy only; Drude runs use another
  one). The open points below stay open. See the last section.
- **Corrected 2026-12-08** (item 5, arithmetic only): the D bias read "+6 to +9 %". That is the Arrhenius factor
  for 2.55 K, the shift Jo derived from Δt² scaling, not for the +3.4 K measured here. Found in V-6;
  `docs/research/summary_261207/build.py` computes the corrected range. No protocol or decision changes.
- **Evidence:** `studies/2026-11-28_v3-thermo-consistency` (task V-3; plan, predictions and analysis committed before
  the runs: 9b22a5d, 4b9b108), with `prediction.json`, `result.json` and `sc3_check.json`.

## Context

- With flexible X–H bonds at 1 fs, the molecule centres (the slow degrees of freedom that carry density, D and η)
  run warmer than the displayed temperature. SC-1 saw this as a configurational temperature, +3.7 ± 0.5 K.
- **Mechanism.** Velocity Verlet samples its shadow Hamiltonian. Its on-step kinetic temperature is lower than
  that of the slow modes, T*, by (2/3)·ΔT_half, where ΔT_half = Δt²⟨Σ F²/(4m)⟩/(N_dof k) is the half-step minus
  on-step kinetic temperature (V-3 README, "Why"). The engine's and the bridge's Nosé–Hoover chain holds the
  **on-step** kinetic energy at T₀ (with constraints only since ucmd-engine#28, see 2026-12-28 below). So the slow modes sit at T₀ + (2/3)·ΔT_half, which is +3.6 K in the 1 M box,
  +4.0 K in EMC and +6.1 K in water at 1 fs.
- **Measured (V-3, 1 M M1 box, molecule-centre kinetic temperature from stored velocities):**

  | arm | T_com − T_on (K) | prediction (K) |
  |---|---|---|
  | NHC τ 0.025 / 0.1 / 1 ps, 1 fs | 3.00 ± 0.31 / 3.40 ± 0.24 / 3.75 ± 0.33 | 3.60 |
  | NVE, 1 fs (no thermostat, no barostat) | 4.56 ± 0.32 | 3.57 |
  | NHC τ 0.1 ps, 0.5 fs | 1.72 ± 0.29 | 0.88 |
  | Langevin BAOAB γ 1 ps⁻¹, 1 fs | T_com − T₀ = +0.22 ± 0.32; T_on − (T₀ − ΔT_half) = +0.08 ± 0.10 | 0; 0 |
  | Langevin BAOAB γ 0.1 ps⁻¹, 1 fs | T_com − T₀ = −0.51 ± 0.40; T_on − (T₀ − ΔT_half) = +0.26 ± 0.30 | 0; 0 |
  | NHC τ 0.1 ps, target T₀ − (2/3)ΔT_half, 1 fs | T_com − T₀ = +0.50 ± 0.49 | 0 |

  - **The coupling strength plays no part:** −0.23 ± 0.16 K over τ = 0.025–1 ps, the inverse-variance mean of the
    residual against the prediction.
  - **The offset needs no thermostat** (NVE).
  - **What sets where the liquid sits is the definition of temperature the thermostat uses:** on-step kinetic energy
    (Nosé–Hoover) or the mid-step O step (BAOAB).
  - D per species (`ucmd-analyze diffusion`, 1 ns per arm) is the same for NHC at any τ and for NVE within about
    8 %. Both BAOAB arms (γ 1 and 0.1 ps⁻¹) are 15–25 % lower than Nosé–Hoover with the slow modes at the same
    temperature (shifted target). That is friction, and perhaps partly the noise of 1 ns runs at γ 0.1 ps⁻¹.
- **The density follows without a free parameter:** ρ(0.5 fs) − ρ(1 fs) predicted +0.233 % (1 M) and +0.314 %
  (EMC), against SC-1's measured +0.227 ± 0.039 % and +0.308 ± 0.030 %.
- **Thermostat–barostat interplay (the author's question):**
  - OpenMM's MonteCarloBarostat accepts moves with the target T₀ and does not scale velocities (checked in 8.6.1;
    the GPU image runs 8.5, where SC-3's GPU result agrees with this, not checked directly). With the slow
    modes at T*, it holds the true pressure at P₀ + ρ_mol k (T* − T₀): +3.8 bar in the 1 M box and +28 bar in water
    at 1 fs.
  - SC-3's water arms confirm it, predicted before the result was read: GPU − CPU-molecular +0.0013 predicted,
    +0.0017 ± 0.0006 g/cm³ measured. CPU atomic − CPU molecular: +0.0057 predicted, +0.0052 measured.
  - The CPU's molecular C-rescale uses the centre-of-mass kinetic energy, which is at T*, so it has no such term.
- **Open, not resolved:** NVE at 1 fs and NHC at 0.5 fs exceed the prediction by about +1 K each (3σ by their block
  errors). The six NHC and NVE arms scatter 2.07× more than those errors allow (χ² 21.4 for 5 degrees of freedom).
  With the errors scaled, all six agree, and the mean residual is +0.17 ± 0.27 K. SC-1's density shift fits the
  prediction (0.233 against 0.227 ± 0.039 %) better than it fits the measured 0.5 fs temperature (0.15 %). The
  decisions below do not rest on the 0.5 fs value.

## Decision

1. **Statics** (density, ΔH_vap, structure, Γ), at 1 fs: **Langevin BAOAB, γ = 1 ps⁻¹, with the MonteCarloBarostat**
   (CPU: C-rescale). Its slow modes sit at T₀, and the barostat's T₀ is then the right temperature.
   - The displayed (on-step) temperature reads T₀ − ΔT_half, about 287.8 K for 293.15 K. That is expected, not an
     error; studies say so and check T_com where it matters.
   - The liquid and the gas phase of ΔH_vap use the same scheme. SC-7's gas phase is BAOAB already; its liquid was
     1 fs Nosé–Hoover. So its 53.17 kJ/mol is 1.39 kJ/mol low: Δt² from its own 0.5 fs value (54.21) gives
     54.56 ± 0.05 kJ/mol (`dhvap_dt0.py`).
   - Density test (criterion C6, three starts, 2.5 ns each): **1.19822 ± 0.00036 g/cm³**. That is +0.330 ± 0.042 %
     above 1 fs Nosé–Hoover (predicted +0.31 %) and +0.027 ± 0.047 % from the Δt → 0 extrapolation of SC-1. Both
     parts pass: BAOAB at 1 fs gives the Δt → 0 density at the cost of 1 fs.
2. **Transport** (D, η, κ, t₊): NVT at the mean volume of a statics NPT run, **velocity Verlet with the global
   Nosé–Hoover chain, τ = 0.1 ps as Lehnert, target T_set = T₀ − (2/3)·ΔT_half**.
   - ΔT_half is measured on ≥ 20 frames with forces of the same system at the same step (1 M M1 box at 1 fs:
     T_set = 289.554 K for 293.15 K).
   - Every production run stores velocities (every 1 ps). T_com must be T₀ within 2 SE or 0.5 K; otherwise the run is
     flagged.
   - The analysis uses T₀ (`ucmd-analyze … --temperature-K 293.15`), never the thermostat target.
   - No barostat with a shifted target: the MonteCarloBarostat would take T_set.
   - Test (criterion C5, arm `nhc-shift`, 1 ns): the molecule centres at **293.65 ± 0.49 K** (pass), against 296.5 K
     with the target at T₀.
   - Langevin is not used for transport: friction lowers D (above).
3. **ADR 0017's band shrinks.** For statics it is replaced by the BAOAB result, for transport by the target shift.
   ADR 0017 item 4, the final model's 0.5 fs check, stays, as a check of these protocols.
4. **Comparisons with Lehnert's model numbers** keep in mind that their protocol (velocity Verlet at 1 fs,
   Nosé–Hoover on the on-step kinetic energy, flexible bonds) carries the same +3.4 K on the slow modes.
5. **One bias row** for the summary (Jo, section 2) instead of two:
   - "time step 1 fs with flexible X–H bonds and an on-step thermostat: slow modes +3.4 ± 0.2 K (1 M box; theory
     +3.6 K; coupling part −0.2 ± 0.2 K)";
   - that is density −0.33 ± 0.04 % (measured against BAOAB), D +8 to +13 % at Ea 16–25
     kJ/mol (exp(Ea ΔT/(R T²)) − 1 at 293.15 K; first written +6 to +9 %, corrected 2026-12-08), and η low
     accordingly;
   - at 0.5 fs it is +1.7 ± 0.3 K (theory +0.9 K, open);
   - it is removed by the protocols above.

## Not decided here (author)

- X–H constraints as a model variant (E2.5 §6 Q2 keeps production flexible). V-3's exploratory arm X, Nosé–Hoover:
  T_com − T_on = 1.09 ± 0.34 K at 1 fs and 5.14 ± 0.57 K at 2 fs (formula 1.31 and 5.41 K). At 2 fs constraints would
  need BAOAB or a shift as well.
- A thermostat that holds (2/3)·K_half + (1/3)·K_on, unbiased at O(Δt²), as an engine and bridge option. It is an
  operator change (invariant 10 holds); it would replace the target shift.

## Consequences

- **Cost:** none for statics. At the same step and the same output, BAOAB ran at 120–135 ns/day against 108–110 for
  Nosé–Hoover on the GPU. Transport runs store velocities, about 85 MB per ns for the 1 M box.
- **Numbers move:**
  - The 1 M M1 density at 1 fs is 1.1982 g/cm³, not 1.1943 (+0.33 %).
  - Earlier 1 fs Nosé–Hoover results (T2, the scan, the pilot) keep their labels and carry the +3.4 K band, as ADR
    0017 says. SC-4's 0.5 fs points sit about +0.08 % below Δt → 0.
  - The summary's successor (V-6) restates them against experiment.
- **The SC-3 water "DIFFERENT"** (CPU against GPU) is this thermostat–barostat term, not a code difference.

## What would change it

- A later check finds BAOAB's density off the Δt → 0 value for another system (ADR 0017 item 4, the final model).
  Then statics go to 0.5 fs with that system's band.
- A production run fails the T_com check. Then the shift is calibrated on the measured T_com instead of the formula,
  and so it is if the 0.5 fs excess (+0.8 ± 0.3 K over the formula) proves real.
- The engine gains the (2/3)·K_half + (1/3)·K_on thermostat. It replaces the target shift.

## Review of 2026-12-22

**Reviewed and amended 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21;
open to overrule.** Verdict: **stays in force; item 2 amended** as follows.

**Practice agrees:**
- The Gruber campaign ([gruber-campaign.md](../design/gruber-campaign.md) §6.1) and the M1 control of set A1
  (`studies/2026-12-21_gruber-m1-control-A1`, README §2 and §4) use this protocol: BAOAB with the barostat for statics;
  for transport, the Nosé–Hoover chain with the lowered target and the T_com check.
- T_com lay within 0.5 K of T₀ in every transport run checked so far (V-1, the studies of 12-13 and 12-16;
  [forcefield-diagnosis-2026-12-21.md](../research/forcefield-diagnosis-2026-12-21.md), engine row).
- The Green–Kubo runs use τ = 1 ps (V-1 design). That agrees with V-3: the coupling strength plays no part.

**Amendment of item 2: the target depends on which kinetic energy the thermostat holds.**
- T₀ − (2/3)·ΔT_half is right for a thermostat on the **on-step** kinetic energy: the engine's Nosé–Hoover chain, and
  the bridge's own (`integrators.py`, the engine's splitting as a CustomIntegrator).
- A thermostat on the **half-step** kinetic energy needs **T₀ + (1/3)·ΔT_half**. The half-step temperature lies ΔT_half/3
  above the slow modes (V-3 README, "Why", item 1).
- Measured for OpenMM's `NoseHooverIntegrator` (a "middle" leapfrog scheme) in
  [the EMC cross-check](../../studies/2026-12-21_emc-openmm-crosscheck/README.md) §7, on a toy liquid: T_com
  293.39 ± 0.61 K against 293.2 K expected. The author approved that target for that arm on 2026-12-21.
- The T_com validity check (within 2 SE or 0.5 K of T₀) is unchanged, and so is the rule that the analysis uses T₀.

**Consequence for Drude runs (not measured yet):**
- The bridge runs Drude packages only with OpenMM's `DrudeNoseHooverIntegrator` or with velocity Verlet; it refuses
  Langevin (`openmm_backend.py`). In OpenMM 8.6.1 that integrator is a subclass of `NoseHooverIntegrator`, with the same
  middle leapfrog scheme.
- So for Drude packages, item 1 (BAOAB for statics) is not available, and item 2's formula has the wrong sign. The pair
  centres are expected at target − ΔT_half/3, not at target + (2/3)·ΔT_half.
- Before the campaign's Drude runs, set the targets of NPT and NVT, and the temperature the barostat takes, from the
  T_com measurement at the anchor that gruber-campaign.md §6.1 already requires. Do not set them from item 2's formula.

**Still open (unchanged from the context above):**
- NVE at 1 fs and NHC at 0.5 fs exceed the prediction by about +1 K each (3σ by their block errors).
- The six NHC and NVE arms scatter 2.07× more than their errors allow (χ² 21.4 for 5 degrees of freedom).

Nothing since 2026-11-28 has resolved either point. The decisions still do not rest on the 0.5 fs value.


## 2026-12-27: what a configurational thermometer reads (task RV-5)

Added by Claude Opus 5.6 under the author's delegation; open to overrule. No decision, target or number above changes.

- **Molecule centres read T\*.** SC-1's configurational temperature is that of molecule-centre translation
  (`docs/research/water-pressure/tconf.py`). The bonds inside a molecule drop out of it, so to O(Δt²) it is T\* plus a small
  term from the forces between molecules. Like the rest of this ADR, this assumes one T\* for all modes of the shadow
  Hamiltonian. The measured +3.7 ± 0.5 K against the predicted +3.6 K agrees with it.
- **It does not hold for any choice of coordinates.** A single harmonic mode reads T_on/(1 − ω²Δt²/4), which is exactly the
  half-step temperature, T\* + ΔT_half/3.
- **Check:** `docs/research/timestep/conf_thermometer.py` (derivation in its header). On a harmonic ring of molecules with
  ω_bondΔt = 0.6, the centres read T\* + 0.06 %, T_half is T\* + 1.7 %, and a thermometer over all atoms reads T\* + 3.2 %.
- **Not checked:** the size of the small term in the real 1 M box, and an anharmonic system of many particles.
- RV-5 had proposed "measured, not derived". That came from the harmonic mode alone and is not used.

## 2026-12-28: runs with constraints before ucmd-engine#28

Added by Claude Opus 5.6 under the author's delegation; open to overrule. No decision, target or number above changes.

- **"The chain holds the on-step kinetic energy at T₀" was true only without constraints.** With constraints, the chain and
  CSVR counted velocities along the constraints that RATTLE removed afterwards. The on-step temperature then settled at
  T₀ − ΔT_c/2, with ΔT_c = Δt²⟨Σ g²/(4m)⟩/(N_dof k) and g the constraint forces ([E2.5 §7](../design/E2.5.md)).
- **Fixed in ucmd-engine#28** (merged 2026-12-27): RATTLE now also acts before the thermostat's second half step. With that
  version or a later one, item 2's target formula also applies to runs with constraints.
- **Older runs with constraints** were colder throughout, by the same amount in T_on and T_com; T_com − T_on is not affected.
  On record: V-3's arm X (about 0.1 K at 2 fs, estimate) and the cancelled NaCl run in rigid SPC/E.
- **Not affected:** runs without constraints, so every M1 run with flexible bonds, and Langevin BAOAB.
