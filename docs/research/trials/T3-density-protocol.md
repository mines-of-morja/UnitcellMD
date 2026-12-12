# T3 — transport at the model's density (NPT) or at the measured density (NVT)

## Why it is contested

Our boxes come out 2.2 % denser than Landesfeind's fit (1.202 against 1.176 g/cm³ at 1 M, 25 °C;
the fit is read once, by Jo's agent). Many electrolyte MD studies run NVT at the measured density;
Lehnert runs NPT. NVT at the measured density removes a known error at the cost of a non-zero
pressure; NPT keeps the model self-consistent.

## Plan (fixed 2026-11-21; runs wait for the second reading of the Landesfeind SI)

- **Systems:** the T2 winner, 1 M, 20 °C. (a) NPT as in T2. (b) NVT at ρ_exp(1 M, 20 °C) from the
  Landesfeind fit, started from (a)'s last frame rescaled. Two replicas each, 10 ns, last 8 ns.
- **Measured:** mean pressure of (b); D of Li⁺, PF₆⁻, EC, EMC; first-shell composition.

**Decision rule** (transport is reported, not used to choose):

1. If D changes by less than 2 combined SE between (a) and (b): the density error does not matter
   for transport at our precision; production stays NPT.
2. If it changes by more: the density error is a force-field defect. It is fixed on the fit side
   (strategy M2, LJ refit to ρ and ΔH_vap), production stays NPT with the fixed model, and the NVT
   results are reported as a sensitivity bound. NVT at an imposed density is not adopted, because it
   hides the defect instead of fixing it.

**Amendment 1 (2026-11-25, no run of this trial started; author: "apply the corrections"):**

- "Why it is contested" compares the wrong number. 1.202 g/cm³ is the *nominal* density of the start box, 47 ion
  pairs at exactly 1.0 M. It is neither measured nor the NPT density of our model, and it was set against 25 °C.
- The NPT densities of T2 at 20 °C are 1.184 (M0) and 1.195 (M1) g/cm³, +0.2 % and +1.1 % against the Landesfeind fit
  at 1 M, 20 °C (1.182). **The defect this trial can see is +1.1 % (M1), not 2.2 %.** T3's two states
  therefore lie closer together, and a difference in D is harder to resolve than the plan assumed.
- The second reading of the Landesfeind SI is done (SC-8, [reading](../landesfeind-density/README.md)) and
  agrees. It puts the uncertainty of the reference at about ±0.6 %.
- The plan and the decision rule are unchanged.

**Amendment 2 (2026-12-07, no arm (b) run started; author: "Jo's saving", issue #8):** arm (a) is V-2's 1x NVT runs;
only arm (b) runs. Proposed by Jo in #8 (2026-12-05).

- **Arm (a):** the three NVT runs of `studies/2026-11-28_box-size-1M-nvt1x` (task V-2).
  - M1, 1 M, 20 °C, packings 20261124–26 (T2's), 10 ns at 1 fs, Nosé–Hoover chain τ 0.1 ps at T₀, `ucmd` 2ea7e82.
  - Volume: the mean of the last 1 ns of the scan's 5 ns NPT runs on the same packings, i.e. the model's own density
    under this protocol, 1.1937–1.1949 g/cm³ (`docs/research/finite-size/v2.json`, `density_npt`).
  - **Differs from the plan's arm (a):**
    - NVT at the NPT volume instead of NPT;
    - three runs instead of two;
    - 9.5 ns analysed instead of the last 8 ns.
    - That is the field's protocol (Lehnert and Hou run NVT at the model's NPT density) and Lehnert SI S1.1's.
- **Arm (b):** `studies/2026-12-07_t3-density-nvt`, three runs.
  - Start: the last frame of each arm (a) run, scaled isotropically to **1.1817 g/cm³**. That is Landesfeind 2019
    Eq. S1 as printed at 1 M and 20 °C (SC-8 reading).
  - Box edge 4.283 → 4.298 nm (+0.35 %; `make_packages.sh`, `tools/study/package_from_run.py --density-g-cm3`).
  - Then arm (a)'s protocol unchanged: same engine build, thermostat, step, cutoff, PME and output. Seed 20261207.
- **The thermostat stays at T₀ in both arms, against ADR 0020.**
  - ADR 0020 (2026-11-28) would set transport runs to T₀ − (2/3)ΔT_half. V-2 predates it.
  - Both arms therefore carry the same +3.4 K on the slow modes, which cancels in the difference. Switching arm (b)
    alone would mix a temperature change into the density change (trials rule 3).
  - The absolute D of both arms carry ADR 0020's band (+8 to +13 %; first written +6 to +9 %, corrected 2026-12-08).
- **The reference's own uncertainty:**
  - At 1.1817 g/cm³ the box's 47 ion pairs are 0.983 mol/L.
  - Eq. S1 evaluated self-consistently at that composition gives 1.1800 g/cm³ (−0.14 %), well inside the
    reference's ±0.6 % (SC-8).
  - The plan's value is kept.
- **Analysis** (`T3/t3_analyze.py`, tests `T3/test_t3_analyze.py`):
  - Per run, V-2's estimator unchanged (`studies/2026-11-28_box-size-1M/analyze.py`, `run_metrics`): 0.5 ns skipped,
    then D of Li⁺, PF₆⁻, EC, EMC from the barycentric self-MSD over lags 0.5–2.5 ns.
  - Per arm: mean ± SE over the three runs. Per species: ΔD = D(b) − D(a), with the combined SE √(SE_a² + SE_b²).
- **How the rule reads for four species** (the plan does not say):
  - **rule 2 if any species changes by more than 2 combined SE;**
  - rule 1 only if none does.
  - "Does not matter" is the claim that must hold for every species, so this is the strict reading.
- **Reported, not used:**
  - the mean pressure of both arms;
  - density and temperature over the analysed part;
  - first-shell contacts per Li⁺ within 0.28 nm (EC and EMC carbonyl O, PF₆⁻ P; `ucmd-analyze shell`, as T2);
  - κ_NE.
- **Predictions, before the runs:**
  - **Pressure** of arm (b) below arm (a)'s (+15 bar in run s1, `status.json`). With a bulk modulus of order 1 GPa
    (Jo's order-of-magnitude assumption), about −100 bar.
  - **D** higher in arm (b). Jo's linear extrapolation of V-3 and SC-1 gives 20–30 %, with linearity assumed.
- **Resolution:**
  - V-2's per-arm SE is 1.1–3.2 % of D (PF₆⁻ 1.1, EMC 1.7, Li⁺ 2.8, EC 3.2 %).
  - The combined SE is then about 1.5–4.5 %, so 2 combined SE resolves a change of 3–9 %.
- **Disclosed:**
  - arm (a)'s results were known when this was written (V-2's Result table: D Li⁺ 4.54 ± 0.13, PF₆⁻ 8.52 ± 0.09,
    EC 14.49 ± 0.46, EMC 9.05 ± 0.16 × 10⁻¹¹ m²/s);
  - no arm (b) run, package or number existed.
- **Run length (trials rule 6):** 10 ns as V-2 decision 3. Fit lags up to 2.5 ns need about four times that for
  averaging over time origins. V-2's check window (lags 1–4 ns) is reported in `t3_result.json`.
- **Cost:** about 2.1 h per run on the MI50 (V-2's 1x runs took 2 h 08 min), about 6.5 GPU-h in total.

## Result (2026-12-07): rule 2, the density error matters for transport. **Decided; the author confirmed it.**

**Author's confirmation:** "go ahead", 2026-12-07, after reading the Result below. The proposal and the open question
listed under "What follows" were settled the same way, in [SC-7 design §8](../../design/SC-7-emc-refit.md):
- the 1 M held-out density check is added;
- SC-7's 1.5 % criterion stays;
- every transport result of a refit model carries a D range of 21 × |Δρ/ρ|.

- **Runs:**
  - Arm (a) is V-2's 1x runs.
  - Arm (b) is `studies/2026-12-07_t3-density-nvt`, run by queue job `j20261207-081826-c5a9` with `ucmd` 2ea7e82, all
    three runs done.
- **Analysis:** queue job `j20261207-124825-f6ac`, `T3/t3_analyze.py` as committed in Amendment 2. Every number below
  is a field of [`T3/t3_result.json`](T3/t3_result.json).
- **Units and errors:** D in 10⁻¹¹ m²/s. Mean ± SE over three runs per arm. σ is the difference divided by the combined
  SE.

| species | arm (a), 1.1941 g/cm³ | arm (b), 1.1817 g/cm³ | ΔD | ΔD/D(a) | σ | > 2σ |
|---|---|---|---|---|---|---|
| Li⁺ | 4.54 ± 0.13 | 5.71 ± 0.26 | +1.16 ± 0.29 | +25.6 % | 4.0 | **yes** |
| PF₆⁻ | 8.52 ± 0.09 | 9.06 ± 0.46 | +0.54 ± 0.47 | +6.3 % | 1.1 | no |
| EC | 14.49 ± 0.46 | 17.87 ± 0.07 | +3.39 ± 0.47 | +23.4 % | 7.3 | **yes** |
| EMC | 9.05 ± 0.16 | 11.31 ± 0.41 | +2.26 ± 0.44 | +25.0 % | 5.1 | **yes** |

**Rule 2 applies.** Three of four species change by more than 2 combined SE, Li⁺, EC and EMC by 4–7. Rule 1 would need
all four to stay within 2 combined SE.

- **The density error is a force-field defect for transport.** It is fixed on the fit side by strategy M2, an LJ refit to
  ρ and ΔH_vap.
- **Production stays at the model's own density:** NPT, or NVT at the NPT volume as in V-2 and Lehnert. NVT at an
  imposed density is not adopted.
- **The arm (b) numbers are a sensitivity bound, not a result.**

**What follows, and why no new task:**
- M2 for the solvent is SC-7, the EMC refit to ρ and ΔH_vap. It is already the next step after T4. T3 gives it a
  second, independent reason: T4 showed the solvent is too viscous, T3 that its density error alone moves D by about a
  quarter.
- The 1 M box's +1.1 % is not the solvent's defect alone (SC-7 design §1):
  - pure LigParGen EMC is 2.8 % too dense at 25 °C, and the electrolyte +2.8 % near zero salt (SC-4);
  - near 1 M that offset partly cancels against the ions' too-flat slope.
  - So the refit moves the 1 M density, but where it lands is not known in advance. It could land below the reference.
- **Proposed, for the author (accepted, SC-7 §8):** after SC-7, report the NPT density of the 1 M M1 box with the refit EMC at 20 °C
  against 1.1817 g/cm³ (±0.6 %) as a held-out check. It is reporting only and chooses no parameter. It is the check
  that would catch an overshoot.
- **Open question, for the author (decided in SC-7 §8: the 1.5 % stays, and transport carries a D range instead):** SC-7's held-out solvent-density check allows 1.5 % (design §4.5).
  At the sensitivity below, a 1.5 % density error is worth about 30 % in D. Its fit criterion, 0.3 % on pure EMC,
  maps to about 6–7 %.

**Reported, not used (trials rule 2):**
- **Sensitivity:**
  - −1.04 % in ln ρ moved ln D by +0.21 to +0.23 for Li⁺, EC and EMC. That is d ln D / d ln ρ ≈ −20 to −22.
  - For PF₆⁻ it was about −6, not resolved. Its arm (b) runs scatter 8.14–9.54.
  - The reference's own ±0.6 % (SC-8) is therefore worth about ±13 % in D. This bounds how well any density-matched
    model can predict D from this reference.
- **Check window, lags 1–4 ns (V-2's):**
  - Li⁺ +15.0 % (2.6σ), EC +20.1 % (3.8σ), EMC +21.8 % (4.6σ), PF₆⁻ −0.5 % (−0.1σ).
  - The same three species resolve, so the verdict does not hang on the fit window.
- **Pressure:**
  - Arm (a): −1 ± 10 bar. Arm (b): −227 ± 4 bar.
  - The prediction on record was "below arm (a)'s, of order −100 bar". The sign held; the size is 2.3 times larger.
  - Δp / (ΔV/V) = 226 bar / 1.05 % gives an effective bulk modulus of about 2.2 GPa, against the 1 GPa assumed.
- **D higher in arm (b):**
  - This held. The predicted 20–30 % (Jo's linear extrapolation) holds for Li⁺, EC and EMC.
  - PF₆⁻ rose 6 %, not resolved.
- **First shell of Li⁺ within 0.28 nm:** unchanged.
  - EC carbonyl O: 0.879 ± 0.010 → 0.880 ± 0.015.
  - EMC carbonyl O: 3.398 ± 0.012 → 3.380 ± 0.008.
  - PF₆⁻ P: 0.0006 → 0.0004.
  - The faster transport at lower density does not come from a different first shell.
- **κ_NE:**
  - 0.496 ± 0.002 → 0.554 ± 0.009 S/m, +11.8 %.
  - That is the larger D_Li + D_PF₆ less 1.05 % in ion density.
- **Temperature:** 293.13 (a) and 293.16 K (b). Both arms carry ADR 0020's warm slow modes equally.
- **Against T4:** a density-matched solvent alone would raise D by about a quarter. T4 found η 4.2 times too high at 1 M.
  So the density defect is a small part of the slow-ion gap.

**Deviations:** none from Amendment 2.
- The analysis job read the run data from the main checkout, through `UCMD_WORKSPACE`; it reads arm (a) from V-2's study
  and arm (b) from this study.
- `t3_analyze.py` was changed only in that path handling, after Amendment 2 and before the analysis ran.
