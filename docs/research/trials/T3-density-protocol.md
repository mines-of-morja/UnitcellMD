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
  - The absolute D of both arms carry ADR 0020's band (+6 to +9 %).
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
