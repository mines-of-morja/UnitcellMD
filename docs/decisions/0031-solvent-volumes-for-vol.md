# 0031 — Partial molar volume of each solvent in the volume frame (VOLsp)

- **Status:** **proposed, not approved (2026-12-27).** Written by Claude Opus 5.5 (`claude-opus-5-5`)
  for review item RV-4, as a scope extension: no record decides this question. Nothing here is in
  force until the author accepts it. If accepted, it amends [0013](0013-transference-frames.md)
  items 3–4. It changes nothing about ν₀, ν_e or the ion split.
- **Context:**
  - `t_plus_VOL_A/B` is the **lumped-solvent VOL**: EC + EMC as one solvent, split by mass (Eq. 3
    of `../design/A1.5.md` §2.2; ADR 0013 item 3). Keeping it, with δ stated beside every t₊^VOL,
    is RV-4 option (a), decided under the author's delegation on 2026-12-27.
  - **VOLsp** splits the solvent's share by volume (A1.5 §2.1, weights c_kν_k). It is opt-in in
    ucmd-analysis PR #21 (merged 2026-12-27): `transport(..., solvent_volumes={name: SolventVolume(nu_cm3_per_mol,
    err_cm3_per_mol, source)})` gives `t_plus_VOLsp_A/B`.
    - ADR 0013 item 1 (same frame only) and PLAN.md A2.4 make VOLsp, or Eq. 3 with δ stated, the
      value against eNMR.
    - Item 4 and A1.5 §8 put the per-solvent frames, and so VOLsp, into step 2.
  - Both forms need a ν_s for every solvent s: VOLsp for its weights, and the statement of δ for
    its coefficient. With several solvents, δ = c₀ν₀ Σ_s (φ_s − w_s) t₊^(s), with φ_s and w_s the
    volume and mass fractions of s within the solvent (`../research/vol-two-solvents/README.md`,
    "Algebra" and last section item 5). The Gruber electrolyte has four solvents: EC, DMC, EMC, VC
    (`../design/gruber-campaign.md` §4).
  - No record names the source of the ν_s:
    - A1.5 §3 lists only ν₀ and ν_e.
    - "ν from our own ρ(c, T)" (A1.5 header; `../research/publication.md` decision 10) gives, at a
      fixed solvent ratio, only ν₀ = Σ_s x_s ν_s.
    - ADR 0013 item 3 fixes only ν_e and the ion split.
  - Two properties of the code bound the question (PR #21, commit 09830fd, `frames.py` docstring
    and `volume_weights`):
    - The solvent keeps the share c₀ν₀ = 1 − c_eν_e. The ν_s enter only through
      φ_s = N_sν_s / Σ_j N_jν_j. So **t₊^VOLsp depends only on the ratios of the ν_s**, and a common
      factor on all ν_s changes nothing.
    - The absolute ν_s enter only `volume_closure` = Σ_k c_kν_k (mean over blocks). With ν_e from
      the model's own ρ(c), closure − 1 = c₀(Σ_s x_sν_s − ν₀). That is the departure from ideal
      mixing of the chosen ν_s, plus the box's distance from the ρ(c) fit. This is my derivation
      from A1.5 §3, where Σ_j c_jν_j = 1 holds by construction.
  - Size for EC:EMC (vol-two-solvents README, Result):
    - The source of the densities moves the coefficient c₀ν₀(φ_EC − w_EC) within −0.053 … −0.045
      over five readings.
    - Ideal mixing itself is the larger uncertainty: −0.040 … −0.084 in the stress case built on
      Nyman 2008.

## Proposal (proposed, not approved, 2026-12-27)

1. **Rule, for any number of solvents.** ν_s = M_s / ρ_s*(T) for each solvent species s:
   - ρ_s* is the density of neat liquid s in the **model being analysed**, at the temperature of
     the electrolyte run (ideal mixing).
   - The neat run uses the electrolyte run's protocol where one exists: time step, thermostat and
     barostat (ADR 0017, ADR 0020).
   - M_s is the template's molar mass from the system package (invariant 5).
   - The absolute ν_s is passed, not a normalized one, so that `volume_closure` keeps its meaning.
   - A solvent that is solid at T is run as the model's supercooled liquid. EC at 25 °C is already
     a convention in gruber-campaign.md §10 (Q4: "EC is solid at 25 °C").
   - If the model's neat liquid exists only at other temperatures, the nearest one may be used for
     an estimate, with the mismatch stated (as vol-two-solvents README does with M1's EC at 39 °C
     and EMC at 25 °C). Only density ratios enter, and 1 % in a ratio moves the EC:EMC coefficient
     by 0.0018 (same README, sensitivity).
2. **Error.** err_s = ν_s · SE(ρ_s*)/ρ_s*, with the SE taken over independent packings, as the
   density studies compute it (`studies/2026-11-28_solvent-density-M1/README.md`, step 2).
   - It is passed as `err_cm3_per_mol`. ucmd-analysis carries it as `err_nu_solvent`: one linear
     part per solvent, beside the block SE, never folded into it (A1.5 §5; `_volsp_meta` in
     `transport.py`).
   - The parts assume independent errors. A bias common to all neat liquids, such as the time-step
     bias of the density (ADR 0020), cancels in φ_s and is not added.
   - err_s does not include the ideal-mixing assumption. Item 6 gives that its own band.
3. **Which model, and why.** The ν_s come from the model whose trajectory is analysed, never from
   experiment or from another model.
   - VOLsp transforms the model's own displacements, so its reference velocity must be that
     model's volume average.
   - ν_e already comes from the model's own ρ(c) (publication.md decision 10; gruber-campaign.md
     §6.4). A model ν_e combined with experimental ν_s would make `volume_closure` report the
     model's density error rather than its mixing. For M1 that would be about +2 % (my arithmetic:
     c₀ν₀ = 0.945 times V-4's ideal-mixing prediction of +2.22 %, study README above).
   - For R1, measured ρ is held-out validation (ADR 0027 b), so it cannot enter a reported R1
     number.
   - Ledger densities serve only as a cross-check of the ratios, reported beside VOLsp and not
     used in it.
4. **A model without its own neat-liquid densities.** Today these are:
   - R1: no neat run yet. D5 plans neat EMC and DMC (`../STATUS.md`, entry of 2026-12-23).
   - M0, the pilot's model: its EC is committed only as a deviation at 40 °C
     (`../research/solvent-densities/README.md`).
   - M1's VC for the Gruber control arm: VC was never run neat (`../research/vc-neat-liquid.md`).

   For such a model, VOLsp is not reported. `t_plus_VOL` stays, and δ is stated as Q31.2 decides.
   The missing neat runs are proposed to the author (Q31.3) and go through the queue.
5. **When VOLsp is reported.** From step 2 on, every analysis that reports per-solvent frames and
   has ν_s by rule 1 reports `t_plus_VOLsp_A/B` **beside** `t_plus_VOL_A/B`, never instead of it,
   with δ = VOLsp − VOL.
   - Against eNMR (A2.4), VOLsp is the value.
   - Against an MD value with one solvent component, `t_plus_VOL` stays. Lehnert's rules have one
     solvent component with one ν₀ (ledger `lehnert2025_frame_rules_d_pm`, main Eq. 9; SI §S1.5 as
     read in A1.5 §3). That the solvent inside it is weighted by mass is inferred, not printed.
   - The choice does not depend on significance: the reported frame must not depend on whether δ
     came out resolved.
   - Before step 2 there are no per-solvent frames, so no VOLsp. eNMR is then compared through
     Eq. 3 with δ stated.
   - In the Gruber campaign, VOLsp is reported beside VOL once R1's ν_s exist. Like every t₊
     there, it has no band (gruber-campaign.md §7).
6. **Check.** `volume_closure` flags a wrong total: ν_s from another model, temperature or unit
   moves it by the size of the density error (item 3). It cannot see a wrong split between
   solvents, and δ depends on the split (vol-two-solvents README, "Check of ideal mixing").
   - Proposed band from the closure itself: D = (closure − 1)/c₀ is the model's ideal-mixing
     deficit.
   - VOLsp is recomputed with D placed on each solvent in turn (ν_s → ν_s − D/x_s, the others
     unchanged), as in the Nyman stress case (`../research/vol-two-solvents/estimate.json`,
     `nyman_stress_case`). The range is stated beside VOLsp as a band, like A/B.
   - With more than two solvents, putting all of D on a minor solvent can make its ν_s
     non-positive (VC is 1.5 wt %). Such cases are left out and named.
   - This band is not in ucmd-analysis yet. No pass/fail cutoff is proposed, since validation
     cutoffs are the author's (CLAUDE.md).
   - Only alternative C below tests the split itself.
7. **Records.** The t₊^VOL values reported so far stay on record (ADR 0013, note of 2026-12-24).
   This ADR requests no run by itself.

## Alternatives (proposed, not approved, 2026-12-27)

| | source of ν_s | for | against |
|---|---|---|---|
| **A** (item 1) | the analysed model's neat liquids, ideal mixing | the model's own frame; consistent with ν_e; the closure tests the model's mixing; one NPT run per solvent and T | ideal mixing assumed for the split; supercooled reference states; runs needed per model and T |
| B | ledger neat-liquid densities, ideal mixing (as ADR 0025 does for number densities) | exists now (vol-two-solvents README, inputs); for EC:EMC it differs from A by < 0.008 in the coefficient | experiment inside a model frame: the closure shows the density error (item 3); excluded for R1 (ADR 0027 b); Table S2 mixes temperatures (`../research/solvent-densities/README.md`); EMC only at 25 °C (`oh2018_table1_emc_density_nd`, `density_dmc_emc_ec_fluid2018`), EC only at 39 and 45 °C (`caleman2012_ec_oplsaa`, `density_dmc_emc_ec_fluid2018`) |
| C | the model's own NPT runs at several solvent ratios, same c and T | true partial molar volumes in the electrolyte; tests the split and ideal mixing | N solvents need N − 1 extra compositions per (c, T), so 3 for Gruber; finite differences of densities (V-4's SE is 0.00025 g/cm³), with precision to be estimated before any run; GPU time through the queue |
| D | measured per-solvent partial molar volumes in LiPF₆ electrolytes | experiment against experiment | none in the ledger (a literature task); Nyman 2008 gives the 3:7 solvent as one species (`nyman2008_partial_molar_volumes_ec_emc`); the same objection as B inside a model frame |
| E | Kirkwood–Buff partial molar volumes from the production trajectory (Kirkwood & Buff 1951, J. Chem. Phys. 19, 774; not in the ledger) | no extra runs; the model's own values at that state point | the integrals converge poorly in boxes of a few nm; not assessed here |
| F | no VOLsp: Eq. 3 with δ stated (RV-4 (a) alone) | no new input for `t_plus_VOL` | δ's coefficient still needs ν_s, so the source question remains |

## Consequences (if accepted)

- A1.5 §3 and gruber-campaign.md §6.4 carry one line each (added as proposed, 2026-12-27).
- ucmd-analysis: items 1–3 and 5 need no code change beyond PR #21. Item 6 needs a small addition
  or a post-processing step.
- Neat runs (Q31.3), if the author wants VOLsp:
  - M1's EC and EMC at A2's first state point (20 °C, PLAN.md A2) with the production protocol;
  - R1's EC and VC, added to D5's EMC and DMC, at the Gruber temperatures where transport is
    reported (gruber-campaign.md §5);
  - M0 only if the pilot's VOLsp is wanted.
- Cost: GPU time for neat runs (not estimated here; R1 carries Drude cost, gruber-campaign.md §8.1),
  and one more band per state point.

## Open questions for the author (proposed, not approved, 2026-12-27)

- **Q31.1** Accept items 1–3: the analysed model's own neat liquids, absolute ν_s, error from the
  packing SE? *Recommendation:* yes.
- **Q31.2** How is δ stated for a model without its own neat-liquid densities?
  *Recommendation:*
  - M0 and M1 (fixed-charge controls): state the coefficient from ledger densities, labelled "ledger
    densities, not the model's".
  - R1: "not stated" until its neat runs exist (ADR 0027 b).
- **Q31.3** Which missing neat runs should be queued (Consequences)? *Recommendation:* M1's EC and
  EMC at 20 °C now (fixed charges, cheap); R1's EC and VC together with D5. Both only after
  approval, through the queue.
- **Q31.4** Accept item 6: a band from the closure, cases with a non-positive ν_s left out, and no
  cutoff? *Recommendation:* yes. If the author wants a flag, two scales are on record:
  - M1's salt-free solvent is +0.64 % denser than ideal mixing of its own neat-liquid errors
    predicts. That figure mixes temperatures and time steps
    (`studies/2026-11-28_solvent-density-M1/README.md`, Result).
  - Nyman's measured solvent volume is 4.4 % below ideal mixing (vol-two-solvents README).
- **Q31.5** For production values, require the same T and protocol, and allow the nearest T only
  for labelled estimates? *Recommendation:* yes.
- **Q31.6** Run alternative C only if production resolves |t₊^EC − t₊^EMC| > 0.20 at a state point
  compared with eNMR (the value at which δ exceeds the A/B band; vol-two-solvents README, last section item 3),
  and not for Gruber, which has no measured t₊ (§7)? *Recommendation:* yes.
- **Q31.7** Numbering: 0031 assumed that 0030 stays with UnitcellMD PR #148 (`0030-inverse-component.md`).
  Settled: #148 was merged with 0030 on 2026-12-27.
