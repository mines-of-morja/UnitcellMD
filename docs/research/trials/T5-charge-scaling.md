# T5 — ion-charge scaling: fitted to κ, or from the refractive index

## Why it is contested

Lehnert fits ζ = 0.75 to κ, which makes κ an input. The electronic continuum correction (ECC)
gives ζ = 1/√n² from the solvent's refractive index, which keeps κ a prediction. The n_D sources are in the
ledger and give **ζ_ECC = 0.721** for EC:EMC 3:7 w:w ([zeta-ecc.md](../zeta-ecc.md); convention in
[ADR 0024](../../decisions/0024-zeta-from-refractive-index.md), accepted 2026-12-07). ECC's standard justification is for
ions in polar solvents; whether it carries over to carbonates is the open point (strategy M3).

## Status (2026-12-17): runs dropped by the author on 2026-12-09; not run

- **Recorded decision (not new):** [polarizability.md](../../design/polarizability.md) §8, Q7, answered by the author on
  2026-12-09 ("I take your recommendations"): "M3 (ζ_ECC trial) dropped; M1 with ζ = 0.75 is the control". The M3 run
  is this trial (strategy S6, the arms 0.721 and 0.75). This file, the trials table and #10 were not updated then.
- **Its precondition was never met.** SC-7's solve found no candidate: s_ε 0.766, s_σ 0.972, below the map
  (`studies/2026-12-07_sc7-step1a/README.md`, job 8cb2); the confirmation submitted nothing, and mapping further is an
  open author decision. polarizability.md §9: SC-7 is superseded for the polarizable model and stays on record for the
  fixed-charge one.
- **Where ζ went.** Iteration 2 runs ions at ±1 with explicit (Drude) polarization: "ζ = 1 is what a polarizable model
  means. If κ only comes out right with a scaled charge, the iteration has failed at that point" (polarizability.md §2,
  §3). The Gruber campaign runs R1 at ±1 and M1 at ζ = 0.75 as the control, on set A1 only (gruber-campaign.md §10,
  Q10, decided 2026-12-14 by Jo as assignee of #72). ADR 0027 (proposed) would move any remaining ζ to QM α
  (ADR 0025, proposed). **No planned run uses ζ_ECC.** *(2026-12-22: ADR 0027 was accepted as amended on 2026-12-19, and
  [ADR 0025](../../decisions/0025-zeta-from-qm-polarizability.md) on 2026-12-22, narrowed: ζ from QM α is a reported
  number that no run uses.)*
- **What survives:** ADR 0024's numbers (0.721 at 25 °C for both solvent mixes; the Gruber temperatures below), and
  Q-AI.3 of [delegated-2026-12-05](../../decisions/delegated-2026-12-05.md): "explicit polarization replaces ζ …; the
  model's own n_D becomes a test", for the QM-derived route. Its home since 2026-12-19: answer 2 below.

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19): superseded.** The author adopted the
recommendation of 2026-12-17. Not "parked", because nothing that is
planned waits for it. The pull request with this record closes #10 when the author merges it (trials rule 7). **Revive if any of these
happens**, with the plan below unchanged unless a new section says otherwise:

1. R1 misses T3 (κ, ions at ±1) outside its ±15 % band and the author goes back to a fixed-charge production model.
   T5 then runs on that model, with ζ_ECC from ADR 0024, or from ADR 0025 if that is accepted by then.
2. The author wants a second fixed-charge control at ζ_ECC (Q7's other option). That needs a new plan section first:
   the plan below is for EC:EMC 3:7 at 20 °C with Landesfeind's κ; the Gruber campaign uses EC:DMC:EMC 30:35:35 vol %
   + VC over −20…45 °C with Gruber's σ.
3. SC-7 gets a passing refit and the author continues the fixed-charge M2 line. That is the release condition of
   2026-12-07.

**Answers.** (1) was recommended and adopted by the author; (2) and (3) were open choices that Claude made under the
author's delegation of 2026-12-19 (open to overrule):

1. Superseded; #10 closes.
2. Q-AI.3's n_D check holds for the polarizable model as a **reported number without a band**: ε∞ and n_D from the
   model's molecular α (Lorentz–Lorenz at the model's own density), beside the ledger mixture value 1.387 at 25 °C (from
   ζ_ECC 0.721 for 30:35:35; salt and VC left out). It is reported with the C1 and campaign results. No band, because no
   source gives the scatter for such a mixture. *What would change it:* a measured n_D of the mixture.
3. If T5 is revived for the Gruber solvent: one ζ for all temperatures, the 25 °C value, as the main arm; ζ_ECC(T) as a
   sensitivity estimate. One ζ keeps the model the same at every T. *What would change it:* a measured n_D(T) of EC and
   EMC.

## Status (2026-12-07)

- **Sources:** done. n_D of the solvents is in the ledger; ζ_ECC = 0.721 (zeta-ecc.md).
- **Runs: not submitted.** They wait for M2 (SC-7, the EMC refit) and for the refit solvent to pass its own checks
  and V-1 again (T4, next step). Strategy §6 S5 and S6 say the same: ζ is a last-resort test, and it needs the model
  that is chosen after S5. A ζ run on the current EMC would be fitted to a solvent that is about to be replaced.

## Plan (fixed 2026-12-07; the model is not chosen yet)

- **System:** the model that passes T2–T4 (the SC-7 refit is the candidate; not chosen here). 1 M LiPF₆ in EC:EMC
  3:7 w:w at 20 °C, NPT for the volume, then NVT production at that volume (Lehnert settings, as in the V-2 box).
- **Arms:**
  - ζ_ECC = 0.721, from the ADR 0024 rules (Lorentz–Lorenz, n_D at 589 nm; EC index at 25 °C is an estimate);
  - ζ = 0.75, Lehnert 2025 SI Table S3, for comparison.
  Both are recorded as transforms with provenance (ADR 0008 §4).
- **Replicas:** three per arm, 30 ns of production each (strategy S6). Cost: S6 gives about 40 GPU h for 3 × 30 ns
  of one arm, so the two arms are about 80 GPU h at the same rate (estimate, to be checked on the queue).
- **Measured:** κ (Onsager, formal-charge convention, with its error from the replicas); the first-shell EC count
  against the DRS bound of 2.2 ± 0.1 (T2 rule); contact-ion-pair fraction against Raman (sources from UnitcellMD#2);
  t₊ and D reported.
- **Pass criteria (fixed here, as in strategy S6):** κ within ±15 % of 0.84 S/m (Landesfeind 2019, Eq. 15, 1 M,
  20 °C), and the κ maximum within ±0.2 M of Landesfeind's.

**Decision rule:**

1. ζ_ECC is the default; it is not tested against κ. It is replaced only if its structure fails
   the fit-side data: the first-shell EC count against the DRS bound as in T2, and contact-ion-pair
   fractions against Raman (sources from UnitcellMD#2).
2. The κ obtained with ζ_ECC is the prediction and is compared with the pass criteria (κ ±15 % at
   1 M, 20 °C; κ maximum ±0.2 M). If it fails, the failure is reported as a result, and ζ fitted
   to κ (C1) becomes the stated fallback, labelled as a fit.

## Addendum (2026-12-17): caveats and mixing rule, as agreed on #10; no change of the test or the decision rule

The status comment of 2026-12-07 on #10 said Jo's mixing rule and three caveats (#10, 2026-12-05) go into this plan
when T5 is set up. T5 was dropped before that (status above), so they are recorded here for a revival.

**Mixing rule.** The ζ_ECC arm uses ADR 0024: volume-fraction Lorentz–Lorenz, EC at 25 °C estimated
(`docs/research/zeta-ecc/zeta_ecc.py`). Jo's simpler averages of 1/n_D, checked against the ledger
(`docs/research/summary/literature.json`), land within 0.0015 of it:

| 1/n_D (ledger) | value | ledger key |
|---|---|---|
| DMC, 25 °C (mean of 5 sources) | 0.7319 | `nD_oh2018_dmc_emc_ec`, `nD_comelli2006_dmc_dec_pc`, `nD_arbad2006_dmc_dec_pc`, `nD_kim2010_dmc`, `nD_mali2017_dmc` |
| EMC, 25 °C | 0.7271 | `oh2018_table1_emc_density_nd` (VoR read) |
| EC, **45 °C** | 0.7056 | `nD_oh2018_dmc_emc_ec` (ThermoML record; paper not read) |

| mixture | Jo: mass-weighted 1/n_D | Jo: volume-weighted 1/n_D | ADR 0024 (used) |
|---|---|---|---|
| EC:EMC 3:7 w:w | 0.7206 | 0.7218 | **0.7206** |
| EC:DMC:EMC 30:35:35 vol % | 0.7211 | 0.7223 | **0.7209** |

Jo's averages take EC at 45 °C, ADR 0024 at its 25 °C estimate; the mass/volume choice moves ζ by 0.0012.

**Caveats** (Jo, #10):

1. **The EC index is one value at 45 °C from one source** (a ThermoML record; the paper is not read). There is no
   measured n_D of an EC:EMC or EC:DMC:EMC mixture, and no n_D(T) for EC or EMC in the ledger. ADR 0024 rule 3 moves
   EC to 25 °C with the DMC slope; that is an estimate.
2. **Route-plan §1's "ζ ≈ 0.95–0.98 at 1 M"** (the ζ that would close the density gap) is superseded by V-4: ζ* = 0.92
   at 1 M with V_φ and ρ₀ both at 0.5 fs (`docs/tasks.toml`, V-4 result). Either way the density gap is not a ζ
   argument (route-plan §1: "ζ is not the lever").
3. **ζ = 0.75 stays the comparison arm** (Lehnert 2025 SI Table S3). Kostal 2023's short-range 0.78–0.83
   (`docs/research/ion-model/README.md` §4.2; not in the ledger) is context only, not a third arm.

**Size of the choice.** With the 1 M scan's κ_NE exponent in ζ (−3.6 ± 0.5,
`studies/2026-11-24_parameter-sensitivity-1M`), 0.75 → 0.721 raises κ_NE by about 15 %. The trial is decided by its rule, not by how close the two
numbers look.

**Gruber solvent over temperature (estimate, not a ledger value).** `zeta_ecc.py` now also prints ζ_ECC of EC:DMC:EMC
30:35:35 vol % at the campaign temperatures (gruber-campaign.md §5). Only DMC, DEC and PC have n_D(T) in the ledger
(Comelli 2006, 2010), so one slope is assumed for all three solvents: DMC's −4.3 × 10⁻⁴ K⁻¹, with the spread of the
ledger carbonates (−4.9 to −3.3 × 10⁻⁴ K⁻¹) in brackets. Volume fractions are held at 30:35:35; salt and VC are left out.

| T (°C) | −20 | −5 | 10 | 25 | 45 |
|---|---|---|---|---|---|
| ζ_ECC | 0.711 [0.710–0.714] | 0.714 [0.713–0.716] | 0.718 [0.717–0.719] | 0.721 | 0.725 [0.725–0.726] |

- **T caveat:** below 25 °C EMC and DMC (and at all these temperatures EC, which melts near 36 °C) are moved outside
  their measured temperatures; DMC freezes near 4 °C, so at −20 and −5 °C its index is that of a supercooled liquid, as
  in the mixture. Only the 45 °C EC value and the 25 °C DMC/EMC values are measured.
- Over the campaign range ζ_ECC changes by about 0.014 (2 %), worth about 7 % in κ_NE by the exponent above. A
  fixed-charge run over T would have to say whether ζ is held at its 25 °C value or follows T; answer 3 above
  takes the 25 °C value.
