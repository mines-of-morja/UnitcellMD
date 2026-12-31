# Force-field iteration: what QM checks, what may be adjusted, in which order

- **Status:** approved by the author on 2026-12-21: F1–F4 as recommended (§7, issue #111). No parameter value is proposed or
  approved here.
- **What this file is:** the one place that says which force-field variants exist, how each compares with experiment, and
  what is tried next. Reasons and details stay in the linked documents.
- **Rules it follows:** [ADR 0027](../decisions/0027-ab-initio-first.md) (parameters from QM, experiment as held-out
  validation) and the stages R0 → R1 → R2 of [polarizability.md](polarizability.md). It changes neither.
- **Diagnosis of the current model:** issue #105 and PR #106. This file uses their results and does not repeat them.

## 1. Where we stand

The dynamics run, and the density is right. The liquid is too slow, and it is already too slow without salt.

| system (M1) | quantity | M1 | measured | M1 / measured |
|---|---|---|---|---|
| Gruber electrolyte, 1 M, 25 °C | ρ / g cm⁻³ | 1.2304 | 1.2292 | 1.001 |
| | η / mPa s | 7.2 ± 1.4 | 2.83 | **2.5** |
| | σ / mS cm⁻¹ | 5.45 ± 0.71 | 11.09 | **0.49** |
| Gruber electrolyte, 1 M, 0 °C | η / mPa s | 22.1 ± 3.3 | 5.31 | **4.2** |
| | σ / mS cm⁻¹ | 1.74 ± 0.30 | 6.51 | **0.27** |
| neat EMC, 25 °C | ΔH_vap / kJ mol⁻¹ | 54.56 ± 0.05 | 40.5 ± 1.0 (derived) | **1.35** |
| | η / mPa s | 1.80 ± 0.13 | 0.65 (quoted) | **2.8** |
| neat DMC, 25 °C | ΔH_vap / kJ mol⁻¹ | 50.23 ± 0.03 | 38.02 ± 0.19 | **1.32** |

Sources: `docs/research/summary_261220/build.py`; `studies/2026-12-16_gruber-vc-viscosity-gk-T`;
`docs/research/emc-literature/dhvap_{baseline,dt0,dmc}.json`; the V-1 study; the literature ledger.

**Corrected 2026-12-22:** two numbers of this table, the same two in §6, and in §2 the share that depends on one
of them.
- EMC's ΔH_vap was 53.17 ± 0.04 (×1.31), SC-7's value from a liquid run at 1 fs. That liquid ran about 4 K warmer than
  its gas phase, so the value is low. Corrected to Δt → 0 it is 54.56 ± 0.05 kJ/mol, ×1.35 (ADR 0020; diagnosis §5.1;
  #105). DMC's 50.23 carries the same bias and has no corrected value, so its ×1.32 is a lower bound.
- The 25 °C viscosity was 7.6 ± 0.9 mPa s (×2.7), an average that included run `T25_s2`, which fails the T_com check
  that its study leaves out. Without it: 7.2 ± 1.4 mPa s, ×2.5 (study README §5; #119).

**The engine is not the cause.** The independent check (D1 of #105: neat EMC in plain OpenMM, 2026-12-22) gives
D_OpenMM / D_ucmd = 1.018 ± 0.014, reading A ([study](../../studies/2026-12-21_emc-openmm-crosscheck/README.md) §8). It
resolves about 3 % and covers neat EMC with NHC; ions, barostat and the Green–Kubo pressure tensor are not part of it.

## 2. What the evidence says about the cause

EMC and DMC are 70 % by volume of the Gruber solvent. They share the same LJ parameters at every matching site and the same
charge scheme.

| suspect | for | against, or open |
|---|---|---|
| **LJ of EMC and DMC** | 72 % of EMC's cohesion is LJ (D2). In the 1 M scan, κ_NE goes as ε_EMC^(−4.0 ± 0.6) | EC built from the same LJ types (M0) misses ΔH_vap by only +1.7 % (ADR 0014). EC is far more polar, so this is a hint, not a proof |
| **charges of EMC and DMC** | at the same LJ, other published charges alone raise D: EMC 0.41 → 0.55, DMC 0.60 → 1.03 · 10⁻⁹ m²/s (Wang & Wu 2026, SI Table 13) | the 1.14 factor explains only 24 % of EMC's excess ΔH_vap (D2, at fixed structure; 27 % of the uncorrected excess, corrected 2026-12-22, #105) |
| **torsions of EMC and DMC** | new: M1 misses the QM conformer gaps by 6 to 16 kJ/mol ([study](../../studies/2026-12-21_m1-conformers-qm/README.md)) | probably not the cause of the over-cohesion; effect on viscosity unknown |
| **ion charges (ζ)** | strong lever: κ_NE goes as ζ^(−3.6 ± 0.5) | not the cause: neat EMC has no ions and is wrong already |
| **ion pairing (Li–F)** | M1's association constant is 4 to 7 times Gruber's fitted one | never varied |

**Conclusion.** The error sits in the linear carbonates, in the combination of LJ and charges. The evidence does not yet
separate the two. EC is the control that can.

## 3. What QM can check, and what it cannot

This extends the table in ADR 0027 ("Context"). "R1" says what the next model does about it.

| parameters | from QM? | data we have | in R1 |
|---|---|---|---|
| solvent charges | yes | done; EC and DMC miss the reproduction band | new, from QM |
| polarizabilities | the total yes; the split over atoms depends on the scheme | total within 0.3 %; carbonyl C −33 %, O +18 % | new, from QM |
| Li⁺–O(carbonyl), Li⁺–F | yes | curves complete for EC, DMC, EMC, VC and PF₆⁻ (face) | fitted to QM; fit code missing |
| PF₆⁻ charges | yes | done | new, from QM |
| torsions, 1-4 terms | yes | conformer minima only; no torsion scan, no tool | **unchanged from M1, and they miss QM** |
| bonds, angles | yes | none; no tool | unchanged from M1 |
| solvent–solvent LJ | partly: pair energies leave out many-body effects, and 12-6 is a coarse form | EMC–EMC (D3): M1 overbinds contact pairs by 7–15 %; set B: DMC 1.19 ± 0.10 and EC 0.80 ± 0.12, both within the band, so pair energies do not explain the excess (set B §8); the parts do not name the LJ | almost unchanged (EMC × 0.976, DMC × 0.964) |
| PF₆⁻ LJ | partly, same reasons | none | almost unchanged |

**EC is the exception to "unchanged from M1"** (added 2026-12-23; LJ part corrected 2026-12-27). R1 takes bonded terms and LJ from the base set
`opls-aa-carbonates` (builder `qm-pol/source.toml`, `base_set`), whose EC is LigParGen's. M1's EC is Caleman's
(ADR 0014). For EC the bonded rows above hold against M0, not M1. The LJ row does not cover EC: K_LJ scales ε of every
EC–EC pair, 1-4 pairs included, by 0.452 in R0 (OPLS&Pol, SI Table 10) and by about 0.46 in R1
([polarizability.md](polarizability.md) §4, Q2), so EC's LJ is not "almost unchanged" against M0 either. See the
caution in §5.

**Only the last two may ever need experiment.**
- **Solvent LJ:** ADR 0027 already has the rule. If R1 misses, neat-solvent ρ and ΔH_vap may become a declared calibration,
  fixed before the fit and shown beside the uncalibrated result.
- **PF₆⁻ LJ:** not covered by that rule, which names neat solvents only. It would need a new decision.

Viscosity, conductivity and t₊ are never fitted. They are the test. If we fitted them, matching the experiment would no
longer show that the model is right.

## 4. The loop

One variant changes one thing, for a reason written down before the run. Cheap tests come first, and a variant that fails a
gate goes no further.

| gate | what | bands | cost per variant |
|---|---|---|---|
| **1. Molecules and pairs** | conformer gaps, dimer energies, Li⁺ curves against QM | written per study | CPU: seconds for the model; the QM reference once |
| **2. Neat solvents** | ρ and ΔH_vap of EMC, DMC, EC | T7: ±1 %, ±1 kJ/mol | about 0.5 GPU h per solvent (fixed charge) |
| **3. Neat viscosity** | η of EMC and DMC | T7: ±20 % | about 5 GPU h per solvent (fixed charge) |
| **4. One electrolyte point** | ρ, η, σ at 1 M, 25 °C | G1, G3, G4: ±1, ±20, ±15 % | 1.3–1.5 GPU days (fixed charge); about 15 (polarizable, double precision) |
| **5. Temperature and concentration** | the Gruber campaign | G1–G8 | [gruber-campaign.md](gruber-campaign.md) §8 |

- The bands are those already recorded: T1–T8 in [polarizability.md](polarizability.md) §2, G1–G8 in
  [gruber-campaign.md](gruber-campaign.md).
- **Stop rule.** A miss at gate 2 or 3 sends us back to gate 1, not on to the electrolyte. If R1 misses there and gate 1
  names no QM-fixable cause, the author decides between the declared calibration and going on to R2.
- **After each variant:** one row in §5, one row in §6, and the study README holds the evidence.

## 5. Variants

| ID | what it is | parent | state |
|---|---|---|---|
| M0 | OPLS-AA from LigParGen for all solvents; Li⁺ JJ06; PF₆⁻ CL&P; ζ = 0.75 | – | replaced by M1 (T2) |
| **M1** | M0 with Caleman's EC (ADR 0014) | M0 | **frozen control** |
| SC-7 | M1 with EMC's LJ fitted to ρ and ΔH_vap | M1 | stopped by ADR 0027; the solve lies outside its map, never confirmed |
| **R0** | OPLS&Pol as published, polarizable; no VC | – | built; neat EMC and DMC (C0) queued |
| **R1** | our QM charges, polarizabilities and Li⁺ pairs in R0's form | R0 | QM almost complete; parameter file missing |
| R1-t | R1 with QM torsions for EMC and DMC | R1 | only if R1 fails the conformer check (F2) |
| R2 | every parameter from QM ([AI-2](AI-2-qm-derived-force-field.md)) | R1 | design |

**Caution when comparing R1 with M1.** R0 and R1 build EC from LigParGen's LJ and bonded terms, M1 from Caleman's. For EC,
the difference is therefore not polarization alone. Every comparison table has to say so.

## 6. Scorecard

Ratio model / measured. Empty means not computed.

| variant | ΔH_vap EMC | ΔH_vap DMC | η EMC | conformer gaps (largest miss, kJ/mol) | ρ | η | σ |
|---|---|---|---|---|---|---|---|
| band | ±1 kJ/mol | ±1 kJ/mol | ±20 % | 4.2 | ±1 % | ±20 % | ±15 % |
| **M1** | 1.35 | 1.32 | 2.8 | 15.7 | 1.001 | 2.5 | 0.49 |
| R0 | | | | 12.9 | no VC | no VC | no VC |
| R1 | | | | 11.6 | | | |

ρ, η, σ: Gruber electrolyte, 1 M, 25 °C.

Added 2026-12-31: the conformer gaps of R0 and R1. Both fail, so F2's condition for R1-t is met. On contact pairs R1 agrees with SAPT2+ for EMC and
underbinds DMC and EC ([study](../../studies/2026-12-31_r1-conformers-pairs/README.md)).

Corrected 2026-12-22, not a new reading: ΔH_vap EMC 1.31 → 1.35 (#105) and η 2.7 → 2.5 (#119), for the reasons in §1.

## 7. Decisions

**The author took all four recommendations on 2026-12-21.** The right column is therefore the decision.

| # | question | recommendation, now decided |
|---|---|---|
| **F1** | May we adjust more than ADR 0027 allows, for example to viscosity or conductivity? | **No, keep the ADR.** The error is visible in the neat solvents, so it can be worked on there, and the electrolyte stays a real test. A "yes" needs an amendment of ADR 0027 first |
| **F2** | R1 keeps M1's torsions, which miss QM. Change R1, or add a variant? | **Finish R1 as designed, repeat the conformer check with its charges, and if it still fails, add R1-t.** That way each step changes one thing. R1-t needs a QM torsion scan of EMC and DMC (a new small tool; cost not measured yet) |
| **F3** | Run R1 on neat EMC and DMC (gates 2 and 3) before the 15-GPU-day electrolyte point? | **Yes.** This is D5 of the diagnosis (PR #106: "a few GPU days in double"), extended to DMC. It shows whether the solvent is fixed before 15 GPU days are spent |
| **F4** | Close the LJ-or-charges question with DMC–DMC and EC–EC pairs, after D3's EMC–EMC? | **Yes, once D3 is read.** EC is the control: same LJ types, almost no excess. Compare the Coulomb and LJ parts, not only the totals, because EC's small error could be two errors that cancel. Cost: D3's first EMC pair took 3.9 h on 12 threads (an upper estimate); EC and DMC are smaller |

## 8. Order of work

**Since 2026-12-30: solvents first, then work backwards. Decided by the author** (after the evaluation of 2026-12-29). It replaces the R1
electrolyte point (gate 4, about 15 GPU days) as the next step. No R1 electrolyte run starts before neat EMC and DMC have been judged at
gates 2 and 3. The older list below is kept as the record.

| step | what | cost (estimate) | what each outcome means |
|---|---|---|---|
| 0 | R0's thermostat: the Langevin test (`studies/2026-12-30_r0-emc-thermostat-test`) | 1.5 GPU h | confirmed: a new thermostat before any Drude transport run |
| 1 | ΔH_vap of neat EMC in R0: the liquid from step 0, plus a gas run | CPU | ≤ 43 kJ/mol: charges and polarization repair the cohesion, go on to R1. ≥ 50: LJ or torsions carry it, and R1 inherits both |
| 2 | M1 with one part from QM: torsions, then charges; neat EMC and DMC | 22 GPU h, and a torsion scan (CPU, not timed) | η falls and ΔH_vap stays: barriers. Both fall: that term. Neither: LJ is left |
| 3 | more pairs from the liquid, then trimers, against SAPT2+ and a cluster reference | 8 CPU h per 12 DMC pairs; trimers not timed | pairs too strong: pair terms. Pairs right, trimers wrong: many-body terms, so parameters from gas-phase pairs cannot repair a fixed-charge model |

- **The variants of step 2 are diagnostic arms of M1**, not new production models. M1 itself stays frozen.
- **Backward section:** every study that compares with experiment ends with one table: the gap, the share each link explains (thermostat
  and size, viscosity, cohesion, pairs, conformers, charges), its error, and the one next test. That test is a QM or a neat-solvent
  calculation. `ucmd-inverse` does the arithmetic and writes no parameter.
- **An outside hint for DMC** ([Wei, Weldon and Wang 2026](https://doi.org/10.1021/acs.jctc.6c00942)): fixed charges fitted only to QM forces in
  the liquid give ΔH_vap 36.49 kJ/mol and η 0.59 mPa s (measured 37.75 and 0.55). OPLS-AA/CM1A gives 51.61 and 1.37 there. So a fixed-charge
  form can work if its parameters are taken in the liquid; step 3 shows whether the liquid environment is what M1 lacks.
- **Before a term is changed,** it must miss a QM reference by more than a limit written down first (ADR 0027, amendment of 2026-12-30).

**Before 2026-12-30:**


1. **Now, no decision needed:** D1 (engine check), D3 (EMC–EMC pairs) and C0 (R0 on neat EMC and DMC) are queued or running.
   *D1 done 2026-12-22, reading A.*
2. **After D1 and D3:** read them together with §2 and update the suspects.
3. **R1 to its parameter file** (goes on in parallel, CPU)**:** first explain the charge and polarizability misses, then fit the Li⁺ pairs, because that fit
   would absorb any error left in the charges.
4. **R1 through gates 1 to 3**, then the electrolyte point.
5. **Bookkeeping, as its own PR (F1 is decided):** mark the parts of older documents that ADR 0027 overturned
   (`forcefield-strategy.md`, `SC-7-emc-refit.md`, `ion-model/route-plan.md`, `IM-A0`, `trials/README.md` rule 2), bring the
   ADR index up to date (it ends at 0012), and settle ADR 0025, which is still "proposed".
   *Done 2026-12-21, except ADR 0025: no recorded decision accepts it, so it stays "proposed" until the author decides.*
   *2026-12-22: [ADR 0025](../decisions/0025-zeta-from-qm-polarizability.md) accepted, narrowed to a reported number, under
   the delegation of 2026-12-21 (open to overrule).*

**Missing tools:** a score script that fills §6 from the result files and `targets.json`; LJ scaling as a recipe option
(today each study edits packages with its own script); a torsion-scan tool.

**Missing reference data:** a directly measured ΔH_vap of EMC, its density at more than one temperature, the density of VC, and the
viscosity of the Gruber solvent without salt.

## 9. Where to discuss

- **The plan:** issue #111 (F1–F4 decided 2026-12-21, §7).
- **The diagnosis of M1:** #105, until D1–D3 are read.
- **One contested choice:** its own `discussion` issue, with the test fixed before the run, as in the trials.
- **Decisions** go into this file, or into an ADR if they change ADR 0027, and into the dated decision log.
