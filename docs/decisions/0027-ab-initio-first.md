# 0027 — Ab initio first: all model parameters from quantum chemistry, experiment only as held-out validation

- **Status:** accepted as amended. **Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19)**,
  issue #80. The author adopted the recommendation "amend, then accept" and the answers to Q27.1–Q27.8. Proposed by Jo
  on 2026-12-05 after a discussion with the author. The text below is the amended one; the last section lists what was
  changed and why. The version as proposed is in git (`20ef6f4`).
- **Number:** proposed as 0024 on `jo/ab-initio-goal`; renumbered 0027 when merged (2026-12-12), because
  0024 had gone to [the ζ ADR](0024-zeta-from-refractive-index.md) in the meantime. Its questions Q24.x are now Q27.x.
  Dated records written before the merge (`docs/research/session-2026-12-05-jo.md`,
  `tools/ffcheck/results/li_pair_fit.json`) keep "ADR 0024" and mean this ADR.
- **Relation to other records:** no text of an accepted ADR changes. M1 (ADR 0009 + 0014) is the frozen control arm
  (`delegated-2026-12-07-board.md` D4). This ADR amends the layer table of `docs/research/forcefield-strategy.md` §3 and
  one exclusion of its §5 (machine-learned potentials), and `docs/research/ion-model/route-plan.md` §3A and §5 (its
  fit-side references and bands become validation). SC-7 (the EMC refit) is stopped (Q27.5). Trials T5 and T6 belong to
  the fixed-charge track and are decided in #10 and #11.
- **Strictness rule:** Q-AI.1 of [delegated-2026-12-05.md](delegated-2026-12-05.md). This ADR cites it and does not
  restate it differently.

> **Amended 2026-12-30, the author's decision** ("yes" to the question whether the 1 M Gruber data count as already seen):
> - **Seen data are not a blind test.** The 1 M Gruber data have been compared with M1 many times. They stay validation, but only the
>   other concentrations are still held out. [held-out-data.md](../research/held-out-data.md) lists the state of every data set.
> - **Diagnosis is not fitting.** Experiment may show where to look first. It never sets a value, the QM level or the moment to stop.
>   Test: with every experimental file deleted, the parameter must come out of the QM inputs unchanged. The exceptions of a) stay (the
>   state point, and the declared calibration).

## Context

The first scientific target (PLAN.md §1) is the MD part of Lehnert 2025: κ and t₊ of LiPF₆ in
EC:EMC from Onsager coefficients. Since 2026-12-12 the first prediction target is the Gruber
electrolyte, LiPF₆ in EC:DMC:EMC with VC ([gruber-campaign.md](../design/gruber-campaign.md), #72).
The strategy until 2026-12-05 (predictive-first, our label for the
rules of forcefield-strategy.md §2) keeps transport (κ, t₊, D±) out of every fit. But the lower
layers are still fitted to experiment: ρ(T) and ΔH_vap are fit targets (strategy §3, layer 1),
and ζ = 0.75 was taken from Lehnert's SI Table S3 (ADR 0009), where it was fitted to κ (T5,
strategy §1).

On 2026-12-05 Jo and the author discussed the goal of the project. The proposal from that
discussion: **ab initio is the top goal.** Every model parameter comes from quantum chemistry.
No experimental data is an input. Experiment is held-out validation only.

What enters the model from experiment today, and its ab-initio replacement:

| Input today | What it is | Where recorded | Ab-initio replacement |
|---|---|---|---|
| Solvent LJ and bonded terms (EMC, DMC, PC, MP, FEC) | OPLS-AA from LigParGen 3.0.1; OPLS-AA was historically fitted to liquid ρ and ΔH_vap | ADR 0009 | LJ/dispersion from QM dimer scans (level: Q27.4; AB-5). The hardest part. |
| Solvent charges | 1.14·CM1A-LBCC, semi-empirical, scaled | ADR 0009 | RESP-type fit to the QM electrostatic potential (Psi4; Bayly et al. 1993, J. Phys. Chem. 97, 10269 — [to be ledgered]) |
| EC LJ and bonded terms | OPLS-AA atom types of Caleman 2012 (M1) | ADR 0014 | the same QM route as the other solvents |
| ζ = 0.75 | Lehnert 2025 SI Table S3; fitted to κ | ADR 0009 | no ζ: ions at ±1 with Drude polarization (AB-6). ζ = 1/n from QM α stays a reported number (AB-2, ADR 0025) |
| ζ_ECC = 1/n_D = 0.721 | n_D measured | ADR 0024 (accepted); strategy M3, T5 | the same formula, n from QM α instead of a measured n_D |
| Li⁺ LJ | JJ06 (fitted to experimental ion data); candidate σ 1.506 Å, ε 0.165 kcal/mol of Wang & Wu (from Dang; made for polarizable water; read by eye from an SI figure, Dang's original not read — A0.2) | ADR 0009; IM-A0 §2 | Li⁺–solvent and Li⁺–PF₆⁻ pair terms fitted to QM binding curves (DF-MP2/aug-cc-pVTZ exists in tools/qm; it reproduces Olguin 2016's own MP2/aug-cc-pVTZ values to 0.35 kcal/mol on EC and 0.03 on DMC, and lies within 0.6 kcal/mol of their G4 values: 0.05 on EC, 0.63 on DMC). Jo's fits (session-2026-12-05-jo.md §3): in a fixed-charge model the pair term alone has to absorb the missing induction (ε ≈ 41–44 kJ/mol), which points to polarization |
| PF₆⁻ | CL&P database (Kaminski & Jorgensen) | ADR 0009 | charges and LJ from the same QM route |
| SC-7, the EMC refit | fitted to experimental ρ and ΔH_vap | docs/tasks.toml, task SC-7 | replaced by a QM-parameter route for EMC |
| Route-A fit-side references | DRS EC-per-Li⁺ (Self 2024), neutron Li–O (Kameda 2007) | route-plan §3A, §5 | no longer fit targets; held-out validation |

Machine-learned potentials trained on DFT, excluded for production in forcefield-strategy.md §5
(10²–10³× the cost; transport needs about 100 ns per state point), are re-opened as a candidate
for validation and short runs. The i-PI provider they would use exists (ADR 0007; ADR 0023,
itself still proposed for the author's review).

## Decision

a) **The predictive model takes no experimental number in any parameter** (Q-AI.1). Every parameter cites a QM
   calculation with method, basis, code and version recorded (CLAUDE.md: every parameter cites a source).
   - **One exception:** a declared method calibration under Q-AI.1's four conditions (declared, fixed in advance, on
     disjoint systems, the uncalibrated result beside it). It is limited as polarizability.md Q4 records: neat-solvent ρ
     and ΔH_vap only, and only after an R1 miss; never electrolyte κ, η or t₊.
   - **The label "ab initio"** is kept for a model whose every parameter is QM: stage R2
     ([AI-2](../design/AI-2-qm-derived-force-field.md)). Stage R1 is called "QM-recalibrated, mixed origin"
     ([POL-R1](../design/POL-R1-qm-inputs.md) §1).
   - **Allowed inputs that are not our QM:** constants; the state point, including a composition fixed from a measured
     density (gruber-campaign.md §4 rule 3); the QM method; the functional form with its published form constants
     adopted unchanged (K_D, Thole a, Tang–Toennies b and c, Eq. 14's c₀ and c₁, the Drude mass: POL-R1 §1). Each is
     labelled in the AI-0 origin audit.
   - **Outside a):** test fixtures (Rahman argon, SPC/Fw water), the control arm M1, and reproduction gates against a
     published model's own numbers (C0, #77). These are checks, not fits.
b) **Experiment is held-out validation only:** ρ, ΔH_vap, n_D, η, κ, D±, t₊, TDF and Raman
   band ratios. Pass criteria are stated before the runs, as the trials do (T2, T5, T6). The
   bands of route-plan §5 (ρ ±0.5 %, V_φ ±3 cm³/mol, Li–O ±0.05 Å, EC per Li⁺ inside the DRS
   estimate's error) become validation bands, not fit targets. The Gruber 2026 ternary data
   stay the held-out prediction test (route-plan Q8).
c) **One QM level per quantity, named and fixed in advance.** The polarizable model uses the levels of POL-R1 §2.1
   (choices decided in #76). `resp.py` and the α defaults of `polarizability.py` are not a second production source;
   they serve as cross-checks and for Raman. Psi4 stays pinned at 1.9.1, including the `-d3` image variant
   (`tools/qm/Dockerfile.d3`: Psi4, libint and libxc unchanged).
d) **The classical engine and the analysis stay.** The changes are in parameter generation
   (tools/qm, ucmd-builder) and in the polarizable model (spec 0.2.0, ADR 0026, approved separately). No
   architecture invariant and no spec format is touched by this decision itself.
e) **It is the destination, not a gate.** The order is R0 (published OPLS&Pol) → R1 (our monomer and Li⁺ QM) → R2 (every
   parameter from QM), as approved on 2026-12-09. Nothing of R2 has to be ready before the Gruber campaign's set A.

## Consequences

- **This is a large change of direction.** The working horse was meant to converge toward
  experiment by a few defended fits. It now becomes the classical baseline that the ab-initio
  model is compared with, and some decided items become obsolete (listed below).
- **ADR 0009:** the OPLS-AA set is the baseline, not the target. Its evidence plan (E2.9)
  stays; it now characterizes the baseline.
- **ADR 0014:** M1 (Caleman EC) is part of the baseline on the same footing.
- **forcefield-strategy.md:** layer-1 data (ρ(T), ΔH_vap) move from fit target to validation.
  M2's RESP charges plus a small LJ refit against ρ and ΔH_vap becomes RESP charges plus
  QM-derived LJ. Principle 2 (transport is test data) extends to all experimental data.
- **SC-7** (EMC refit to ρ and ΔH_vap): stopped. Its solve left the map (s_σ 0.972 < 0.98), and it is superseded for the
  polarizable model. The result stays as evidence for polarization (polarizability.md §1). No experimental fit follows,
  except a calibration declared under a).
- **IM-A0:** the cited Li⁺ LJ (Wang & Wu, from Dang) stays the Li⁺ LJ of R0 and R1 (#76); R1's Li⁺–O(carbonyl) and
  Li⁺–F terms come from our QM curves (POL-R1 §3).
- **forcefield-strategy.md §5:** machine-learned potentials are no longer excluded; their cost
  (10²–10³×) is stated at each use.
- The evidence already collected (T2, V-1, V-2, M4-0, SC-4) stays valid: it was produced with
  the baseline and is the baseline's characterization.

## Roadmap

The items are called AB-1 to AB-8. (The proposal called them R1–R8, but "R1" already means two other things: the stage R1
of polarizability.md and route R1 of ab-initio-direction.md.) Each item points to where the work lives.

| item | proposed as | what | lives in | state 2026-12-19 |
|---|---|---|---|---|
| **AB-1** α | R1 | α per molecule; ∂α/∂x per mode for Raman | model α: POL-R1 §2.3; Raman: `tools/qm/polarizability.py` (A10) | model α computed; Raman tool exists |
| **AB-2** ζ from QM α | R2 | n from Lorentz–Lorenz of the QM α, ζ = 1/n | ADR 0025 (proposed), `zeta_ab_initio.py` | not run; a reported number only (Q27.3) |
| **AB-3** RESP | R3 | charges from the QM electrostatic potential | POL-R1 §2.2 (`pol_r1_*`); `resp.py` as a cross-check | ESP done; choices decided (#76); not yet in `r1_params.json` |
| **AB-4** Li⁺ pairs | R4 | Li⁺–solvent and Li⁺–PF₆⁻ terms from QM binding curves | R1: POL-R1 §3 on the five curves; R2: AI-2 §2.1. `li_pair_fit.py` stays a fixed-charge diagnostic | curves done, fit not run |
| **AB-5** LJ from QM | R5 | LJ and dispersion from QM dimers | stage R2: AI-2 §2.1 and §3; `dimers.py`, `lj_fit.py` | deferred until after R1 (Q27.4) |
| **AB-6** Drude | R6 | explicit polarization | polarizability.md, ADR 0026, POL-D3, POL-D3p | done; no further ADR |
| **AB-7** validation | R7 | held-out experiment, criteria fixed first | T1–T8 (polarizability.md §2), G1–G8 (gruber-campaign.md §7) | bands fixed; runs wait for POL-D4 and POL-D6 |
| **AB-8** D± | R8 | salt diffusion, for the full Newman set | ucmd-analysis A11 (#13) | merged |

No AB item gates step D7 of polarizability.md or the Gruber set A, except what stage R1 already needs.

## Risks

- **Ab initio does not guarantee accuracy.** QM-derived fixed-charge models often get η and κ
  wrong by factors. The repo's own number: the current model's η is ×4.2 at the electrolyte
  point and ×2.8 for pure EMC (V-1, delegated-2026-12-04). The honest outcome of AB-7 may be
  "ab initio + polarization needed".
- **Gas-phase versus condensed-phase charges.** An ESP fit is a gas-phase property; in the
  liquid the polarization is partly counted twice. OPLS&Pol needed K_LJ factors to remove the
  polarization folded into OPLS-AA's LJ (polarizable-sources.md §1a). A QM-derived LJ (AB-5)
  avoids that specific double counting; the charge side stays open.
- **Choice of QM level.** Each quantity needs its level fixed before the number exists
  (decision c); the T6 stage-1 check (three functionals against MP2) is the precedent.
- **SAPT cost** of AB-5's dimer scans: about a CPU-year for the full sets at the decided level (AI-2 §3).
- **Li⁺ charge transfer** is absent from fixed-charge and Drude models alike; whether it
  matters for carbonate transport is not measured in this repo [to be checked].
- **MLIP cost for ns transport** stays 10²–10³× (forcefield-strategy.md §5); MLIPs are a
  validation instrument, not the production engine.

## Questions as asked on 2026-12-05

Answered in "Answers" below. The defaults are Jo's of that day; the R numbers are the proposal's.

- **Q27.1, the goal:** ab-initio-first as the stated goal of the project, with PLAN.md §1
  gaining one sentence at its next revision? Default: yes, as in this ADR.
- **Q27.2, the charge scheme:** RESP-type ESP fits for all solvents and PF₆⁻? Default: yes —
  it is what strategy M2 already planned and what OPLS&Pol uses; alternatives (Hirshfeld, MBIS)
  [to be checked] only if RESP fails its own checks.
- **Q27.3, ζ during the transition:** ζ_ab-initio (R2) before any Drude build? Default: yes;
  it is nearly free, keeps the engine unchanged, and R6 gets its own ADR with M4-0's numbers.
- **Q27.4, the LJ method (R5):** Default: DFT-D dimer scans on the functional that passes T6
  stage 1 against MP2, with SAPT on a few pairs as the cross-check once its cost is known.
- **Q27.5, SC-7:** finish the approved EMC refit as the last experimental fit — it is the
  baseline the ab-initio set is compared with, and route A's evidence rests on it — then no
  further experimental fits? Default: yes.
- **Q27.6, the held-out set:** unchanged (route-plan Q8: the Gruber 2026 ternary data are never
  fitted)? Default: yes.
- **Q27.7, published sets as starting points:** OPLS-AA is itself experimentally fitted. Is it
  allowed as the initial guess of a QM refit (not as a result)? Default: yes; the result cites
  the QM, the starting point is recorded.
- **Q27.8, MLIPs:** re-opened for validation and short runs only, with the 10²–10³× cost stated
  per use? Default: yes.

## What would change it

- AB-7 shows the QM-derived model outside the validation bands by factors with Drude polarization:
  the goal stands, but the model form has to change.
- AB-5 finds no QM dimer method that reproduces even the sign of the solvent cohesion at a bearable
  cost: LJ from QM is re-scoped, and the decision returns to the author.

## Amendment record and answers

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).** The author adopted the recommendation of
2026-12-17 (written by Claude for #80). Every statement cites where it was read; no parameter is chosen.

### Why amended, and not accepted or rejected as proposed

- **The goal was already the author's** (2026-12-05; STATUS.md, "Decisions by the author"; PLAN.md §1 has the sentence
  Q27.1 asks for). Rejecting the ADR would have lost its only ADR-level record.
- **The text was stale on the points below.** Its decision a) contradicted the approved iteration-2 plan and the Gruber
  campaign, and three of its defaults were overtaken (Q27.3–Q27.5).
- **It duplicated** [ab-initio-direction.md](../research/ab-initio-direction.md) and Q-AI.1 with a different strictness.
- **Taken literally it would have stalled set A** (see below).

### What had changed between 2026-12-05 and 2026-12-17

| text as proposed | state on 2026-12-17 | source |
|---|---|---|
| a): no parameter fitted to experiment, no exception | Q-AI.1 allows a declared method calibration (declared, fixed in advance, on disjoint systems, uncalibrated result beside it). polarizability.md Q4 (recorded): neat ρ and ΔH_vap only, only after an R1 miss; never electrolyte κ, η, t₊ | delegated-2026-12-05.md Q-AI.1; polarizability.md §8 |
| R6: Drude "as an ADR of its own" | built and approved. Plan 2026-12-09, spec 0.2.0 / ADR 0026 2026-12-11, bridge POL-D3 and D3p merged; Drude runs in HIP double (#73) | polarizability.md §8; ADR 0026; STATUS 2026-12-12 |
| R5 and Q27.4: DFT-D dimer scans, SAPT cost "to be checked" | AI-1b (2026-12-09): only SAPT2+(3)δMP2/aTZ passes gate 2, and the full dimer sets would take about a CPU-year. polarizability.md Q6: the cheaper scheme is decided after R1 | tools/qm/README.md "AI-1b Outcome"; AI-2 §3; polarizability.md §1, §8 |
| R2 and Q27.3: ζ_ab-initio before Drude | M3 dropped (Q7); ions are at ±1 in the Drude model. ζ_ECC = 0.721 (ADR 0024, accepted). ζ from QM α is ADR 0025 (proposed) | polarizability.md §8 Q7; ADR 0024; ADR 0025 |
| SC-7 and Q27.5: "finish the approved refit", "the baseline" | The solve left the map (s_σ 0.972 < 0.98). Choosing the next map point is a new decision that no one has taken. SC-7 is superseded for the polarizable model. The frozen baseline is M1; SC-7's EMC would be a separate candidate | STATUS 2026-12-09; `studies/2026-12-07_sc7-step1a/README.md` "Confirmation" item 1; polarizability.md §9; delegated-2026-12-07-board.md D4 |
| Context: first target Lehnert EC:EMC | First prediction target: the Gruber electrolyte (with VC); campaign Q1–Q10 decided 2026-12-19 (#72) | gruber-campaign.md §10 |
| R3/R1 tools at ωB97X-D/aug-cc-pVDZ defaults | The model's charges and α come from POL-R1: B3LYP5/def2-TZVP ESP with RESP, M06-2X/aug-cc-pVTZ α. QM done for EC, DMC, EMC, VC, PF₆⁻, Li⁺ (minima, snapshots, Li⁺ minima, `cbs-cv`, five Li⁺ curves). Not done yet: the override fit, r_CoM, `r1_params.json`, and the author's review of R1 (the choices of #76 are decided since 2026-12-19) | POL-R1-qm-inputs.md §2.1; tools/qm/README.md §POL-R1; PR #85; commit c9a1fc9 |
| R8: D± on a branch | merged (ucmd-analysis #13) | STATUS 2026-12-12 |

### The campaign question: does "ab initio first" make set A wait, or is it the only route to VC?

- **Set A needs R1, not R5.** Its inputs are listed in gruber-campaign.md §3:
  - RESP q′ and α of EC, DMC, EMC, VC and PF₆⁻;
  - K_LJ from monomer descriptors;
  - the Li⁺–O overrides (VC included);
  - an r_CoM run of about 0.05 GPU days.

  All of this is monomer and Li⁺ QM, and most of it is done (table above). No dimer LJ scan is among them.
- **Read literally, a) as proposed forbade R1.** R1 keeps the OPLS-AA bonded terms and LJ of the base set ("no R1 result may be
  called ab initio": POL-R1 §1, "What R1 is not"; gruber-campaign.md §3). Set A would then wait for R5:
  - at the decided level, about a CPU-year (AI-2 §3);
  - with DFT-D, about one CPU week of scans (tools/qm/README.md, "R5 workflow", an estimate), at a level that has not
    passed AI-1's gate. Then a fit, and a new reproduction gate.

  Meanwhile the GPU, the campaign's real bottleneck, would sit idle. Set A with its controls is 40–70 GPU days at
  mixed speeds (gruber-campaign.md §8), and the Drude parts take about 4× that in double (#73).
- **VC: own QM is the only polarizable route.**
  - R0 has no VC parameters (gruber-campaign.md §3).
  - M1 covers VC only through LigParGen: semi-empirical charges and OPLS-AA LJ (ADR 0009).
  - R1 has VC's RESP, α and the Li⁺–VC curve (`r1_minima_VC.json`, `r1_li_scan_VC.json`).

  So VC needs QM-derived **monomer** inputs. It does not need QM-derived LJ.
- **The reading adopted:** QM where the campaign needs it now (charges, α, Li⁺ pairs), staged R0 → R1 → R2.
  The full ab initio model (QM LJ and bonded terms, R2 = AI-2) is the destination. Its QM runs on the CPU in parallel
  and enters later as an arm at the anchor points. This is the order the author approved on 2026-12-09.

### What was amended

1. Decision a): Q-AI.1 by reference, the label "ab initio" only for stage R2, the list of allowed non-QM inputs.
2. Decision c): one named level per quantity, the POL-R1 levels.
3. Decision e) is new: the destination, not a gate.
4. The roadmap: R1–R8 renamed AB-1 to AB-8, each mapped to where the work lives.
5. The "Amends" list: M1 frozen, no text of an accepted ADR changed; the Q7-trigger consequence and the amendments of
   T5 and T6 dropped; SC-7 stopped.
6. The context: the Gruber target, ADR 0024 and 0025 in the ζ rows, Jo's pair-fit result in the Li⁺ row.

**Left for the author:** the command table of CLAUDE.md calls `tools/qm` "validation only". Once the source `qm-pol` reads
`r1_params.json`, `tools/qm` is a parameter source under ADR 0008. CLAUDE.md is not edited here.

### Answers Q27.1–Q27.8

- **Q27.1 (goal): yes.** It has been the author's decision since 2026-12-05, and PLAN.md §1 already has the sentence.
  It is the destination and does not gate the campaign (decision e).
- **Q27.2 (charges): yes, RESP** for all solvents and PF₆⁻, as POL-R1 §2.2 implements it (#76 Q3: for PF₆⁻ our ESP
  fit without the restraint, CL&P reported beside it), at POL-R1's recorded level. Gas-phase charges fit a model whose polarization is explicit
  (AI-2 §3). MBIS or others come in only if RESP fails POL-R1's checks.
- **Q27.3 (ζ before Drude): no, overtaken.** Drude is built and approved, and M3 was dropped (polarizability.md Q7).
  Keep ζ from QM as a number: compute it from R1's molecular α by ADR 0025's route and report it beside 0.721 and 0.75.
  No GPU run unless the author asks.
  - Fold AB-2 into ADR 0025.
  - Its open choices (static α or α at 589 nm, the density source) are decided there. Jo's tool uses static α and the
    model's density; ADR 0024 uses n_D at 589 nm.
- **Q27.4 (LJ method): defer until after R1** (polarizability.md Q6). Until then the decided level stays
  SAPT2+(3)δMP2/aTZ (AI-1b).
  - A DFT-D functional enters only as a candidate under AI-1 gate 2 (S66 1, 4, 20, 44 and four Li⁺ systems against
    `cbs-cv`; bands fixed). So far DFT-D was compared only with MP2 (T6 stage 1a: largest errors 2.38–4.43 kcal/mol).
  - DFT-D gives totals, not the SAPT components that AI-2 §2.1 fits. A DFT-D fit is therefore AI-1's "totals"
    fallback.
  - In a Drude model, `lj_fit.py` must also subtract induction. Today it fits E_QM − E_Coul at fixed charges.
  - SAPT cost is being measured (task HPC-0, another session, not on `main`: commit c9a1fc9).
- **Q27.5 (SC-7): no, not as a precondition.** Its solve left the map, and the next map point is a decision nobody
  has taken. The baseline is M1, frozen (D4), not SC-7's EMC, and SC-7 is superseded for the polarizable model.
  Record SC-7 as stopped, with its result as evidence for polarization (polarizability.md §1). After that, no
  experimental fits except a declared calibration (decision a). If the author wants a better fixed-charge baseline
  for the software paper (Q-AI.4), resuming SC-7 is a separate decision.
- **Q27.6 (held-out set): yes.** This agrees with #72. Gruber's measured ρ(c, 25 °C) sets the salt count. That
  defines the state point, which Q-AI.1 allows, and is not a fit. Gruber's DCW and mass-action models are compared
  with, never fitted.
- **Q27.7 (published starting points): yes, worded more broadly and honestly.** Published sets are allowed:
  - as initial guesses;
  - as the not-yet-refit remainder of a staged model (R1's OPLS-AA bonded terms and LJ; #76 item 2);
  - as R0 for the reproduction gate.

  Each such parameter carries its origin in AI-0, and no result that uses one is called ab initio.
- **Q27.8 (MLIPs): yes**, as validation and short-run instruments only. This agrees with Q-AI.2 (R2 later, as a
  condensed-phase reference).
  - State the 10²–10³× cost at each use.
  - Not before set A.
  - A new heavy dependency (ML model stack, DFT training data) needs the author (CLAUDE.md).
  - The i-PI path rests on ADR 0023, which is still proposed.

### Links to other decisions

- **#76 (POL-R1):**
  - Item 2 (the base set's LJ, the only one that covers VC) is compatible with decision a) as amended and with
    Q27.7.
  - Item 3 (Li⁺ α from our QM, 0.0290 Å³ against the printed 0.019; #84) agrees with the ADR.
- **#72, #73:** set A is planned on R1; only its anchor point is committed so far. Running it in double makes the GPU the constraint, so AB-5's CPU work should
  run alongside it, not before it.
- **#77:** C0 compares R0 with OPLS&Pol's printed numbers. That is a reproduction gate, allowed by decision a).
- **#10 (T5), #11 (T6):** both superseded by the polarizable route (decided 2026-12-19 in their trial notes).
- **ADR 0025 (proposed):** it overlaps AB-2; merge as in Q27.3.
- **ADR 0023 (proposed):** Q27.8 depends on it.
- **#82 (Jo's R5/R6 note):** R6 is overtaken by polarizability.md and ADR 0026; R5 is AB-5, deferred with Q27.4.
- **delegated-2026-12-05 / -12-07-board (Q-AI.1–4, D4):** cited, not restated.
