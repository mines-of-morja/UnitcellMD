# 0027 — Ab initio first: all model parameters from quantum chemistry, experiment only as held-out validation

- **Status:** proposed 2026-12-05 — discussed with the author (Moritz Limbacher, GitHub
  PyProgMo) on 2026-12-05, per Jo; needs the author's sign-off in the PR.
  2026-12-17: proposed answers to Q27.1–Q27.8 and a proposed status (amend, then accept) are at the end of this file
  (Claude, for #80), awaiting the author's decision. Not accepted.
- **Number:** proposed as 0024 on `jo/ab-initio-goal`; renumbered 0027 when merged (2026-12-12), because
  0024 had gone to [the ζ ADR](0024-zeta-from-refractive-index.md) in the meantime. Its questions Q24.x are now Q27.x.
  Dated records written before the merge (`docs/research/session-2026-12-05-jo.md`,
  `tools/ffcheck/results/li_pair_fit.json`) keep "ADR 0024" and mean this ADR.
- **Amends:** ADR 0009, ADR 0014; the layer table of `docs/research/forcefield-strategy.md` §3;
  one exclusion of its §5 (machine-learned potentials); the Q7 trigger logic and the adopted Q9
  bands of `docs/decisions/delegated-2026-12-04.md`; `docs/research/ion-model/route-plan.md`
  §3A and §5 (its fit-side references and bands become validation); trials T5 and T6 (T5's ζ
  source; T6 stage 2 fits at the production charges and ζ); SC-7 (the EMC refit) and IM-A0
  (`docs/design/IM-A0-li-lj-and-charges.md`).

## Context

The first scientific target (PLAN.md §1) is the MD part of Lehnert 2025: κ and t₊ of LiPF₆ in
EC:EMC from Onsager coefficients. The strategy so far (predictive-first, our label for the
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
| Solvent LJ and bonded terms (EMC, DMC, PC, MP, FEC) | OPLS-AA from LigParGen 3.0.1; OPLS-AA was historically fitted to liquid ρ and ΔH_vap | ADR 0009 | LJ/dispersion from QM dimer scans (SAPT or DFT-D; method to decide, R5). The hardest part. |
| Solvent charges | 1.14·CM1A-LBCC, semi-empirical, scaled | ADR 0009 | RESP-type fit to the QM electrostatic potential (Psi4; Bayly et al. 1993, J. Phys. Chem. 97, 10269 — [to be ledgered]) |
| EC LJ and bonded terms | OPLS-AA atom types of Caleman 2012 (M1) | ADR 0014 | the same QM route as the other solvents |
| ζ = 0.75 | Lehnert 2025 SI Table S3; fitted to κ | ADR 0009 | ζ = 1/n, n from Lorentz–Lorenz of the QM polarizability at the model's own density (R2); or no ζ with Drude polarization (R6) |
| Planned ζ_ECC = 1/n_D | n_D measured (n_D ≈ 1.38–1.42, ζ ≈ 0.70–0.73; values to be sourced) | strategy M3, T5 | the same formula, n from QM α instead of a measured n_D |
| Li⁺ LJ | JJ06 (fitted to experimental ion data); candidate σ 1.506 Å, ε 0.165 kcal/mol of Wang & Wu (from Dang; made for polarizable water; read by eye from an SI figure, Dang's original not read — A0.2) | ADR 0009; IM-A0 §2 | Li⁺–solvent and Li⁺–PF₆⁻ pair terms fitted to QM binding curves (DF-MP2/aug-cc-pVTZ exists in tools/qm; it reproduces Olguin 2016's own MP2/aug-cc-pVTZ values to 0.35 kcal/mol on EC and 0.03 on DMC, and lies within 0.6 kcal/mol of their G4 values: 0.05 on EC, 0.63 on DMC) |
| PF₆⁻ | CL&P database (Kaminski & Jorgensen) | ADR 0009 | charges and LJ from the same QM route |
| SC-7, the EMC refit | fitted to experimental ρ and ΔH_vap | docs/tasks.toml, task SC-7 | replaced by a QM-parameter route for EMC |
| Route-A fit-side references | DRS EC-per-Li⁺ (Self 2024), neutron Li–O (Kameda 2007) | route-plan §3A, §5 | no longer fit targets; held-out validation |

Machine-learned potentials trained on DFT, excluded for production in forcefield-strategy.md §5
(10²–10³× the cost; transport needs about 100 ns per state point), are re-opened as a candidate
for validation and short runs. The i-PI provider they would use exists (ADR 0007; ADR 0023,
itself still proposed for the author's review).

## Decision

a) **No parameter may be fitted to experimental data.** Every parameter cites a QM calculation
   of this project, with method, basis, code and version recorded (CLAUDE.md: every parameter
   cites a source; the source becomes our own QM).
b) **Experiment is held-out validation only:** ρ, ΔH_vap, n_D, η, κ, D±, t₊, TDF and Raman
   band ratios. Pass criteria are stated before the runs, as the trials do (T2, T5, T6). The
   bands of route-plan §5 (ρ ±0.5 %, V_φ ±3 cm³/mol, Li–O ±0.05 Å, EC per Li⁺ inside the DRS
   estimate's error) become validation bands, not fit targets. The Gruber 2026 ternary data
   stay the held-out prediction test (route-plan Q8).
c) **The QM level per quantity is fixed in advance and recorded**, as T6 stage 1 already does
   for the clusters (functional chosen against MP2 before the run). Psi4 stays pinned as in
   tools/qm (Psi4 1.9.1, Docker image `ucmd-psi4:1.9.1`).
d) **The classical engine and the analysis stay.** The changes are in parameter generation
   (tools/qm, ucmd-builder) and possibly polarization (route C). No architecture invariant and
   no spec format is touched by this decision itself.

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
- **SC-7** (EMC refit to ρ and ΔH_vap, design approved 2026-11-28): replacing its fit part by
  a QM-parameter route for EMC is conditional on question Q27.5 below, whose default is to
  finish the approved EMC refit as the last experimental fit, so that the baseline the
  ab-initio set is compared with exists.
- **T5:** ζ from a measured n_D becomes ζ from QM α (Lorentz–Lorenz at the model's own
  density). The wait for n_D sources (UnitcellMD#3) ends.
- **IM-A0:** the cited Li⁺ LJ (Wang & Wu, from Dang) is a baseline diagnostic only. The Li–O
  term of the ab-initio model comes from the QM curves (T6 stage 1), not from a cited water
  model.
- **Q7** (delegated-2026-12-04): polarization moves from "trigger-based" to "candidate from the
  start", because the QM α is computed anyway (R1). The trigger file stays as the record of the
  fixed-charge baseline's measured failures.
- **forcefield-strategy.md §5:** machine-learned potentials are no longer excluded; their cost
  (10²–10³×) is stated at each use.
- The evidence already collected (T2, V-1, V-2, M4-0, SC-4) stays valid: it was produced with
  the baseline and is the baseline's characterization.

## Roadmap

Ordered. The repo in brackets is where the work lands.

- **R1 — QM polarizability tool** [tools/qm]: static α per molecule and ∂α/∂x per mode from
  Psi4. ∂α/∂x also feeds the Raman intensities of A10 (its polarizability-derivative file is
  already assigned to tools/qm, delegated-2026-12-04, A10 item 3).
- **R2 — ζ_ab-initio:** n from Lorentz–Lorenz of the QM α at the model's own simulated density;
  ζ = 1/n. One run per candidate, as M3 planned.
- **R3 — RESP charges per molecule** [tools/qm]: fit to the Psi4 electrostatic potential, one
  recorded QM level. Replaces LigParGen charges for all solvents.
- **R4 — Li⁺–solvent and Li⁺–PF₆⁻ pair terms** [tools/qm + tools/ffcheck]: fitted to the QM
  binding curves, differences and distances first (route-plan §3A keeps its rule: QM targets
  are differences, not absolute binding energies; the fixed-charge under-binding is 12–18
  kcal/mol, forcefield-strategy.md §8 and route-plan §1).
- **R5 — LJ from QM dimers:** method to decide (SAPT, or DFT-D on the functional that passes
  T6 stage 1). The hardest part; SAPT cost [to be checked].
- **R6 — Drude (route C) as an ADR of its own.** M4-0 gives the starting experience: the Drude
  layer added 3.5–3.9 kcal/mol alike for EC, EMC, DMC (6 with Thole on excluded pairs); the
  solvent discrimination sat in the charges (M4-drude-diagnostic.md §8).
- **R7 — validation campaign:** ρ, ΔH_vap, η, κ, D±, t₊, TDF against held-out experiment, with
  criteria fixed before the runs.
- **R8 — D± in ucmd-analysis** [ucmd-analysis]: needed for the full Newman set. The analysis
  already has κ, and t₊ in the COM/SOL/VOL frames (ADR 0013), TDF from S(k→0), η by Green–Kubo
  (V-1) and Stefan–Maxwell coefficients (merged 2026-12-04); D± is being added on branch
  `jo/a11-salt-diffusion` (as of 2026-12-05, per Jo).

## Risks

- **Ab initio does not guarantee accuracy.** QM-derived fixed-charge models often get η and κ
  wrong by factors. The repo's own number: the current model's η is ×4.2 at the electrolyte
  point and ×2.8 for pure EMC (V-1, delegated-2026-12-04). The honest outcome of R7 may be
  "ab initio + polarization needed".
- **Gas-phase versus condensed-phase charges.** An ESP fit is a gas-phase property; in the
  liquid the polarization is partly counted twice. OPLS&Pol needed K_LJ factors to remove the
  polarization folded into OPLS-AA's LJ (polarizable-sources.md §1a). A QM-derived LJ (R5)
  avoids that specific double counting; the charge side stays open.
- **Choice of QM level.** Each quantity needs its level fixed before the number exists
  (decision c); the T6 stage-1 check (three functionals against MP2) is the precedent.
- **SAPT cost** for the dimer scans of R5 [to be checked].
- **Li⁺ charge transfer** is absent from fixed-charge and Drude models alike; whether it
  matters for carbonate transport is not measured in this repo [to be checked].
- **MLIP cost for ns transport** stays 10²–10³× (forcefield-strategy.md §5); MLIPs are a
  validation instrument, not the production engine.

## Questions for the author

Each with the default I would take; none is taken without a yes.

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

- The author's sign-off is missing or amended in the PR: this ADR is proposed, not accepted.
- R7 shows the QM-derived model outside the validation bands by factors, and R6 (Drude) closes
  them: the goal stands, the fixed-charge form of it does not.
- R5 finds no QM dimer method that reproduces even the sign of the solvent cohesion at a bearable
  cost: LJ from QM is re-scoped, and the decision returns to the author.

## Proposed answers (Claude, 2026-12-17), awaiting author decision

*Written for issue #80. This section decides nothing. The status above stays "proposed" until the author (PyProgMo)
signs off, amends or rejects, or delegates #80 in a comment. Every statement cites where it was read; no parameter is
chosen.*

### Proposed status: amend, then accept

- **The goal is already the author's.** "Ab initio prediction" is the author's decision of 2026-12-05 (STATUS.md,
  "Decisions by the author"). PLAN.md §1 already carries the sentence Q27.1 asks for. An ADR is the right place to fix
  it, so rejection would lose the only ADR-level record.
- **But the text was written on 2026-12-05 and is stale on six points.** Each was decided or measured after Jo wrote
  it (table below). As written, decision a) contradicts the approved iteration-2 plan
  ([polarizability.md](../design/polarizability.md), approved 2026-12-09) and the decided Gruber campaign (#72).
  Its Q27.3–Q27.5 defaults are overtaken.
- **It duplicates the agents' framework of the same day** ([ab-initio-direction.md](../research/ab-initio-direction.md),
  Q-AI.1–Q-AI.4 in [delegated-2026-12-05.md](delegated-2026-12-05.md)), and the strictness rules differ. The two records
  should say one thing: the ADR cites Q-AI.1 and does not restate it differently.
- **Taken literally it would stall set A** (next subsection). Amended, it states the destination (every parameter from
  QM) without gating the campaign on QM the campaign does not need.

### What changed since 2026-12-05

| ADR text | state on 2026-12-17 | source |
|---|---|---|
| a): no parameter fitted to experiment, no exception | Q-AI.1 allows a declared method calibration (declared, fixed in advance, on disjoint systems, uncalibrated result beside it). polarizability.md Q4 (recorded): neat ρ and ΔH_vap only, only after an R1 miss; never electrolyte κ, η, t₊ | delegated-2026-12-05.md Q-AI.1; polarizability.md §8 |
| R6: Drude "as an ADR of its own" | built and approved. Plan 2026-12-09, spec 0.2.0 / ADR 0026 2026-12-11, bridge POL-D3 and D3p merged; Drude production runs in HIP double (#73) | polarizability.md §8; ADR 0026; STATUS 2026-12-12 |
| R5 and Q27.4: DFT-D dimer scans, SAPT cost "to be checked" | AI-1b (2026-12-09): only SAPT2+(3)δMP2/aTZ passes gate 2, and the full dimer sets would take about a CPU-year. polarizability.md Q6: the cheaper scheme is decided after R1 | tools/qm/README.md "AI-1b Outcome"; AI-2 §3; polarizability.md §1, §8 |
| R2 and Q27.3: ζ_ab-initio before Drude | M3 dropped (Q7); ions are at ±1 in the Drude model. ζ_ECC = 0.721 (ADR 0024, accepted). ζ from QM α is ADR 0025 (proposed) | polarizability.md §8 Q7; ADR 0024; ADR 0025 |
| SC-7 and Q27.5: "finish the approved refit", "the baseline" | The solve left the map (s_σ 0.972 < 0.98). Choosing the next map point is a new decision that no one has taken. SC-7 is superseded for the polarizable model. The frozen baseline is M1; SC-7's EMC would be a separate candidate | STATUS 2026-12-09; `studies/2026-12-07_sc7-step1a/README.md` "Confirmation" item 1; polarizability.md §9; delegated-2026-12-07-board.md D4 |
| Context: first target Lehnert EC:EMC | First prediction target: the Gruber electrolyte (with VC); campaign Q1–Q10 decided 2026-12-14 (#72) | gruber-campaign.md §10 |
| R3/R1 tools at ωB97X-D/aug-cc-pVDZ defaults | The model's charges and α come from POL-R1: B3LYP5/def2-TZVP ESP with RESP, M06-2X/aug-cc-pVTZ α. QM done for EC, DMC, EMC, VC, PF₆⁻, Li⁺ (minima, snapshots, Li⁺ minima, `cbs-cv`, five Li⁺ curves). Not done yet: the override fit, r_CoM, `r1_params.json`, and the review of the POL-R1 choices (#76) | POL-R1-qm-inputs.md §2.1; tools/qm/README.md §POL-R1; PR #85; commit c9a1fc9 |
| R8: D± on a branch | merged (ucmd-analysis #13) | STATUS 2026-12-12 |

### The campaign question: does "ab initio first" make set A wait, or is it the only route to VC?

- **Set A needs R1, not R5.** Its inputs are listed in gruber-campaign.md §3:
  - RESP q′ and α of EC, DMC, EMC, VC and PF₆⁻;
  - K_LJ from monomer descriptors;
  - the Li⁺–O overrides (VC included);
  - an r_CoM run of about 0.05 GPU days.

  All of this is monomer and Li⁺ QM, and most of it is done (table above). No dimer LJ scan is among them.
- **Read literally, a) forbids R1.** R1 keeps the OPLS-AA bonded terms and LJ of the base set ("no R1 result may be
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
- **Reading that fits the project:** QM where the campaign needs it now (charges, α, Li⁺ pairs), staged R0 → R1 → R2.
  The full ab initio model (QM LJ and bonded terms, R2 = AI-2) is the destination. Its QM runs on the CPU in parallel
  and enters later as an arm at the anchor points. This is the order the author approved on 2026-12-09.

### Proposed amendments

1. **Decision a).** Replace it with Q-AI.1 by reference. The predictive model takes no experimental number in any
   parameter, except a declared calibration under Q-AI.1's four conditions, limited as polarizability.md Q4 records.
   - Only a model whose every parameter is QM (stage R2, AI-2) is called **ab initio**.
   - R1 is labelled "QM-recalibrated, mixed origin" (POL-R1 §1).
   - Test fixtures (Rahman argon, SPC/Fw) and the control arm M1 are outside a).
2. **Allowed non-QM inputs** (Q-AI.1):
   - constants;
   - the state point, including a composition fixed from a measured density (gruber-campaign.md §4 rule 3, #72 Q2);
   - the QM method;
   - the functional form, including published form constants adopted unchanged: K_D, Thole a, Tang–Toennies b and c,
     Eq. 14's c₀ and c₁, and the Drude mass (POL-R1 §1, row "unchanged"). Each is labelled in the AI-0 origin audit.

   Reproduction gates against a published model's own numbers (C0, #77) are checks, not fits.
3. **Roadmap.** Rename R1–R8 to AB-1…AB-8. "R1" already names three different things: POL stage R1 (#76),
   ab-initio-direction route R1, and this ADR's α tool. Map each item to where the work already lives:

   | item | lives in | state |
   |---|---|---|
   | AB-1 α | model α: POL-R1 §2.3. ∂α/∂x for Raman: `polarizability.py` (A10) | model α computed; Raman tool exists |
   | AB-2 ζ from QM α | ADR 0025 (proposed), `zeta_ab_initio.py` | not run |
   | AB-3 RESP | POL-R1 §2.2 (`pol_r1_*`); `resp.py` as a cross-check only | ESP done; charges not yet in `r1_params.json` |
   | AB-4 Li⁺ pairs | R1: POL-R1 §3 overrides on the five curves; R2: AI-2 §2.1. `li_pair_fit.py` stays a fixed-charge diagnostic (Fit B needs ε ≈ 41–44 kJ/mol: session-2026-12-05-jo.md §3) | curves done, fit not run |
   | AB-5 LJ from QM | stage R2 = AI-2 §2.1/§3; `dimers.py`, `lj_fit.py` | deferred (polarizability.md Q6; Q27.4) |
   | AB-6 Drude | polarizability.md, ADR 0026, POL-D3/D3p | done; no further ADR |
   | AB-7 validation | T1–T8 (polarizability.md §2), G1–G8 (gruber-campaign.md §7) | bands fixed; runs wait for D4, D6 |
   | AB-8 D± | ucmd-analysis A11 (#13) | merged |

   No AB item gates step D7 or Gruber set A, except what R1 already needs.
4. **The "Amends" list.**
   - Replace "amends ADR 0009, ADR 0014" with: "M1 (ADR 0009 + 0014) is the frozen control arm (D4); no text of an
     accepted ADR changes."
   - Drop the Q7-trigger consequence, which the 2026-12-09 plan overtook.
   - Drop the amendments of T5 and T6. Both belong to the fixed-charge track, and whether to close them is for #10
     and #11.
   - SC-7 as in Q27.5.
5. **Decision c).** One level per quantity, named. The polarizable model uses the POL-R1 levels (pending #76).
   `resp.py` and the α defaults of `polarizability.py` are not a second production source. Psi4 stays pinned at 1.9.1,
   including the `-d3` image variant (Dockerfile.d3: Psi4, libint and libxc unchanged).
6. **Context.**
   - The first target becomes the Gruber campaign.
   - The ζ row cites ADR 0024 (0.721) and ADR 0025.
   - The Li⁺ row adds Jo's R4 result (pair terms alone absorb the missing induction, which points to polarization).
7. **For the author, not edited here.** The CLAUDE.md command table calls `tools/qm` "validation only". Once
   `qm-pol` reads `r1_params.json`, `tools/qm` is a parameter source under ADR 0008.

### Q27.1–Q27.8

- **Q27.1 (goal): yes.** It has been the author's decision since 2026-12-05, and PLAN.md §1 already has the sentence.
  Accept it as the destination, with amendments 1–3, so that it does not gate the campaign.
- **Q27.2 (charges): yes, RESP** for all solvents and PF₆⁻, as POL-R1 §2.2 implements it (#76 Q3: our RESP for PF₆⁻,
  CL&P reported beside it), at POL-R1's recorded level. Gas-phase charges fit a model whose polarization is explicit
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
  experimental fits except a declared calibration (amendment 1). If the author wants a better fixed-charge baseline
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

### Conflicts with other open decisions

- **#76 (POL-R1):**
  - Item 2 (the base set's LJ, the only one that covers VC) is compatible only with amendment 1 or Q27.7. Strict a)
    would forbid it.
  - Item 3 (Li⁺ α from our QM, 0.0290 Å³ against the printed 0.019; #84) agrees with the ADR.
- **#72, #73:** set A on R1 is decided. Running it in double makes the GPU the constraint, so AB-5's CPU work should
  run alongside it, not before it.
- **#77:** C0 compares R0 with OPLS&Pol's printed numbers. That is a reproduction gate, allowed under amendment 2.
- **#10 (T5), #11 (T6):** the ADR "amends" them, but the approved plan has left the fixed-charge track. Recommend
  deciding their closure there.
- **ADR 0025 (proposed):** it overlaps AB-2; merge as in Q27.3.
- **ADR 0023 (proposed):** Q27.8 depends on it.
- **#82 (Jo's R5/R6 note):** R6 is overtaken by polarizability.md and ADR 0026; R5 is AB-5, deferred with Q27.4.
- **delegated-2026-12-05 / -12-07-board (Q-AI.1–4, D4):** cite them, don't restate them. If the author keeps a)
  strict, Q-AI.1 and polarizability.md Q4 must be amended too.
