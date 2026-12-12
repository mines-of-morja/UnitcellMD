# 0027 — Ab initio first: all model parameters from quantum chemistry, experiment only as held-out validation

- **Status:** proposed 2026-12-05 — discussed with the author (Moritz Limbacher, GitHub
  PyProgMo) on 2026-12-05, per Jo; needs the author's sign-off in the PR.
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
