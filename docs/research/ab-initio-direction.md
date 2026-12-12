# Toward ab initio prediction: what the goal changes

- **Status:** the goal is the author's (2026-12-05). The author then delegated the rest ("continue as intended and make the
  decisions on your own in scope of the project"). Q-AI.1 to Q-AI.4 were decided as recommended in §8, open to overrule:
  [delegated-2026-12-05.md](../decisions/delegated-2026-12-05.md). Spec changes and contact with outside people stay with the
  author.
- **Progress:** AI-1 is queued on the CPU (tools/qm/README.md, "AI-1"). AI-0, AI-2 and AI-4 follow
  (`docs/tasks.toml`). No force-field parameter is chosen.
- **Companions:** [forcefield-strategy.md](forcefield-strategy.md) (the empirical track M0–M4), [publication.md](publication.md),
  [polarizable-sources.md](polarizable-sources.md), [../../tools/qm/README.md](../../tools/qm/README.md).

## 0. The goal (author, 2026-12-05)

> The overall target should be ab-initio computations. Currently we used a lot of experimental data, but the goal of this
> project is: simulate and predict what the experiment will result before the experiment is done. This has the long term
> target to tell an experimentator what experiments should yield before the experiment is done and why some properties can
> be achieved.

So the project aims at **prediction with explanation**: a number an experimentalist can plan with, its uncertainty, and the
mechanism behind it. Reproducing a measured value is a step toward that goal, not the goal itself.

## 1. What the goal means in practice (definitions to agree on)

1. **An ab initio model:** every parameter that differs between molecules comes from quantum chemistry on molecules and
   clusters, by a method fixed before any condensed-phase run. No experimental number sets a parameter.
2. **Experiment changes role, from fit target to test.** Measurements on known systems measure the error of the *method*. That
   error becomes the error bar of a prediction for a system nobody has measured. Calibrating the method and fitting the
   parameters are different things; only the first is compatible with the goal.
3. **A prediction is a number with an uncertainty, recorded before the comparison:** committed and tagged, and archived with a
   DOI for a prospective one. There are two kinds:
   - *retrospective:* the data exist, but the model is frozen before the condensed-phase run and is never refitted after the
     comparison;
   - *prospective:* nobody has measured the property yet. Only this kind proves the goal.
4. **"Why" needs a decomposable model.** Electrostatics, induction, exchange and dispersion must be separate terms. Then a
   counterfactual run answers a "why". An example of the form: "κ is X; with the EC/EMC binding difference set to zero it
   would be Y". The analysis chain (Onsager matrix, Stefan–Maxwell, transference frames, shell statistics) already
   decomposes the transport side.

**Open point Q-AI.1 (§8):** may the method be calibrated once on experimental data of systems disjoint from those it predicts?
This question is real. BAMBOO, a DFT-trained ML force field for liquid electrolytes, aligns its densities to a small set of
experimental densities (Gong et al., arXiv:2404.07181; preprint, not checked against a version of record).

## 2. Where we stand: origin of each parameter in the current model (M1)

| part | parameters | origin | class |
|---|---|---|---|
| EC | charges, LJ, bonded (Caleman 2012 OPLS-AA types, ADR 0014) | OPLS-AA non-bonded terms were fitted to liquid densities and ΔH_vap | experiment |
| EMC, DMC, PC, MP, FEC | OPLS-AA LJ and bonded; 1.14·CM1A-LBCC charges (LigParGen, ADR 0009) | semi-empirical charges, scaled and corrected against condensed-phase data (to be checked in Dodda 2017) | mostly experiment |
| Li⁺ | σ, ε of Jensen & Jorgensen 2006 | fitted to aqueous hydration data | experiment |
| PF₆⁻ | CL&P: charges and bonded from QM, LJ OPLS-AA | mixed | mixed |
| ζ = 0.75 | ion charge scale (Lehnert SI Table S3) | fitted to κ, the quantity to be predicted | transport experiment |
| *planned:* SC-7 | EMC σ, ε factors | fit to measured ρ and ΔH_vap | experiment |
| *planned:* M3 | ζ = 1/n_D | measured refractive index | experiment (optical) |
| *diagnostic only:* OPLS&Pol | RESP charges and polarizabilities from QM; OPLS-AA LJ scaled by K_LJ from QM properties (SI Eq. 14) | mixed | mixed |
| our QM | MP2/aug-cc-pVTZ Li⁺ binding (reproduces Olguin 2016 G4 to 0.35 kcal/mol) | QM | QM, used only as a test |

**Reading:**
- No part of the current model is ab initio. QM serves only as a test (`tools/qm` says "validation only").
- The ladder M0–M3 was built to reproduce experiment by fitting each layer to measured data. Every layer carries experimental
  input, so refining that ladder cannot yield a predictive model.
- The ladder stays useful as the **empirical baseline**. Comparing it with an ab initio model shows what the fit was hiding.

## 3. What we can reuse

- **Engine, bridge and analysis carry no force-field assumption.** ADR 0008 already has both pipes:
  - parameter sources, as builder plug-ins with provenance;
  - force sources, over i-PI (ML potentials, QM).
- **OpenMM Drude** is in our builds; its GPU kernels are untested.
- **QM:** the Psi4 1.9.1 container, with a Li⁺–solvent protocol that passed publication rule 4 against Olguin 2016. Psi4 also
  provides SAPT, the energy decomposition this route needs.
- **The M4-0 code** (`tools/ffcheck/li_binding_drude.py`): Drude particles, Thole screening and Tang–Toennies damping on our
  packages, already tested against a published result.
- **The test set:** the experimental data already collected and read become the test set, with their ledger entries:
  - Landesfeind ρ and κ;
  - Self 2024 DRS;
  - the η targets of V-1;
  - Logan 2018.
- **The protocol:** replicas, finite-size corrections (V-2), transference frames (ADR 0013) and pass criteria fixed before the
  runs.

## 4. Routes

| route | what | strengths | weaknesses | proposed role |
|---|---|---|---|---|
| **R1: QM-derived polarizable force field** | charges and Drude polarizabilities from QM; exchange, dispersion and induction terms fitted to SAPT energies of dimers and clusters (the approach of McDaniel & Schmidt, J. Phys. Chem. A 117, 2053 (2013)); bonded terms from QM scans. APPLE&P (Borodin, J. Phys. Chem. B 113, 11463 (2009)) is QM-based too, but its parameters are by request only | cost per ns like M4 (2–4× fixed charge), so 100 ns per state point stays affordable; one term per physical effect, which gives the "why"; parameters per atom type, so transferable to new molecules; fits the ADR 0008 parameter pipe | functional-form error; SAPT fitting is new work for us; many-body effects only through Drude induction | **main route** |
| R2: ML potential trained on DFT (i-PI) | for example a foundation model fine-tuned on DFT clusters | many-body accuracy; reactions possible later (SEI) | 10²–10³× the cost (strategy §5), so 100 ns per state point does not fit one MI50; the DFT functional's error remains (hence BAMBOO's density alignment); hard to decompose | **later:** a condensed-phase reference for R1 where experiment is weak (Li⁺ shell, short runs) |
| R3: ab initio MD (DFT) | forces from DFT on the fly | no fitting at all | picoseconds and a few hundred atoms; no DFT program installed | not planned |

**Cheap interim rung, optional:** the fixed-charge model with ζ from an ε_el computed from QM polarizabilities instead of the
measured n_D (ECC). It removes the experimental input from ζ only; LJ stays empirical. It is worth doing only if it costs
about one run.

## 5. What changes in the current plan (proposals)

| item | now | proposal |
|---|---|---|
| strategy principle 2 (fit and test sets) | fit set: QM and experimental layer 0–1 data | fit set: QM only; test set: all experiment. forcefield-strategy.md stays as the record of the empirical track |
| SC-7 (EMC LJ to measured ρ, ΔH_vap) | approved; fit runs not started (Q4 open) | **hold.** It would improve the baseline, not the predictive model. Step 0 stays as data |
| M3 (ζ from n_D) | approved as a trial | superseded by explicit polarization (R1). The model's own n_D becomes a test |
| M4 (Drude) | last resort | part of the main route |
| IM-A0 | Li⁺ (σ, ε) map against our QM binding; read Dang's original; one liquid diagnostic | A0.1 and A0.2 keep their value: a map against QM is a QM fit. A0.3 is optional |
| `tools/qm` | validation only | becomes a parameter source: an ADR for QM-derived parameters (data format, provenance, a builder plug-in under ADR 0008). QM jobs go through the queue as CPU jobs |
| V-1, V-2, SC-9, A8–A10, engine work | — | unchanged; they serve both routes |
| publication.md | a software paper, with the reproduction as its application | the software paper is unchanged (earliest 2027-05-11); the predictive work becomes a second paper (Q-AI.4) |

## 6. First steps (proposal; none started)

| id | step | compute | output |
|---|---|---|---|
| AI-0 | Parameter-origin audit, machine-readable: for each package, the share of every energy term with QM, experimental, mixed or transport-fitted origin, read from `provenance.sources` | none | a script and table; it measures progress toward the goal |
| AI-1 | QM method ladder, published numbers first (rule 4): SAPT on a published benchmark dimer, then Li⁺–EC and Li⁺–DMC against our MP2 and Olguin's G4, CCSD(T) spot checks | CPU, days, through the queue | `tools/qm` README with the numbers |
| AI-2 | Design doc for R1: which SAPT term maps to which force-field term, Drude and Thole, damping, bonded terms from QM scans, the fitting procedure, and the ADR for QM-derived parameter sources | none | `docs/design/AI-2.md` |
| AI-3 | Pilot on one neat solvent, DMC (simplest carbonate; ρ, ΔH_vap and η are measured): parameters from QM only, then ρ, ΔH_vap, ε and η predicted, pass criteria fixed first. This is the first measured error of the method | QM: CPU days; MD: GPU hours | a study README |
| AI-4 | A prediction protocol and candidate properties nobody has measured yet. The author chooses them, with experimental partners; predictions are tagged before any measurement | none | `docs/research/predictions.md` |

**Order:** AI-0 and AI-1 can run in parallel; AI-2 needs AI-1's method; AI-3 needs AI-2 approved; AI-4 can start any time.

## 7. Risks, stated now

- **Ab initio does not mean error-free.** SAPT level and basis set carry errors of order kcal/mol in dimer energies. Viscosity
  reacts strongly to cohesion: V-1 finds the empirical model's η ×2.8 (EMC) to ×4.2 (1 M) too high. The method's error has to
  be measured on known systems before a prediction for an unknown one is credible.
- **The first ab initio model will probably miss the properties the empirical one was fitted to, density first.** That is the
  method's measured error. It is reported, never fixed by a refit.
- **R1 is a research programme of months, not a task.** QM is CPU-bound (16 cores, through the queue). Drude MD needs the MI50,
  whose Drude kernels are untested and whose hangs are known.
- **Many-body effects:** the Li⁺(S)₄ clusters exceed pairwise SAPT. Drude induction covers part of them, and cluster energies
  test the rest.

## 8. Questions for the author (with recommendations)

*Decided 2026-12-05 under the author's delegation, as recommended below: [delegated-2026-12-05.md](../decisions/delegated-2026-12-05.md).*

1. **Q-AI.1, the strictness of "no experimental input".**
   - Recommended: no experimental number in any parameter.
   - A one-time method calibration is allowed only if it meets all three conditions:
     - it is declared;
     - it is fixed in advance;
     - it is made on systems disjoint from those predicted.
   - The uncalibrated result is always reported next to a calibrated one.
2. **Q-AI.2, the route.** Recommended: R1 as the main route, R2 later as a condensed-phase reference, R3 not planned.
3. **Q-AI.3, the empirical track.** Recommended:
   - hold SC-7 and M3 (lifted 2026-12-07: M3 merged by the author, SC-7 resumed; see the amendment to Q-AI.3);
   - keep M1, with Lehnert's model, as the empirical baseline (confirmed 2026-12-07, D4: SC-7's EMC is a separate
     candidate);
   - continue IM-A0 A0.1 and A0.2 as QM-side diagnostics.
4. **Q-AI.4, publications.**
   - Recommended: the software paper (JCIM) stays as decided; the predictive work becomes the second paper.
   - Decision 12 of publication.md (the summary PDF waits until the MD reproduces experiment) stays for now and is revisited
     after AI-3.
