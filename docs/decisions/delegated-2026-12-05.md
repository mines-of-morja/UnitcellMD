# Decisions taken under the author's delegation, 2026-12-05 (open to overrule)

The author, 2026-12-05, after the ab initio goal and its proposal
([ab-initio-direction.md](../research/ab-initio-direction.md)): "continue as intended and make the decisions on your own in
scope of the project". Decided by the agent, for review. The scope is CLAUDE.md, so three things stay with the author:
- spec changes;
- heavy or system dependencies;
- contact with outside people.

No force-field parameter is chosen here.

## Q-AI.1 — How strict is "no experimental input"?

**Decision.**
- No experimental number sets a parameter of the predictive model. Its parameters come from quantum chemistry on molecules
  and clusters, by a method fixed before any condensed-phase run.
- A method calibration is allowed only if it meets four conditions:
  - it is declared;
  - it is fixed before the systems it is used on are simulated;
  - it is made on experimental data of systems disjoint from those predicted;
  - the uncalibrated result is reported next to the calibrated one.

  An example is one global scale on a whole energy term.
- Allowed inputs besides QM: physical constants, the state point (T, p, composition), the choice of QM method and of the
  functional form, and the MD protocol.

**Why.**
- Calibrating a method is not fitting parameters. A method calibration made on other systems still predicts the new one, and
  reporting both numbers shows how much the calibration carries.
- The strict version (calibration never allowed) stays available as the uncalibrated column.
- The case is real: BAMBOO aligns its densities to experiment.

## Q-AI.2 — The route

**Decision.**
- **Main route R1:** a polarizable force field from quantum chemistry. Charges and Drude polarizabilities come from QM;
  exchange, dispersion and induction terms are fitted to SAPT energies (or to `cbs` totals, if AI-1 finds no adequate SAPT
  level); bonded terms come from QM scans.
- **R2 (an ML potential trained on DFT):** later, as an independent condensed-phase reference.
- **R3 (DFT MD):** not planned.

**Why.**
- Transport needs about 100 ns per state point. On one MI50 that rules out R2 and R3 for production.
- R1 keeps one term per physical effect, which is what answers "why" (counterfactual runs).
- It runs through the existing pipes: ADR 0008 parameter sources, the OpenMM Drude support that M4-0 checked in the gas
  phase.

## Q-AI.3 — The empirical track

**Decision.**
- **SC-7 (EMC LJ fitted to measured ρ and ΔH_vap): on hold.** Its design and step 0 stay as data. It is not cancelled: if
  the author wants a better empirical baseline for the software paper, it resumes unchanged.
- **M3 (ζ from n_D): on hold, superseded.** Explicit polarization replaces ζ in R1. The model's own n_D becomes a test.
- **M1, with Lehnert's model, is the empirical baseline,** frozen as it is.
- **The Gruber studies on the GPU continue.** They test the baseline against new data, and those data become test data for
  R1.
- **IM-A0** (its questions were open):
  - **Q-A0.1:** JJ06 stays in the baseline. The cited Li⁺ LJ is a diagnostic only. The Li⁺ terms of R1 come from QM (AI-2).
  - **Q-A0.2:** the printed Wang & Wu table is enough for a gas-phase diagnostic. The original is read before any other use.
  - **Q-A0.3:** A0.3, the liquid diagnostic, is on hold with SC-7. It served the empirical route, and its precondition (SC-7)
    is on hold.
  - **Q-A0.4:** A0.1 (the Li⁺ (σ, ε) map against our QM binding) and A0.2 (read Dang's original) may start. They are CPU
    and literature work and choose nothing. A0.1 shows how far a 12-6 Li⁺ term can follow QM, which AI-2 needs.
    Unblocking issues #25 and #26 on GitHub is left to the author's next board update.

**Why.** An empirical fit improves the baseline, not the predictive model. GPU and CPU time goes to the route that serves the
goal. The baseline stays reproducible, because it is the comparison that shows what fitting hid.

## Q-AI.4 — Publications

**Decision.**
- The software paper (JCIM Application Note, earliest 2027-05-11) stays as decided on 2026-11-21. Its application case is
  the validated chain and the empirical baseline.
- The predictive work becomes a second paper.
- Decision 12 of publication.md (the summary PDF waits until the MD reproduces experiment) is unchanged. It is revisited
  after AI-3, the first measured error of the ab initio method.

**Why.** The six-month rule and the software focus of JCIM do not depend on the route. The predictive claim needs AI-3 and at
least one prospective prediction, and neither can be finished by May 2027 with certainty.

## AI-1 — QM method ladder: protocol and pass criteria

**Decision.**
- **Reference:** CCSD(T)/CBS by the S66 protocol. It must reproduce four published S66 values (gate 1) before it serves as a
  reference.
- **Candidates:** SAPT0, sSAPT0, SAPT2+ and SAPT2+(3)δMP2, judged on four S66 dimers and four Li⁺–carbonate complexes.
- **Choice:** the cheapest level within max(0.5 kcal/mol, 2 %) everywhere, and within 0.5 kcal/mol on EC − DMC, becomes the
  fitting level (gate 2).
- Details and the rule if no level passes: [tools/qm/README.md](../../tools/qm/README.md), "AI-1". Jobs queued 2026-12-05
  (CPU).

**Why.** Rule 4 of publication.md comes first: a method reproduces a published number before it produces one that has none.
The tolerances are fixed before the runs. The 0.5 kcal/mol band on EC − DMC is about a tenth of the 6.2 kcal/mol that QM
puts between the two solvents, the quantity that decides the Li⁺ shell.

## Order of work

1. AI-1 runs (CPU queue).
2. AI-0 (parameter-origin audit) and AI-4 (prediction protocol) are written meanwhile; they need no compute.
3. AI-2 (R1 design) is drafted, and completed with AI-1's level.
4. AI-3 (DMC pilot) needs AI-2 and the spec decision below.

**Stays with the author:**
- **The spec extension R1 needs:** Drude particles and Thole pairs, and probably a non-LJ pair form (spec v0.1 has 12-6 LJ
  only). AI-2 will propose it; nothing under `spec/` changes without the author.
- **Prospective predictions:** which properties, and with which experimental partners (AI-4 lists candidates).
