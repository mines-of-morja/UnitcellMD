# Predictions: how they are made, recorded and judged (AI-4)

- **Status:** protocol decided 2026-12-05 under the author's delegation
  ([delegated-2026-12-05.md](../decisions/delegated-2026-12-05.md)). The candidates in §5 are proposals: choosing them, and any
  contact with experimental partners, is the author's.
- **Why:** the project's goal (author, 2026-12-05) is to tell an experimentalist what a measurement will give, and why, before
  it is made ([ab-initio-direction.md](ab-initio-direction.md)). A prediction counts only if it was recorded, with its
  uncertainty, before the comparison.

## 1. Two kinds

| kind | the measurement | what makes it a prediction |
|---|---|---|
| retrospective | exists | the model and protocol are frozen (tagged) before the first condensed-phase run of that system; nothing is refitted after the comparison |
| prospective | does not exist yet (a literature search, in the ledger, found none) | as retrospective, and the record is public and dated before the measurement |

Retrospective predictions measure the method's error. Only prospective ones show the goal is met.

## 2. The record

One file per prediction, `docs/research/predictions/P-NNN.md`, written once and never edited afterwards. Later comparisons
are appended below a line. It holds:

- **What:** the property, its definition and frame (e.g. the t₊ frame of ADR 0013), the system and the state point.
- **The number:** value and uncertainty, split into:
  - statistical: the spread over ≥ 4 independent replicas (publication rule 2);
  - method: the error of the same property class on the known systems of the validation set (AI-3 and its successors),
    stated as a bias and a spread;
  - parameter: the change when the parameters come from the neighbouring QM level (AI-1 gives two adjacent levels).
- **The model:**
  - the package hash and its parameter sources with versions;
  - the param_origin table (AI-0), which must show no experimental class in a parameter (the Q-AI.1 rule);
  - the empirical baseline it is compared with (§5, rule 3), by package hash: M1, frozen (Q-AI.3, D4 of
    2026-12-07);
  - engine, bridge and builder tags; container digests; the study and its `run.toml`.
- **The why:** the mechanism behind the number, each statement backed by a counterfactual run with one term changed. The
  standard set:
  - induction off;
  - the Li⁺–EC binding set equal to Li⁺–EMC;
  - the ion–ion cross terms removed from the Onsager matrix (κ_NE).

  A statement without a counterfactual is labelled as interpretation.
- **Dating:**
  - the commit and a git tag `prediction-P-NNN` in this repository, pushed;
  - for prospective predictions also an archive with a DOI. The archive itself is still open in publication.md.

## 3. Judging

- The comparison uses the measured points and their uncertainties (publication decision 8), not a fit through them.
- **Agreement:** the difference lies within the combined uncertainty (the prediction's plus the measurement's).
- A miss is reported with its size and becomes part of the method's error. The model is not refitted to it. If the model
  changes afterwards, the next prediction gets a new record.
- Every judged prediction goes into one table, hits and misses alike. That table is the project's track record.

## 4. What the method must show first

Before the first prospective prediction:
- AI-1 (QM level fixed by gates);
- AI-3 (neat DMC predicted, method error measured);
- one electrolyte state point predicted retrospectively: 1 M LiPF₆ in EC:EMC 3:7 at 20 °C, against the test data already
  in the ledger (ρ, η, κ, t₊, DRS shell).

## 5. Candidate prospective properties (proposals; a literature search comes first for each)

- **Li⁺ shell composition in the Gruber ternary EC:DMC:EMC, with and without VC.**
  - Measurable by dielectric spectroscopy like Self 2024 (the free-EC amplitude), or by Raman.
  - The shell is where the model's "why" is strongest.
- **The concentration of maximum κ for an EC:EMC ratio not yet measured,** and the shift of that maximum with the ratio.
  - It needs κ over c at one temperature, a routine measurement.
- **The thermodynamic factor and t₊ in a VC-containing electrolyte.** Both need concentration cells or eNMR, so this is
  more demanding.
- **Pressure dependence of ρ and κ.** Rarely measured; the barostat and the analysis exist.

**Selection rule:**
- a candidate must be measurable by a partner within months;
- it must be predictable within the method's demonstrated error;
- its outcome must discriminate: the model and the empirical baseline must predict differently by more than the combined
  uncertainty.
