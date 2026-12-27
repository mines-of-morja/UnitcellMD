# 0030 — `ucmd-inverse`: a component that models the measurements backwards, for diagnosis only

- **Status:** accepted 2026-12-24 by the author ("ADR 0030 is approved yes, go ahead"). Proposed the same day by Claude
  Opus 5.6 (`claude-opus-5-6`), after the author had asked for the repository.
- **Context:**
  - M1 is too slow, and issue #105 asks why. The evidence lies in separate studies: the 1 M scan, SC-7's neat-EMC map, the
    SAPT pairs, the viscosities. Nothing combined them.
  - The author asked (2026-12-24) for a repository that models the experiments backwards: what the MD should produce, why, and
    which mistakes the force field makes.
  - An inverse model can turn into a fit to experiment. ADR 0027 and decision F1 of
    [forcefield-iteration.md](../design/forcefield-iteration.md) forbid that.
- **Decision:**
  1. `ucmd-inverse` is a fifth repository, Python with NumPy only. It reads committed result files and the literature ledger
     as a hashed snapshot of one commit of this repo. It imports no other component and runs no MD.
  2. **Diagnosis only.** Its results are "the change required if this knob had to explain the gap". They are never a
     parameter, and never in a format the builder reads.
  3. Every result lists the experimental data it used. A change chosen because of such a result is not validated by the same
     data alone.
  4. Its reading rules are written down before the results. Later changes are dated amendments.
- **Consequences:**
  - No architecture invariant and no spec format changes.
  - **Invariant 2 is not touched** (added 2026-12-27, approved by the author): `ucmd-inverse` reads no file of another component,
    only result files and the literature ledger committed in this repo. They have no spec, so each is checked on reading and
    pinned by its SHA-256.
  - **Gruber 2026 is affected.** Its κ, η and ρ at 1 M, 0–45 °C were used for the viscosity budget (level 2). They are not in the
    force-field inversion (level 3). The rest of the grid is untouched.
  - The snapshot has to be renewed by hand after new studies (`tools/make_snapshot.py`).
- **What would change it:** the author wants the component to propose parameter values. That needs an amendment of ADR 0027
  first.
