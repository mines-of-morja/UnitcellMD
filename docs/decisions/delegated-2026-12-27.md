# Decisions of 2026-12-27: review tasks and open pull requests (delegated; open to overrule)

**Decided by Claude Opus 5.6, `claude-opus-5-6`, under PyProgMo's delegation.** The author wrote on 2026-12-27:
"coordinate with the other sessions. spawn agents that work on the topic to solve the issues, open prs, suggest fixes and
merge the fixes into main. make the decisions in alignment witht he project scope."

The author did not choose the points below personally and may overrule each. Nothing here changes `spec/` or `CLAUDE.md`,
chooses a force-field parameter, loosens a tolerance, or starts a GPU job.

## Decided

| | decision | where | state on 2026-12-27 |
|---|---|---|---|
| D1 (RV-4) | t₊^VOL stays Eq. 3 of A1.5, with EC + EMC as one mass-weighted solvent, and is named the **lumped-solvent VOL**. Every reported value states δ, its difference from the two-solvent volume average | #149, ucmd-analysis#21 | open |
| D2 (RV-14) | `opls-pol` (R0) and `qm-pol` (R1) pin all library templates they use by SHA-256; a changed template stops the build | ucmd-builder#13, note in ADR 0014 (#160) | merged |
| D3 (RV-5) | ADR 0020 says which temperature a configurational thermometer reads: T\* for molecule centres to O(Δt²), T_half for a single harmonic mode. RV-5 had proposed "measured, not derived"; that is not used | ADR 0020, section of 2026-12-27 (#163) | merged |
| D4 (RV-10, points 2 and 6) | One branch name rule in CONTRIBUTING.md; A1.7 says that the compressibility is not implemented | #161 | merged |
| D5 (RV-7, part of point 1) | Two known-answer tests for the MSD in a harmonic trap. Their tolerances (1e-12 A² from a round-off bound; 5 exact standard errors) were fixed before the first run | ucmd-analysis#29 | merged |

**On D1.**
- On the T1 pilot δ = −0.023 ± 0.019, larger than the A/B band of 0.010 but not resolved. Values already reported stay.
- The two-solvent value (`t_plus_VOLsp_A/B`) is an opt-in and replaces no default.
- The comparison with eNMR (task A2.4) uses either the two-solvent value or the lumped value with its δ, because eNMR
  measures in the volume-fixed frame (ADR 0013, item 1).
- ADR 0013's consequence "a comparison across frames goes through Eq. (2) or Eq. (3)" holds exactly for Eq. (2) only.
  Eq. (3) is exact for one solvent, or for solvents with equal partial specific volumes.
- That Lehnert 2025 also lumps the two solvents is inferred from their equations, not stated in the paper.

## Merged after review

Each pull request was read in full, by this session or by a review agent whose findings this session checked, and its CI
was green.

- **UnitcellMD:** #153, #154, #159, #160, #161, #162, #163
- **ucmd-analysis:** #22, #24, #27, #28, #29
- **ucmd-builder:** #9, #12, #13
- **ucmd-engine:** #10
- **ucmd-ff:** #2

## Left to the author

- **#148** (new component `ucmd-inverse`): it changes `CLAUDE.md`.
- **#151** (NaCl reference for the TDF): the questions of A1.7 §9.6 on the reference, the criterion and the GPU time.
- **The source of ν per solvent** for the two-solvent VOL frame: a physical parameter.
- **#157:** the queue test `[timeout-wrapper]` asserts exactly one signal, which `timeout` does not promise.
- **#150:** the verdict rule in README §10 E has no error condition in case (a).
- **Raman (D8):** the level of the QM polarizabilities.
- **Review tasks** RV-1, 2, 3, 6, 8, 9, 11, RV-7 (points MDAnalysis and argon NVT), RV-10 (points 1, 3, 4, 5), and which
  EC R0 and R1 use once Caleman's EC is in the library set.
