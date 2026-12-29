# Decisions of 2026-12-27: review tasks and open pull requests (partly delegated; open to overrule)

**Part A is the author's; Part B was decided by Claude Opus 5.6, `claude-opus-5-6`, under PyProgMo's delegation.** The author
wrote on 2026-12-27:
"coordinate with the other sessions. spawn agents that work on the topic to solve the issues, open prs, suggest fixes and
merge the fixes into main. make the decisions in alignment witht he project scope."

The author did not choose the points of Part B personally and may overrule each. Nothing in Part B changes `spec/` or
`CLAUDE.md`, chooses a force-field parameter, loosens a tolerance, or starts a GPU job.

## Part A: the author's decisions

Claude asked these questions with a recommendation; the author answered all of them with "I take your recomendations, go
ahead" (2026-12-27).

| question | decision | where |
|---|---|---|
| Merge #148, the component `ucmd-inverse`, with two lines in `CLAUDE.md`? | yes | merged (44e2e70), ADR 0030 |
| #150: tighten the verdict rule on the L₊₊ gap, before the job runs? | yes: outcome (a) also needs a 20-block SEM ≤ 0.1; (b) states its two conditions in words | merged, README §10 E of the study |
| #151: accept Mester & Panagiotopoulos 2015 as the TDF reference, with the criterion, and run the short pre-test? | yes. Not asked: the 2 fs time step and the full study of up to 4 GPU days | #151, merged; the study itself follows |
| #157: should the `timeout` case of the queue test check for a clean stop with a checkpoint, not for one signal? | yes | #166, merged |
| #158: raise the limit of rule R8 from 2.64 to 3.36 SE before the run (about 15 % false alarms, now 5 %)? | yes | applied: ucmd-inverse#3 (design, code) and #169 (study README), both merged 2026-12-28 |

On 2026-12-28 the author answered four more questions, again asked with a recommendation, with "okay, go ahead":

| question | decision | where |
|---|---|---|
| Limits of the NaCl pre-test (Step 0), which failed correct engines too often? | 0.5 K or 2 SE for the displayed temperature. CPU against GPU: 2.7 combined SE, with a CPU run of 60 ps instead of 20 | #173, merged; the simulation behind it is `false_alarms.py` there |
| A separate run on the engine from before ucmd-engine#28 (about 30 CPU minutes), to check whether the thermostat defect explains the 280.6 K? | yes, through the workstation's queue; reported only | `studies/2026-12-28_nhc-order-rigid-water`, prepared, not run |
| ucmd-engine#27: what should a restart with `--force` and other energy terms do? | stop with an error | ucmd-engine#29, merged |
| Tag a new ucmd-ff version, so that ucmd-engine gets the fix of ucmd-ff#1? | yes | ucmd-ff `v0.1.1`, ucmd-engine#30, merged |

## Part B: decided under the delegation

| | decision | where | state on 2026-12-27 |
|---|---|---|---|
| D1 (RV-4) | t₊^VOL stays Eq. 3 of A1.5, with EC + EMC as one mass-weighted solvent, and is named the **lumped-solvent VOL**. Every reported value states δ, its difference from the two-solvent volume average | #149, ucmd-analysis#21 | merged |
| D2 (RV-14) | `opls-pol` (R0) and `qm-pol` (R1) pin all library templates they use by SHA-256; a changed template stops the build | ucmd-builder#13, note in ADR 0014 (#160) | merged |
| D3 (RV-5) | ADR 0020 says which temperature a configurational thermometer reads: T\* for molecule centres to O(Δt²), T_half for a single harmonic mode. RV-5 had proposed "measured, not derived"; that is not used | ADR 0020, section of 2026-12-27 (#163) | merged |
| D4 (RV-10, points 2 and 6) | One branch name rule in CONTRIBUTING.md; A1.7 says that the compressibility is not implemented | #161 | merged |
| D5 (RV-7, part of point 1) | Two known-answer tests for the MSD in a harmonic trap. Their tolerances (1e-12 A² from a round-off bound; 5 exact standard errors) were fixed before the first run | ucmd-analysis#29 | merged |
| D6 (ucmd-engine#21) | `constraint_forces` also accepts a residual of 4 ε times the summed force magnitudes. This is a rounding bound (worst case about 3.5 ε), not a looser tolerance: it decides only where a constraint's own terms cancel to below about 10⁻⁵ of that sum | ucmd-engine#26 | merged |
| D7 | RATTLE also acts before the thermostat's second half step, in the engine and in the bridge. This corrects the order approved in E2.5 §2 | ucmd-engine#28, E2.5 §7 (#168) | merged |

**On D1.**
- On the T1 pilot δ = −0.023 ± 0.019, larger than the A/B band of 0.010 but not resolved. Values already reported stay.
- The two-solvent value (`t_plus_VOLsp_A/B`) is an opt-in and replaces no default.
- The comparison with eNMR (task A2.4) uses either the two-solvent value or the lumped value with its δ, because eNMR
  measures in the volume-fixed frame (ADR 0013, item 1).
- ADR 0013's consequence "a comparison across frames goes through Eq. (2) or Eq. (3)" holds exactly for Eq. (2) only.
  Eq. (3) is exact for one solvent, or for solvents with equal partial specific volumes.
- Lehnert 2025's frame rules also have one solvent component with one ν₀. That its velocity is mass-weighted, as in
  Eq. (3), is inferred, not printed.

**On D7.**
- The last half kick leaves velocities along the constraints. The Nosé–Hoover chain and CSVR counted them, and RATTLE then
  removed them, so constrained molecules ran too cold: 278 K instead of 300 K in the new tests.
- Unaffected: runs without constraints, without a thermostat, and Langevin runs. So every electrolyte run with flexible bonds
  stays as it is.
- Affected on record: the cancelled NaCl/SPC/E run (280.6 K instead of 298.15 K) and arm X of V-3 (below 0.1 K). A trial
  in a small box supports that this explains the 280.6 K (`studies/2026-12-28_nhc-order-rigid-water`); the full run is open.

## Merged after review

Each pull request was read in full, by this session or by a review agent whose findings this session checked, and its CI
was green. The exceptions are named below the list.

- **UnitcellMD:** #148 to #154, #158 to #169, #172, #173, #175
- **ucmd-analysis:** #21, #22, #23, #24, #27, #28, #29
- **ucmd-builder:** #9, #12, #13
- **ucmd-engine:** #10, #26, #28 to #31 (for #28, another session's independent NumPy port of the step gives the same result)
- **ucmd-ff:** #2, #3
- **ucmd-inverse:** #3

**Added on 2026-12-28, this session's own work and read by nobody else:** ucmd-engine#29 to #31, ucmd-ff#3, #172, #175.
They have tests or checks that fail without the change, except the documents (#172, #175) and the version number (ucmd-ff#3).

## Left to the author

- **The NaCl study for the TDF** (A1.7 §9): the time step (1 or 2 fs) and the GPU time of the full study.
- **The source of ν per solvent** for the two-solvent VOL frame: a physical parameter.
- **Raman (D8):** the level of the QM polarizabilities.
- **Review tasks** RV-1, 2, 3, 6, 8, 9, 11, RV-7 (points MDAnalysis and argon NVT), RV-10 (points 1, 3, 4, 5), and which
  EC R0 and R1 use once Caleman's EC is in the library set.
