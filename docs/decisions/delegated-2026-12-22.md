# Decisions of 2026-12-21 and 2026-12-22: the engine cross-check and the open issues (partly delegated; open to overrule)

**Decided (PyProgMo, 2026-12-21, and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-22 under PyProgMo's delegation).**

On 2026-12-21 the author asked for an agent per open issue ("try to resolve them, if possible create a PR, keep the scope
of the project in mind"), then answered three questions about the engine cross-check D1 of #105. Later that day the author
delegated the remaining choices: "continue. spawn agents that work on the tasks to make good decisions."

So this file has two kinds of decisions, and they are kept apart:

- **Part A, the author's:** the author chose, on a question Claude asked.
- **Part B, delegated:** Claude chose under the delegation. The author did not choose these personally and may overrule
  each of them. Each is also marked in the document it changes ("Decided 2026-12-22 by Claude Opus 5.5 … open to
  overrule").

The first round of pull requests (#106, #113, #114, #115, #116, merged by the author on 2026-12-21) recorded no choices of
their own; they corrected and completed documents. Nothing here changes `spec/` or `CLAUDE.md`, chooses a force-field
parameter, loosens a tolerance or moves a band.

## Part A: the author's decisions

| question | decision | where it is written |
|---|---|---|
| D1 thermostat target (#105) | "go ahead": OpenMM's `NoseHooverIntegrator` holds the half-step kinetic energy, so the reference arm's target is T₀ + (1/3)·ΔT_half = 300.16 K, not V-1's T₀ − (2/3)·ΔT_half = 294.12 K. The three queued jobs (`j20261221-091408-efa7`, `-f81c`, `j20261221-091409-c797`) were cancelled before they started and queued again with the new target | `studies/2026-12-21_emc-openmm-crosscheck` README §2, §7 |
| D1 readings (#105) | "yes": readings A (within 2 SE), B (more than 2 SE, at most 10 %) and C (above both), confirmed before any run | same README §5 |
| D1 priority | "yes": the three jobs at priority 1 | queue |
| the open choices | delegated to Claude (Part B) | this file |

**Result of D1 (2026-12-22): reading A.** D_EMC from plain OpenMM is 1.0177 ± 0.0140 times ours, within 2 SE; all
validity checks pass. The engine's dynamics agree with OpenMM's for this model, so M1's slow transport belongs to the force
field. Recorded in the study README §8 and `result.json` (#134).

## Part B: chosen by Claude under the delegation

| | decision | PR | state on 2026-12-22 |
|---|---|---|---|
| B1 | ADR statuses: 0025 accepted, narrowed; 0023 accepted; 0018, 0019, 0022 stay in force; 0020 stays, item 2 amended | #125 | merged |
| B2 | Li⁺ SAPT(DFT) results invalid; a dispersion plausibility range; the AI-1b verdict without Li⁺ (#118) | #126 | merged |
| B3 | a shared completion check for every `ucmd run` script; exit 3 means "submit again" (#120) | #127 | merged |
| B4 | the open points of #82: VDOS without a mean, tests A9.1(b) and A9.3, the D± frame | ucmd-analysis#17, #129 | merged |
| B5 | V-1's `analyse_system` leaves out a run without a passed T_com check (#119); M1 too viscous mainly because of its solvent (#105) | #130 | merged |
| B6 | a backend refuses an output it does not write (#117); recommendations, no decision, on the queue's GPU build and on job `81c0` | ucmd-engine#9, #132 | merged |

### B1. ADR statuses (#125)

- **ADR 0025: accepted, narrowed** to the role ADR 0027 (Q27.3) gives it: ζ from QM is a reported number. It sets no
  charge and starts no GPU run. QM level: R1's molecular α (M06-2X/aug-cc-pVTZ), no new QM. Frequency: static, because
  the pinned Psi4 cannot give α at 589 nm at that level. Density: the ledger's. Pass criterion: none.
  - *Rejected:* leaving it proposed (Q27.3 sends the choices to it); withdrawing it (AB-2's rules would have no home).
- **ADR 0023: accepted.** All seven items are in the engine's `main` since 2026-12-04; `validation/ipi` passes against ASE
  with criteria fixed beforehand.
- **ADR 0018, 0019, 0022: stay in force.** Gaps are named, not fixed: the CHANGELOG still says "not yet tagged" at 0.1.2,
  0.1.3 and 0.2.1, although all three are tagged (spec text, the author's); 0019's guard, per-client tokens and
  copy-based clients are not built.
- **ADR 0020: stays in force, item 2 amended.** T₀ − (2/3)·ΔT_half holds for a thermostat that holds the on-step kinetic
  energy; a half-step one needs T₀ + (1/3)·ΔT_half (D1, Part A). Drude packages run only with OpenMM's
  `DrudeNoseHooverIntegrator`, so the campaign's Drude targets come from the anchor's T_com, not from the formula.
- **Dang 1992** (IM-A0 Q-A0.2): not in `../Lit`, not read; recorded as an open verification item. It blocks the source of
  R1's non-overridden Li⁺ pairs before POL-D6 and any R1 production run, unless the author accepts the printed table.
- **What would change it:** a recorded choice by the author on any of these ADRs.

### B2. SAPT(DFT) with bare Li⁺ (#118, #126)

- **Decision:** the 8 Li⁺ SAPT(DFT) results are marked invalid; no number is changed. A new check needs the ratio of
  coupled to uncoupled dispersion within 0.5–1.0. The valid runs give 0.69–0.78; the 8 collapsed ones give 0.006–0.056.
  A result outside the range is saved, flagged, and the job stops; there is no retry, because the collapse is systematic.
- **AI-1b verdict without the Li⁺ rows:** it stands. aDZ fails on S66-1, -4 and -20; aTZ fails on S66-20 alone (+1.20 to
  +1.41 kcal/mol, band 0.50). S66-44 overbinds at aTZ, so "underbinds throughout" is withdrawn. The fitting level
  SAPT2+(3)δMP2/aTZ is unchanged.
- **Why:** the fault is Psi4's (already reported upstream as psi4/psi4#3681); the same code path gives values that change in
  the fourth digit between identical runs. No SAPT(DFT) result with bare Li⁺ is used until Psi4 is fixed.
- **What would change it:** a fixed Psi4 release; then the Li⁺ rows are run again.

### B3. Completion check for runs (#120, #127)

- **Decision:** new scripts that call `ucmd run` end with `tools/study/run_complete.py` (rule 6 in `studies/README.md`).
  It checks the exit status, every thermo row in order, the tensor columns and each trajectory group run.toml asks for.
  Exit codes: 0 complete, 3 continue (a stop that left a checkpoint), 1 failed, 2 no readable run.toml.
- **Rejected:** a recommendation only; a shell function; moving these studies into the driver now.
- **Not changed:** scripts of queued or running jobs (the M1 control's own check agrees with the shared rule).
- **What would change it:** a driver that runs every study; then the check moves there.

### B4. Analysis notes of #82 (ucmd-analysis#17, #129)

- **A9, VDOS:** no mean is subtracted from √m·v. A per-atom block mean removes about half of g(0), the self-diffusion
  weight (Ornstein–Uhlenbeck test). The barycentre's share of the kinetic energy is reported instead.
- **A9, tests:** the diatomic A9.1(b) and the neutral-only comparison A9.3 are added. A9.3 passes with at most 1 % of the
  peak above 500 cm⁻¹ and band areas within 2 % (measured 0.19 %).
- **A11, the D± frame:** the solvent frame (SOL) is always reported; the volume frame (VOL) when ν_e is given, as
  D±^VOL = (1 − c ν_e)·D±^SOL with the model's own ν_e from ρ(c). The TDF is paired with L block by block. A measured
  comparison names a frame only where a source read here states one.
- **What would change it:** Jo's own answer to the review; a source that fixes the frame of a measured D±.

### B5. Viscosity numbers of M1 and the diagnosis (#119, #105, #130)

- **#119:** `analyse_system` averages only runs with a passed T_com check (ADR 0020). A run that fails it, or cannot be
  checked, is listed in `excluded_runs`; `t_com_report_only=True` is the explicit opt-in for studies that only report
  the check. M1 at 25 °C becomes 7.2 ± 1.4 mPa s (×2.55) from 6 segments, was 7.6 ± 0.9.
- **#105, the reading:** "M1 is too viscous mainly because of its solvent (EMC, DMC)", without naming the Lennard-Jones
  terms; D3 decides that. It was provisional until D1; D1 gave reading A, so it stands. The reasons, rejected options and
  falsifiers are in `docs/research/forcefield-diagnosis-2026-12-21.md` §8 (with #130).
- **Smaller choices:** EMC's ΔH_vap in the plan is 54.56 ± 0.05 kJ/mol (×1.35), the value corrected to Δt → 0 (ADR 0020), not 53.17. `pairs_qm.py
  report` names a reading only for SAPT2+/aug-cc-pVDZ on all 12 pairs.
- **What would change it:** D3 against the reading (a term other than the solvent's LJ), or a failed T_com in a run that
  #130 kept.

### B6. Outputs a backend cannot write (#117, ucmd-engine#9, #132)

- **Decision:** the OpenMM bridge refuses every `[output]` key or table it does not write (`E_UNSUPPORTED`, before the
  run), and `ucmd` refuses an `.xyz` trajectory with velocities or forces. A test keeps the bridge's list equal to the
  spec's. Every output key the studies on `main` use is on the list.
- **Why:** invariant 7. The bridge comes from the build that the machine profile names, which can be older than `ucmd`. The
  `gpu-hip-mixed` bridge (`c2cc427`) ran `velocities = true` to the end with exit 0 and no velocities, in 16 run folders.
- **Not decided, for the author:** moving `gpu-hip-mixed` to `eb50e42`, the build of the `-pol` tags, after job `81c0`
  ends (recommended, with steps, in `tools/queue/docs/agents.md`); `81c0` itself, option A (finish, then a separate 1 ns
  T_com run, job `ecbc`) or B (restart the 100 ns), in `studies/2026-12-16_gruber-vc-nvt-Tm20-long/README.md`.
- **What would change it:** the engine fix merged; then every GPU tag moves to a build that contains it.

## Open points after today

The list is kept in [STATUS.md](../STATUS.md) (entry of 2026-12-22).
