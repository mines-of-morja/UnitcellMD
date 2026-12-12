# Decisions taken under the author's delegation, night of 2026-12-06/07 (open to overrule)

The author, 2026-12-07 ~00:45 CET, before going to sleep: "make good decisions with your own reasoning about the engine
and look into the project … The computer will stay on over night, so the dynamics can continue." Status: decided by the
agent (session claude-gruber), for review. Nothing in this file chooses a force-field parameter, changes `spec/`, or pushes.

## N1 — continue the no-VC NVT probe 176d on the idle GPU

**Decision.** `ucmd_queue.py continue j20261203-002048-176d`. It is the author's own request of 2026-12-03 ("use the night"),
stopped by this agent the same night only so that the VC chain went first. The note at the time said "continue it later".
It resumes from its checkpoint (0.75 of 10 ns) and needs about 4 GPU hours. **What would change it:** the author wanting
the GPU for something else; then `ucmd_queue.py stop 176d` checkpoints it again.

## N2 — analyse the second NVT batch and pool six segments

**Decision.** The batch-b analysis goes through the queue as CPU jobs at p5, behind the running Psi4 job, using the same
scripts and arguments as batch a. summary_260412 is then rebuilt over all six 20 ns segments (a1–a3, b1–b3), with the error
as the standard error over the six. a*k* and b*k* start from the same NPT end state, with new velocities and the first
500 ps skipped. They are treated as independent and the batch means are printed beside the pooled value, so any
difference shows. **What would change it:** the batch means disagreeing beyond their errors. Then the pooled error is
optimistic and the report must say so.

## N3 — the Yeh–Hummer correction is shown as an upper bound

**Decision.** The summary still shows D corrected with the *measured* η (2.83 mPa s), because published work does that. It
now says this is an upper bound. The correction belongs to the simulated fluid, and V-1 measured the same force field's η
in 1 M EC:EMC at 20 °C as 12.8 ± 1.7 mPa s, 4.2× the experimental value. The 4.2× ratio is printed as an analogy: the
correction would be about 0.10 instead of 0.41 × 10⁻¹⁰ m²/s. That ratio is **not applied**, since this mix (with DMC and
VC, at 25 °C) has not been simulated. **What would change it:** a Green–Kubo η of this mix (N4).

## N4 — no viscosity run of the Gruber mix started tonight (proposal only)

**Not done, proposed.** A Green–Kubo η of the Gruber box would settle N3, and trial T4 for this mix.

- **Protocol:** V-1's (the study `2026-11-28_v1-viscosity-gk`, tensor every 2 fs, ADR 0020 target).
- **Cost:** about 4.6 GPU h/ns. V-1's 7036-atom box ran at 9.6 ns/day; this box has 12,975 atoms. Six runs of 1 ns, like
  V-1's 1 M set, are about 28 GPU hours.
- **Why not started:** it needs the engine of the unpushed worktree `ucmd-engine-visc` (spec 0.1.1 pressure tensor, still
  awaiting approval). It would also hold the GPU for more than a day. Both are the author's call.

## N5 — GitHub issues

- **#27 (M3, ζ from the refractive index):** already done by another session in the worktree `UnitcellMD-wt27`: two local
  commits, not pushed, note `docs/research/zeta-ecc.md`. Result: ζ_ECC = 0.721 ± 0.001 for both mixes, against Lehnert's
  fitted 0.75. Left untouched. It needs the author's review and permission to push and open the draft PR.
- **#26:** blocked on the author's Q-A0.4. Not touched.
- **#8–#11 (trials T3–T6):** discussions for the author. No comments posted, because the repository is public and nothing
  is pushed or posted overnight.

# Second set, 2026-12-07 afternoon (author: "push and merge into main. What about the GPU … What decisions are still
# open? Make good decisions by focusing on the project scope")

## N6 — #27 merged

PR #34 (another session's branch, pushed by it at 13:39) was marked ready and merged with a merge commit (954c8e2), which
closed #27. Before the merge, one commit fixed the documented test command, which failed with an ImportError from the
repo root, and updated the note's status line. The merge does **not** approve the note's proposed S6 sensitivity run
(about 40 GPU h, ζ 0.721 vs 0.75).

## N7 — the GPU goes to SC-7 step 1a (the project's critical path)

- **Why this, and why now:** T4 is decided ("solvent too viscous", #9 closed). Its next step is M2, which is SC-7. SC-7's
  design and its fit order are the author's own (approved 2026-11-28), and its GPU work waited only "behind the V tasks",
  which are done.
- **The conditions of Q1 hold:** the script is committed; Goldberg 2026 is read (`checked_vor: true`); its 40.35 kJ/mol
  lies inside the 40.5 ± 1.0 band, so the target stands. The density target `oh2018_table1_emc_density_nd` is read.
- **Study:** `studies/2026-12-07_sc7-step1a` (3 liquids on the GPU, p3) and `…-gas` (9 gas runs on the CPU, p3). The
  points are s_ε ∈ {1.00, 0.85, 0.70} at s_σ = 1.00: probe values of the approved map, not parameters.
- **One stated deviation:** gas γ = 1 instead of step 0's 5 ps⁻¹. That is the statics scheme the protocol note asks for;
  the configurational averages are independent of γ to leading order.
- **The claim:** SC-7 is claimed by `unitcellmd-b4`, a session no longer listed. This agent continues the task.
- **What would change it:** the author preferring another use of the GPU. `ucmd_queue.py cancel` stops it at no cost to
  anything else.

## N8 — A1.7 NaCl run resumed — WITHDRAWN the same hour

**Withdrawn 2026-12-07 ~14:40:** the author had put the study on hold at 13:49 that day (commit "A1.7 NaCl study on hold
after the 2026-12-03 crash", the study README's "Status": a temperature of 280.6 K against 298.15 K is unexplained, and the
protocol predates ADR 0020). That commit sat on a local branch this agent had not read. Job `cba7` was cancelled while still
queued, before it ran: the run's data and `status.json` are unchanged. The text below is kept as the record of the mistake.


`nacl_m3_w4000` (the author's approved A1.7 study) was orphaned on 2026-12-03, when the power loss damaged its job file.
It stopped at 35.3 of 42 ns, with a checkpoint. It is resubmitted at p2, behind SC-7, to continue from that checkpoint:
about 3 GPU h to finish approved work. If the trajectory proves truncated, the run is reported, not restarted from zero.

## N9 — no viscosity run of the Gruber mix (N4, now decided)

T4's own sequence is "M2 (SC-7), then V-1 again". SC-7 will change the LJ types of EMC and, through the held-out DMC test,
possibly DMC's. A 28 GPU-h η of the Gruber mix on today's model would describe a model about to be replaced. It is
deferred to after SC-7, where it becomes part of "V-1 again". The Gruber summary already states its Yeh–Hummer
correction as an upper bound.

## N10 — Q-A0.4 (#26): already answered "yes" by the author on 2026-12-05

**Corrected:** `docs/tasks.toml` (IM-A0, progress) records that the author answered Q-A0.4 "yes" on 2026-12-05. A0.2's
reading (Dang 1992: original not accessible; abstract and secondary sources, ledger entries, design §2 paragraph) is in the
integration of N11. So #26 is done, and its `blocked` label is stale. The pull request of N11 closes it. The text below was
written before that was seen.


A0.1 has already run and been merged (PR #28), so the default "yes, CPU and literature only, chooses nothing" is in effect
already. The issue asks for the author's answer *by a comment*, and a comment under the author's account is theirs to
post. Nothing was posted.

## Still the author's (not decidable under delegation)

- Approval of the Raman design (`docs/design/raman.md`). Recommendation: keep it parked until SC-7 has a new EMC, since
  spectra of the old model would be redone.
- Rotating the queue token: an action on the author's machine and account.
- The failed Psi4 jobs 2826 and a46b, and the stuck 6c23 (`--after` a failed job). They belong to the session
  `unitcellmd-ai`; the tolerance is not ours to change.

## N11 — the local work of 2026-12-03…07 goes to main, without the run outputs

**Situation.** The main checkout's branch `claude/26-dang-li-original` was never pushed. It held 14 commits from several
sessions: the ab initio route (AI-0 to AI-4), AI-1 (QM), the #26 reading, the NaCl hold, the data-disk check, and the Gruber
configs. It also held about 2 GB of run outputs from this agent's chain layout (`chain/dt/*`, `chain/tcom*/`:
trajectories, checkpoints), packages, Psi4 scratch files and result files carrying machine paths. GitHub refuses files over
100 MB, and the project's rules forbid large outputs and absolute paths, so the branch could not be pushed as it stood. Main
was 14 commits behind the project's real state.

**Decision.**
- **Replay.** The 14 commits are replayed in order onto `origin/main` (branch `claude/integrate-local-2026-12-07`), each
  keeping its author and message. Left out of every commit:
  - the chain run folders, `studies/*/packages/` and `*.err`;
  - the Gruber NVT `result/` files (machine paths; they stay local, where `summary_260412/build.py` reads them);
  - the generated summary PDFs (`summary_260412/out*`; rebuilt by `build.py`);
  - `psi.7.clean` and `timer.dat`.
- **Conflicts, resolved as unions:**
  - the literature ledger: 3 Dang entries next to main's VC entry, checked as an exact union of both sides;
  - `.gitignore`;
  - `tools/ffcheck/README.md`: both new sections;
  - `docs/tasks.toml`: the more specific `waits_for` together with main's `progress`.
- **New `.gitignore` rules** keep the chain run folders and these outputs out from now on.
- **Untouched:** the original branch and the main checkout's working tree. The queue runs from that working tree, and
  other sessions work in it.
- **After the merge:** the sessions that commit to `claude/26-dang-li-original` should continue from `main`. Their next
  rebase skips the replayed commits only where the patches are identical, so the commits that changed have to be dropped
  by hand. Nothing is lost: the branch stays as it is.

**What would change it:** the author wanting those outputs versioned (then Git LFS or a data repository, not this repo),
or wanting this work unpublished for now (then the pull request is reverted).

## N12 — SC-7 step 1b follows step 1a automatically, by a rule fixed before the result

- **Why automate:** the step-1a liquids finish at about 20:30. Without a chain the GPU would sit idle overnight, and step 1b
  is the next step in the approved order (design §6 item 1, §7).
- **How:** `studies/2026-12-07_sc7-step1a/chain_1b.sh` (queue job `9bc9`, `--after` the liquids) analyses step 1a, then
  places step 1b with `place_1b.py` and submits it. The rule is in that README, "Step 1b placement", written before any
  liquid result.
- **The rule:** s_σ = 0.98 at the linear ΔH_vap crossing.
  - It stops instead (submits nothing) if the crossing lies outside the map, or if linear and quadratic disagree by more
    than 0.02 in s_ε.
  - The 0.02 is procedural, not a physical parameter or an acceptance criterion: at about 40 kJ/mol per unit of s_ε, it
    is about 0.8 kJ/mol, inside Q1's ±1.0.
- **Where the chain ends:** at step 1b (amended by N13: the solve now runs too; it computes and starts nothing).
  **The solve and the three-seed confirmation are not automated.** They produce the
  candidate EMC model, which is reported to the author against the targets fixed in the design before any further use.
- **What would change it:** step 1a's liquids failing (the chain then never starts, because a failed predecessor never
  releases it), or the author preferring to look at step 1a first (`ucmd_queue.py cancel 9bc9`).

## N13 — the SC-7 solve is computed automatically after step 1b; the confirmation is not

- **Author's request (evening of 2026-12-07):** "what must be solved? If nothing, continue with the project
  implementation." Nothing was blocking on the author: #36 merged, the remaining open PR (#41) belongs to another
  session. SC-7 is the critical path (T4: the solvent is too viscous; next M2 = SC-7, then V-1 again).
- **What:** `solve.py` (design §4 item 3, the "2 × 2 solve with a test" of the design's code list) and `chain_solve.sh`.
  `chain_1b.sh` queues the solve job `--after` both step-1b jobs. The rule is in the study README, "Solve", written
  before any step-1a liquid result was read.
- **Why this is not a parameter choice:** the solve only evaluates a rule that the approved design fixes ("Nothing is
  tuned by hand"); its output is either a *candidate* inside the map or the *next map point*. It writes
  `result/solve.json` and submits nothing.
- **Still the author's:** the three-seed confirmation (design §4 item 4), and any use of the candidate. N12's line on this
  stands.
- **Procedural choices made here:** rounding to three decimals (as step 1b); "inside the map" means s_ε 0.70–1.00 and
  s_σ 0.98–1.00, with no margin; Monte Carlo with 4000 independent normal draws, seed 20261274.
- **What would change it:** the author preferring to see step 1b before the solve (cancel the solve job), or a different
  rule for points just outside the map.
