# Decisions under the author's delegation, 2026-12-07 afternoon: the task board and the queue (open to overrule)

The author, 2026-12-07, about the five open points of the task-board review: "1 to 5 make the decisions with the scope
of the project in mind and keeping the documentation properly up to date". Decided by the agent (session
`unitcellmd-48`).

- **Scope used:** the overall goal is ab initio prediction of experiment (`delegated-2026-12-05.md`). M1 is the
  frozen empirical baseline, and the Gruber studies test it.
- **Read first:** the decisions taken today by session `claude-gruber` (`delegated-2026-12-07.md`, N1–N10). They
  stand, and this file does not reverse any of them.
- **Limits:** nothing here chooses a force-field parameter or changes `spec/`.

## D1 — the review PRs

- **#35 merged:** V-1 and V-2 done, V-6 released, SC-2's real blocker named.
  - V-1 and V-2 waited only for the author's review of their results.
  - The author merged those result sections in #29 on 2026-12-06. Their acceptance items are in the study READMEs.
- **#34 (M3-zeta)** was already merged by `claude-gruber` (N6). That merge does not approve the proposed
  S6 sensitivity run.

## D2 — SC-2 and the A1.5 Q2 run: written and queued

- **Study:** `studies/2026-12-07_sc2-a15-gk-velocities`. It is two 225 ps segments of the 1 M box from V-2's 1×
  end state: NVT in HIP mixed precision, then NVE in HIP double. The engine is pinned to engine `main`, which has
  SC-2.
- **Criteria C1–C6 were fixed before any run:**
  - the per-molecule label check, from the central difference of the stored positions;
  - GK against Einstein over the same window;
  - the plateau window, 5–10 ps;
  - NVT against NVE;
  - L₊₋ as a consistency statement only;
  - the stride study.
- **Why now:**
  - It finishes a task that has been open since 2026-11-27.
  - It checks invariant 4 (canonical order) for every GPU velocity the project will write.
  - It gives ucmd-analysis#2 its real-trajectory table.
  - It costs about 1 GPU h.
- **Why p4, ahead of SC-7 step 1a (p3):**
  - It is the shortest job waiting, and it completes a task.
  - It delays the critical path (SC-7, N7) by about an hour at most.
- **Jobs:**
  - `j20261207-141734-41ed` (NVT) and `j20261207-141735-856d` (NVE), GPU;
  - `j20261207-141739-0dfa` (analysis), CPU, after both.
- **What would change it:** the author wanting SC-7 first. Then `ucmd_queue.py priority JOB 2` for both.

## D3 — SC-9 (vinylene carbonate): the supplier density is not accepted; the task is blocked

- **Decision:** the supplier value, 1.355 g/mL at 25 °C, does not become the 2 % criterion.
  - The acceptance asks for a measured density, and SC-5 holds EC, EMC and DMC to sourced measurements.
  - A looser source for one solvent would make its "validated" mean something else.
- **SC-9 is `blocked` on a citable density.** The GPU run is not queued: a criterion without a measured value
  cannot be written before the run.
- **Next step (the author's, needs library access):** the full text of Choi & Joncich 1971, J. Chem. Eng. Data 16, 87.
  - It is the source of the NIST ΔH_vap of VC.
  - Vapour-pressure papers of the time often print liquid densities. Whether this one does is not known.
- **Meanwhile:** every VC result stays marked as unvalidated (decision of 2026-12-04).
  - VC is 1.5 wt % of the Gruber electrolyte, and the ab initio route does not need it soon. So the wait costs
    little.
- **What would change it:** a measured density in a citable source. Then the run goes in at the protocol of the
  other solvents (about 1 GPU h).

## D4 — SC-7 and IM-A0 A0.3

- **SC-7 stays resumed, as N7 decided it today.**
  - T4 found the solvent too viscous (V-1: η of the model ×4.2 at 1 M). T4's own next step is M2, which is SC-7.
  - The empirical baseline is frozen as M1 for the ab initio comparison (Q-AI.3). SC-7 produces a better EMC as a
    separate candidate. It does not change M1 silently.
  - This reverses only the "on hold" of Q-AI.3, and with a reason that did not exist on 2026-12-05.
  - Step 1a is queued at p3 (`j20261207-131314-fc9a`).
- **IM-A0 A0.3 stays on hold until SC-7 has delivered its EMC.**
  - The design runs A0.3 after SC-7 so that the Li⁺ diagnostic is not mixed up with the EMC error.
  - Then the run needs its own decision. It is not approved in advance here.
  - Under Q-AI.1 the Li⁺ terms of R1 come from QM. So A0.3 is a diagnostic of the baseline, not a step of R1.
- **What would change it:** the author choosing the ab initio route alone. Then SC-7 is cancelled with
  `ucmd_queue.py cancel fc9a`, at no cost to anything else.

## D5 — the stuck AI-1c job is cancelled

- **Cancelled:** `j20261206-052910-6c23`.
  - It waited on `j20261205-235040-a46b`, which failed ("DF-CCSD iterations did not converge", as did `…-2826`).
  - The queue never releases a job whose predecessor failed, so 6c23 could not start. It held a p0 slot on the
    dashboard and implied that work was in progress.
  - Cancelling it loses nothing. The job definition is in `queue/jobs/`, and it can be resubmitted unchanged.
- **Not done here:** the convergence fix and the resubmission belong to AI-1's owner (`unitcellmd-ai`). The
  criteria and tolerances of AI-1b and AI-1c are fixed in `tools/qm/README.md` and are not touched.
- **For the owner of branch `claude/26-dang-li-original`:** the AI-* entries of `docs/tasks.toml` exist only there,
  so they are not edited from main.
  - AI-1's `waits_for` names three jobs that will not run. It should say "AI-1b and AI-1c: DF-CCSD did not
    converge; fix, then resubmit".
  - AI-0's deliverable (`tools/ffcheck/param_origin.py`, tests and results) is committed on that branch, but the
    task is still `open`.
  - The branch also holds the 2026-12-04 SC-9 progress text. A merge keeps main's newer text, because the branch
    did not change it.

## Found on the way (for the author; machine settings, not changed)

- **The worker tag `gpu-hip-double`** (`~/.config/ucmd/queue.toml`) uses `machine-gpu-double-identity.toml`. That
  profile points to the bridge of the removed worktree `ucmd-engine-constraints`.
  - Any `gpu-hip-double` job would fail at start-up. D2 avoids the tag: its run script sets the precision itself.
  - **Suggestion:** point that profile to `ucmd-engine/bridge/…` (engine main, which contains e25-constraints).
- **The NaCl resubmission `j20261207-131606-cba7` (N8)** is `cancelled`. This session did not cancel it.
- **The GPU telemetry and hang guard is not running.** `~/.cache/ucmd-overnight/gpu-telemetry.sh` stopped after
  2026-11-28 14:46Z, and nothing records that it was stopped on purpose.
  - Besides the dashboard's telemetry, it ends a GPU container that hangs in `kfd_wait_on_events` after 3 min. It
    did so five times in November.
  - Without it, a hang costs the study driver's 10 min, or a command job's whole time limit (115 min for D2's
    runs).
  - Restarting it (the start line is in its header) was refused to this session as an action on the author's
    machine. **Recommendation:** restart it.

## Follow-up (same day)

- **PR #39**, stacked on #37 (which brings the AI-* task entries to main):
  - AI-0 marked done after its acceptance was checked;
  - SC-7 made `claimed` (step 1a is queued; it had said `blocked`);
  - AI-1's `waits_for` corrected (D5).
- **#38's STATUS entry** sits below the trials entry, so #36, #37 and #38 merge in any order without a conflict
  (tested with `git merge-tree`).
