# SC-2 / A1.5 Q2 — velocities from the GPU bridge: HIP label check and the Green–Kubo table

- **Status:** done 2026-12-08 (section 7): C1 and C2 pass; C3's longer NVT segment follows (section 8).
  Planned 2026-12-07, criteria fixed before any run (section 4). Decided under the author's delegation
  (`docs/decisions/delegated-2026-12-07-board.md`, D2).
  - 2026-12-24 (section 10): the L₊₊ gap of section 9 is not the thermostat and not the frame interval. A CPU
    re-analysis of the existing 1 ns trajectory decides the rest; no new segment is needed.
  - 2026-12-27 (section 10 H): that re-analysis was made safe to run (memory, data path, identity check, verdict in
    the script). It waits for the author: one CPU job on the workstation.
  - 2026-12-30 (section 11): the re-analysis ran (job `j20261229-194416-61d2`). Verdict (a), statistics: positions
    and velocities agree, and the gap is the kernel and edge terms of one 1 ns trajectory.
- **Tasks:**
  - **SC-2**, its last acceptance item: the label check of the bridge's velocities on HIP.
  - **A1.5 Q2**, the short run with velocities that the Green–Kubo design asks for:
    `docs/design/A1.5-green-kubo.md` section 7 Q2, issue mines-of-morja/ucmd-analysis#2.
- **Engine:** ucmd-engine `main`, which has SC-2 (2a4cc49). The study driver of the queue runs the scan's engine
  c2cc427, which predates SC-2 and does not write velocities. So `run.sh` pins the engine, as V-1's did, and refuses
  to run if the engine's code is dirty or its binary was built from other code.

## 1. Question

1. **SC-2.** Does the HIP bridge write each velocity for the atom whose position it writes?
   - SC-2 was tested on OpenMM's CPU platforms only (41 bridge tests).
   - On the GPU, OpenMM reorders atoms internally, and the bridge corrects molecule identities (invariant 4).
   - A permutation between the positions and the velocities would pass every species-level test. A species current
     Σv does not change when identical molecules swap labels.
2. **A1.5.** On a real trajectory of the 1 M M1 box, does the Green–Kubo form of L₊₊, L₋₋, κ and t₊^COM agree
   with the Einstein form over the same window?
   - By design section 1 the two forms are algebraically the same. Agreement therefore tests the implementation,
     the sampling interval and the window, not the statistics (risk 1).
3. **Risk 4.** Does the Nosé–Hoover chain change the current correlation? This is checked against an NVE segment
   from the same start state.

## 2. System

- **Box:** the 1 M M1 box of V-2 (7036 atoms: 47 Li⁺, 47 PF₆⁻, 168 EC, 332 EMC) at 20 °C.
- **Start state:** the last frame of V-2's 1× NVT run s1. That run was 10 ns at the model's NPT volume, 78.485 nm³,
  and it is arm (a) of trial T3.
- **Package:** `make_package.sh` builds it with `tools/study/package_from_run.py`. The scale factor is 1.000000,
  as it must be for an NVT run.
- **Velocities:** not copied from that run. Both segments generate the same Maxwell–Boltzmann velocities from one
  seed, so they start from the same state. This deviates from the design, which starts from a checkpoint: a
  package from the last frame is what T3 and V-2 use. The skipped first 20 ps cover the relaxation of the new
  velocities.

## 3. Protocol

The protocol is the production protocol of V-2 1× and T3 (Lehnert 2025 settings): 1 fs velocity Verlet, no
constraints, 1.4 nm cutoff, PME 10⁻⁵, LJ tail, centre-of-mass removal every 100 steps.

| Segment | Thermostat | Precision (HIP) | Length | Analysed |
|---|---|---|---|---|
| `nvt` | Nosé–Hoover chain, τ 0.1 ps, 3, 293.15 K | mixed | 225 ps | 20–225 ps |
| `nve` | none | double (ADR 0012 §1) | 225 ps | 20–225 ps |

- **Output:** trajectory every 5 steps (5 fs) with `velocities = true`, float32. Thermo every 100 steps, a
  checkpoint every 25 ps.
- **Length:** 225 ps instead of the design's 200 ps. With 5 blocks and a 10 ps maximum lag, each block must hold
  at least 4 × 2001 frames. 205 ps analysed gives blocks of 41 ps (8200 frames). 200 ps would give 8000, too few.

## 4. Criteria (fixed 2026-12-07, before any run)

Everything is applied by `analyze.py`, as constants at its top, and tested on synthetic data in `test_analyze.py`.

**C1 — SC-2 label check (pass/fail).**
- **What is compared:** for every molecule and every frame t of both segments, the stored centre-of-mass velocity
  against the central difference of the stored centre-of-mass positions, (x(t+h) − x(t−h)) / 2h, with h = 5 fs.
- **Residual:** r = |Δv| / (√3 σ_v), where σ_v = √(k_B T / M) is the molecule's thermal speed per component.
- **Pass if:**
  - the RMS of r is ≤ 0.10 for every species; and
  - no molecule has r > 1 in more than 10 consecutive frames (50 fs).
- **Basis of the bound (my estimates, not from a source):**
  - For a correct trajectory, the central difference of an oscillation of angular frequency ω is wrong by a
    relative (ωh)²/6.
  - Li⁺ rattling in its solvation cage is the fastest centre-of-mass motion. Taking its frequency as about
    420 cm⁻¹ (an order of magnitude only), the period is about 80 fs. That gives ωh ≈ 0.40 and an error of about
    0.027.
  - A velocity written for the wrong molecule gives r of order 1, and the error persists for as long as the
    labels stay wrong.
  - The RMS bound of 0.10 is about 4 × the Li⁺ estimate. The streak bound separates a persistent fault from a
    short collision.
- **Plumbing check (CPU only, not counted):** a 10-step smoke run on OpenMM's CPU platform, made after these
  bounds were written, gave an RMS r of 0.027 for Li⁺ and 0.004–0.005 for PF₆⁻, EC and EMC.

**C2 — A1.5 implementation (pass/fail).**
- **What is compared:** `onsager_green_kubo` with `plateau_ps = (5, 10)`, `max_lag_ps = 10`, `n_blocks = 5`, for
  L₊₊, L₋₋, κ and t₊^COM in each segment.
- **Pass if:** |GK − Einstein over the same window| ≤ 3 SEM of the block-paired difference + 2 % of the Einstein
  value. These are the bounds of the synthetic test A8.3 (ucmd-analysis PR #11).

**C3 — plateau (reported, decides a follow-up).**
- **The window 5–10 ps is fixed here (rule 2, design Q3)** and not changed after the values are seen.
  - Reasoning (mine): it starts well after the cage oscillations, which are much shorter than 1 ps, and ends at
    the design's maximum lag.
- **The test:** the code's flatness test, |mean(7.5–10) − mean(5–7.5)| ≤ 2 SEM.
  - If L₊₊ or L₋₋ is not flat, the result is "plateau not resolved within 10 ps". Per the design, one longer NVT
    segment then follows, after a new entry in this README. The window is not moved.

**C4 — risk 4, the thermostat (reported).**
- **Compared:** NVT against NVE, Green–Kubo L₊₊ and L₋₋.
- **Consistent if:** |Δ| ≤ 2 combined SEM.
- **If not consistent:** the thermostat changes the current correlation at τ = 0.1 ps. That is reported to the
  author as a question for the production protocol. It is not a failure of SC-2.

**C5 — L₊₋:** a consistency statement only (risk 3: distinct terms are not resolved in 205 ps).

**C6 — stride:** GK at 10 and 20 fs from the same files (the code's stride study). The spread is the
sampling-interval bias (risk 5).

**Nothing in this study chooses a parameter.** The Onsager values of a 205 ps run are not results about the
electrolyte. They exist to test the method.

## 5. Cost

**GPU time:** about 1 h in all, padded (each job stops gracefully at 115 min and can be resubmitted).
- **NVT, mixed:** V-2's 1× run did 10 ns in 2.1 h, about 110 ns/day, so 225 ps is about 3 min of dynamics.
  Writing a frame every 5 fs (45 000 frames) dominates. No figure for it exists, so allow up to 30 min.
- **NVE, double:** about 34 ns/day in OpenCL. HIP double was never timed. About 10 min of dynamics plus the output.

**Disk:** 45 001 frames × 7036 atoms × 3 × 4 B, about 3.8 GB per array. Two arrays per segment make about 15 GB
in all, under `runs/` (gitignored). 320 GB are free.

**Analysis:** one CPU job. Frames are read in chunks of 2000 and reduced to molecular centres of mass on the way,
so it needs under 2 GB of memory. The reduction is exact for every Onsager quantity (tested).

## 6. How it runs

From the workspace root:

```sh
bash ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/make_package.sh     # once (done 2026-12-07)
python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --priority 4 --as unitcellmd-48 \
    -- bash ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/run.sh nvt
python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --priority 4 --as unitcellmd-48 \
    -- bash ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/run.sh nve
python3 tools/queue/ucmd_queue.py submit command --needs cpu --priority 1 --after j20261207-141734-41ed j20261207-141735-856d --as unitcellmd-48 \
    -- env HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python \
       ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/analyze.py \
       ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/result/sc2_a15.json
```

- **Precision:** the tag `gpu-hip-mixed` only routes a job to the GPU worker. The precision of each segment is set
  by the machine profile that `run.sh` writes into the run folder.
  - The worker's `gpu-hip-double` tag was not used: its profile pointed to the removed worktree
    `ucmd-engine-constraints` (repointed to `ucmd-engine-scan` on 2026-12-08).
- **Tests:** `ucmd-analysis/.venv/bin/python -m pytest ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities`
  passes (4 tests).

## 7. Result (2026-12-08; `result/sc2_a15.json`, analysis job 0dfa)

- **Runs:** jobs 41ed (NVT, HIP mixed, 2537 s, 7.7 ns/day) and 856d (NVE, HIP double, 1987 s, 9.8 ns/day), engine
  d4aefdc, OpenMM 8.5 on the Radeon VII. Writing a frame every 5 fs sets the speed: V-2 ran this box at about
  110 ns/day. 7.2 GB per segment under `runs/`. Conformance against the CPU engine: energy 5.8·10⁻⁷ (mixed) and
  2.8·10⁻⁸ (double) relative.
- **Analysed:** 20–225 ps, 41 001 frames per segment.

**C1 — SC-2 label check on HIP: pass, both segments.**

| species | RMS r (NVT / NVE) | max r | longest streak r > 1 |
|---|---|---|---|
| Li⁺ | 0.029 / 0.029 | 0.24 | 0 |
| PF₆⁻ | 0.0033 / 0.0033 | 0.045 | 0 |
| EC | 0.0046 / 0.0045 | 0.07 | 0 |
| EMC | 0.0055 / 0.0055 | 0.075 | 0 |

- Li⁺ sits at the estimate of the integrator's own error (0.027) and the CPU smoke run (0.027). No molecule had a
  residual above one thermal speed in any frame, so no position and velocity belong to different molecules.

**C2 — A1.5, Green–Kubo against Einstein over the same window: pass, both segments.** Every difference is within
1.9 SEM, inside 3 SEM + 2 %:

| | NVT: GK − Einstein (bound) | NVE: GK − Einstein (bound) |
|---|---|---|
| L₊₊ (10³⁶ (J m s)⁻¹) | −2.0 ± 1.4 (4.3) | −0.0 ± 2.2 (6.8) |
| L₋₋ (10³⁶ (J m s)⁻¹) | −1.1 ± 1.6 (5.1) | −5.7 ± 3.1 (9.6) |
| κ (S/m) | −0.04 ± 0.09 (0.29) | −0.09 ± 0.16 (0.49) |
| t₊^COM | −0.11 ± 0.09 (0.30) | −0.49 ± 0.53 (1.62) |

**C3 — plateau in 5–10 ps: not resolved in NVT; flat in NVE.**
- NVT: the drift mean(7.5–10) − mean(5–7.5) is −7.3 ± 2.9 for L₊₊ and +16.2 ± 6.5 for L₋₋ (10³⁶ (J m s)⁻¹), each
  2.5 SEM, beyond the 2 SEM of the test. L₊₋ is flat.
- NVE: all three flat (L₊₊ −0.2 ± 3.2, L₋₋ +3.6 ± 5.0).
- The two drifts have opposite signs and NVE shows none, so noise of 5 blocks is the likely reading. By the rule
  fixed in section 4 the result is still "plateau not resolved within 10 ps", and the longer NVT segment of
  section 8 follows. The window is not moved.

**C4 — thermostat (risk 4): consistent.** GK L₊₊ 9.1 ± 2.8 (NVT) against 7.7 ± 2.2 (NVE), L₋₋ 14.3 ± 4.4 against
11.6 ± 3.3 (10³⁶ (J m s)⁻¹): 0.4 and 0.5 combined SEM.

**C5 — L₊₋:** consistent with zero in both, Green–Kubo −0.4 ± 2.7 (NVT) and +0.02 ± 1.8 (NVE). Not resolved, as
expected (risk 3).

**C6 — stride:** at 10 fs L₊₊ and L₋₋ move by ≤ 1.1 % against 5 fs in both segments; at 20 fs L₋₋ moves ≤ 0.2 %, L₊₊
+2 % (NVT) and +9 % (NVE), well inside one SEM (25–30 %). A 10 fs frame interval is enough for these quantities.

**Values, for the record only (205 ps; section 4: not results about the electrolyte).** κ by Green–Kubo 0.62 ± 0.27
(NVT) and 0.50 ± 0.08 S/m (NVE); t₊^COM 0.53 ± 0.12 and 0.40 ± 0.10.

**What it decides.**
- **SC-2:** its last acceptance item, the label check on HIP, passes. SC-2 is done.
- **A1.5 Q2:** the Green–Kubo code agrees with Einstein on a real trajectory of the 1 M box, with and without the
  thermostat. Whether 10 ps holds the plateau of L₊₊ and L₋₋ is open until section 8.

## 8. Follow-up: one longer NVT segment (planned 2026-12-08, after section 7 and before its run)

The rule of section 4, C3, and of the design (`A1.5-green-kubo.md` §7 Q2): L₊₊ and L₋₋ were not flat in 5–10 ps, so
one longer NVT segment follows. Fixed here before it runs:

- **Same as `nvt`:** start package, seed, velocities, thermostat (Nosé–Hoover chain, τ 0.1 ps, 293.15 K), HIP mixed,
  engine pin, the first 20 ps skipped, `plateau_ps = (5, 10)`, `max_lag_ps = 10`, `n_blocks = 5`, the C2 bounds and
  the C3 test.
- **Changed:**
  - **Length:** 1020 ps, so 1000 ps are analysed. That is 4.9× as long, which shrinks the SEM by about 2.2×. A real
    drift of the size measured would then stand at about 5 SEM; noise would fall inside 2 SEM.
  - **Frame interval 10 fs** (`every = 10`): C6 above shows 10 fs changes L₊₊ and L₋₋ by ≤ 1.1 %. It halves the
    output, which sets the cost: about 8.6 GB per array.
- **Not applied:** C1, whose bound was derived for 5 fs and which passed on both 5 fs segments; C4 (no NVE partner).
- **Verdict, by the same test:** if L₊₊ and L₋₋ are flat, "the plateau is resolved within 10 ps" and A1.5 Q2 is
  closed. If not, "not resolved within 10 ps" is the result: the design then keeps the Einstein form for production
  (option A), and Green–Kubo stays a check. No window is moved and no third segment follows without the author.
- **Cost:** GPU time about 2 h (padded; output-bound), as two queue jobs so the 115 min limit cannot stop it half
  way; the second continues from the checkpoint or reports "already done". Analysis: one CPU job.
- **How it runs (from the workspace root):** `run.sh nvt-long` twice, the second `--after` the first, then
  `analyze.py --segment nvt-long result/sc2_a15_long.json`. Priority 0, behind the other queued GPU work.
- **Submitted 2026-12-08:** jobs `j20261207-233407-eb3b` and `…-c2e0` (GPU, the second after the first), then
  `…-5e29` (analysis, CPU).

## 9. Result of section 8 (2026-12-09; `result/sc2_a15_long.json`, analysis job 5e29)

- **Run:** job eb3b, HIP mixed, engine d4aefdc. 1 020 000 steps in one piece, 4018 s (21.9 ns/day); 17 GB under
  `runs/nvt-long/`. Job c2e0 found it "already done". The engine ran on, unseen by the queue, after the workers
  were freed on 2026-12-08 (a queue fault, PR #50). The run itself was not interrupted.
- **Analysed:** 20–1020 ps, 100 001 frames, 5 blocks of 200 ps. Same window, bounds and tests as section 7.
- Units of L: 10³⁶ (J m s)⁻¹.

**C3 — plateau: resolved within 10 ps, by the rule of section 8.** Drift mean(7.5–10) − mean(5–7.5):

| | 205 ps (section 7) | 1000 ps |
|---|---|---|
| L₊₊ | −7.3 ± 2.9 (2.5 SEM) | −3.1 ± 1.6 (1.9 SEM) |
| L₋₋ | +16.2 ± 6.5 (2.5 SEM) | +0.8 ± 3.8 (0.2 SEM) |
| L₊₋ | flat | −2.0 ± 1.1 (1.9 SEM) |

- L₋₋'s drift was noise.
- L₊₊ kept the sign of its drift, and it and L₊₋ stand just inside the 2 SEM line. A slow decline of L₊₊ by about
  2 % over the window is not excluded.

**C2 — Green–Kubo against Einstein over the same window: pass. One difference stands outside its SEM.**

| | GK − Einstein (bound) | in SEM |
|---|---|---|
| L₊₊ | −1.33 ± 0.36 (1.36) | 3.7 |
| L₋₋ | −0.80 ± 0.71 (2.40) | 1.1 |
| κ (S/m) | −0.014 ± 0.050 (0.163) | 0.3 |
| t₊^COM | −0.013 ± 0.009 (0.038) | 1.4 |

- **L₊₊ passes only through the bound's 2 % term.** Green–Kubo lies 9 % below Einstein, at 3.7 SEM. The 205 ps NVT
  segment had the same sign (−2.0 ± 1.4); NVE had none (−0.0 ± 2.2, too wide to say).
- **The frame interval does not explain it.** 10 fs against 5 fs moved L₊₊ by ≤ 1.1 % (section 7, C6).
- **Not tested:** the thermostat acting on the Li⁺ current (an NVE segment of the same length would tell). This is
  a question for the author (section 8: no further segment without the author), not a failed criterion.

**C6 — stride.** At 20 fs against 10 fs: L₊₊ −2.8 %, L₋₋ +0.05 %. At 40 fs L₊₊ comes out 7.2 times too large
(9.4 against 1.30 × 10³⁷) while L₋₋ moves −0.4 %. 40 fs is far too coarse for the Li⁺ current, whose cage
oscillation it cannot resolve (the likely reason; not tested). 10 fs stays the interval.

**Values, for the record only (section 4: not results about the electrolyte).** Green–Kubo L₊₊ 13.0 ± 1.5,
L₋₋ 13.4 ± 1.3, L₊₋ 0.00 ± 0.92; κ 0.68 ± 0.05 S/m, t₊^COM 0.49 ± 0.03. Einstein over the same window: κ
0.69 ± 0.06 S/m, t₊^COM 0.50 ± 0.04.

**What it decides.**
- **A1.5 Q2 is closed:** the 5–10 ps window holds the plateau of L₊₊ and L₋₋ in a 1 ns NVT run.
- **Open for the author:** the L₊₊ gap of 9 % at 3.7 SEM between Green–Kubo and Einstein in NVT. It is inside the
  criterion fixed before the run. It matters only if Green–Kubo becomes a production estimator: today it is a
  check, and the design keeps Einstein for production either way. A 1 ns NVE segment (about 70 min GPU at this
  speed, 17 GB) would show whether the thermostat causes it.

## 10. The L₊₊ gap of section 9 (2026-12-24, issue ucmd-analysis#2)

Section 9 left one point open: Green–Kubo L₊₊ lies 1.33 ± 0.36 (3.7 SEM, 9 %) below Einstein over the same window,
in NVT. Section 9 suggested a 1 ns NVE segment. This section tests the possible causes on the committed results, on
the bridge's code and on synthetic data with a known answer; the trajectories are not used. Units of L:
10³⁶ (J m s)⁻¹. Nothing of sections 4–9 is changed: not the criteria, the window or the verdicts.

**Verdict.**
- **Not the thermostat (A), not the frame interval (C).**
- **0.82 of the 1.33 is the window kernel (B; grid error up to about 0.15, E gives it exactly).** Einstein's
  least-squares slope weights the window like a parabola, Green–Kubo's mean uniformly. The realised running
  integral is concave across 5–10 ps.
- **The rest, +0.51, is within its noise (D).** The gap is 3.7 paired SEM with 4 degrees of freedom (p = 0.021).
  With the scatter of a model matched to this run's noise it is 2.1–2.4 SEM (p ≈ 0.02–0.04): the same evidence,
  stated with a known scatter. That the paired SEM of five blocks came out low is inferred from that model. What
  weakens the evidence is that C2 tested 12 rows (D).
- **Not yet proven on the real trajectory:** the result files hold no per-block values. One CPU re-analysis of the
  existing 1 ns trajectory decides it (E). Its decision rule is fixed here, before it runs.
  - 2026-12-30: done, verdict (a); section 11.
- **An NVE segment would not answer this question.** On any one trajectory the thermostat leaves Green–Kubo =
  Einstein intact (A). NVE could only show whether τ = 0.1 ps changes L itself, which is C4, a separate question.

### A. The thermostat: excluded

What the bridge writes (ucmd-engine `bridge/src/ucmd_bridge/`):
- The Nosé–Hoover chain is a CustomIntegrator with the engine's splitting O(½) B(½) A(1) F B(½) O(½)
  (`integrators.py`). The CMMotionRemover acts first in the step.
- `observe` in `openmm_backend.py` reads positions and velocities from one `getState`, after the step, and applies
  the same molecule permutation to both. The velocities are the full-step velocities after the closing O(½).
- OpenMM's own NoseHooverIntegrator, whose velocities lag by half a step, is not used.

One step, with s′ and s″ the scale factors of the opening and closing O(½):
- The step: x_{n+1} − x_n = dt (s′ v_n + dt a_n/2) and v_{n+1} = s″ (s′ v_n + dt (a_n + a_{n+1})/2).
- So x_{n+1} − x_n = dt (v_n + v_{n+1})/2 + dt² (a_n − a_{n+1})/4 + dt v_n [(s′ − s″) − (1 − s′)(1 − s″)]/2 + O(dt² (1 − s″) a).
- The terms first order in ξ₁ dt/2 cancel. What is left is (s′ − s″)/2, set by the change of ξ₁ within one step,
  and a part second order in ξ₁ dt/2.
- With ⟨ξ₁²⟩ = k_BT/Q₁ = 1/(N_f τ²) (Martyna, Klein, Tuckerman, J. Chem. Phys. 97, 2635 (1992)), N_f = 21 105 and
  τ = 0.1 ps, ξ₁ dt/2 ≈ 3·10⁻⁵, so the second-order part is about 10⁻⁹ of v dt per step.
- The change of ξ₁ within a step dominates: the leftover is about 10⁻⁷ of v dt per step (RMS; 1.2·10⁻⁷ in the
  review of 2026-12-27 with this study's `Chain`, 1.7·10⁻⁷ in a toy system at the same N_f and τ). Its sign
  follows the kinetic energy, a scalar, not the direction of the current, so it does not build up a slope.
  Negligible.
- The a-terms telescope to dt²(a_0 − a_n)/4, which is bounded.
- The CMMotionRemover shifts every velocity by the same vector, which drops out exactly from the barycentric
  species current and the barycentric species displacement.

Hence on any trajectory of the bridge, positions are the 1 fs trapezoid integral of the written velocities. The
thermostat changes the dynamics that both forms see, not the identity between them.

Tested in `test_gap.py`, with a port of the splitting and chain update (`synthetic.nhc_corrugated`):
- **Write point:** a toy system under a strong chain (τ = 0.02 ps, from twice the temperature, ξ₁ dt/2 up to
  8·10⁻³). The residual is 4·10⁻⁷ of the path travelled with the bridge's write point, and 5·10⁻⁵ (125×) with
  velocities taken before the closing O(½).
- **One NHC trajectory, τ = 0.1 ps, frames every 10 steps:** consistency term (part E) 0.0000 of L, Einstein −
  Green–Kubo −0.001 ± 0.020.

The 205 ps contrast (NVT −2.0 ± 1.4 against NVE −0.0 ± 2.2) is 0.7 combined SEM. In the table of B it sits in the
kernel term (+0.39 against −1.20), not in the rest (+1.59 against +1.20).

### B. The window kernel: 0.82 of the 1.33

- **Two weightings of one window.** The least-squares slope of n equally spaced samples is Σ w_m Δy_m/h with
  w_m = 6(m+1)(n−1−m)/(n(n²−1)) (`analyze.lsq_weights`, tested). So Einstein's value over 5–10 ps is a
  parabola-weighted mean of the MSD increments, which equal twice the running integral on average.
- **What separates them is curvature.** For a running integral flat or linear in the window the two agree. For
  I = c₂τ² over a half-width b, Einstein lies (2/15)|c₂|b² above Green–Kubo when I is concave.
- **The kernel term from the stored running integrals.** Both forms are linear, so `gap_from_results.py` can take
  it from the stored block-mean running integral (every 50 fs; 25 fs for the 205 ps segments). The grid check
  compares the uniform mean on that grid with C2's Green–Kubo value; it is ≤ 0.08.
  - The grid check tests the uniform mean, not the kernel. On every second stored lag the L₊₊ kernel comes out
    0.96 or 0.67 instead of 0.82, so its grid error is up to about 0.15. E computes it exactly, on every frame.

| segment | coeff. | Einstein − GK ± SEM (C2) | kernel term | rest |
|---|---|---|---|---|
| 1 ns NVT | L₊₊ | +1.33 ± 0.36 | **+0.82** | +0.51 |
| | L₋₋ | +0.80 ± 0.71 | −0.03 | +0.82 |
| | L₊₋ | +0.80 ± 0.47 | +0.27 | +0.53 |
| 205 ps NVT | L₊₊ | +1.98 ± 1.37 | +0.39 | +1.59 |
| | L₋₋ | +1.14 ± 1.59 | −0.17 | +1.31 |
| 205 ps NVE | L₊₊ | +0.00 ± 2.21 | −1.20 | +1.20 |
| | L₋₋ | +5.74 ± 3.09 | −0.55 | +6.29 |

- **The shape behind it.** The 1 ns L₊₊ running integral runs from 11.7 at 5 ps through 17–21 at 6.5–7.5 ps down to
  5.1 at 10 ps (the stored samples, read every 250 fs). The C3 drift (−3.1 ± 1.6) is the linear part of the same shape.
  - Correction to section 9: that drift is 24 % of L₊₊ between the half-window means, not "about 2 %".
- **The kernel term is zero in expectation once the plateau is reached.** In the matched model of D its block
  scatter is 6.3 % of L, so +0.82 (5.7 % of L) is about 2 SEM of the kernel term alone.
- **The rest is the edge terms plus the consistency term (E).** It is positive in 8 of the 9 rows. That is weak
  evidence: the three segments start from the same package, seed and velocities, and L₊₊ and L₋₋ of one segment are
  correlated. E splits the rest.

### C. The frame interval: excluded as the cause

- **Wrong sign.** The trapezoid sum of an even correlation at step Δ is ½ Σ_n Ŝ(n/Δ) (Poisson summation), so the
  frame interval adds Σ_{n≥1} Ŝ(n/Δ). The spectrum Ŝ of an autocorrelation is never negative (Wiener–Khinchin), so
  for L₊₊ and L₋₋ the frame interval can only push Green–Kubo above Einstein, in expectation (single estimates
  scatter: −2.8 % at 20 fs, below). The gap has the other sign.
- **Small at 10 fs.** C6 (section 7) measured it at 10 against 5 fs: +0.3 % (NVT) and +1.1 % (NVE), positive as
  predicted.
- **C6's 40 fs result is consistent with this aliasing.** The band's width was fitted to C6's 40 fs factor, so
  the factor itself is not a test; the test is that nothing changes at 10 and 20 fs and for the anion. In the
  synthetic currents of D, a 12 THz cage band of width s_o = 0.037 ps gives:
  - Green–Kubo at 10, 20 and 40 fs equal to 0.99, 0.99 and 8.2 × the exact L₊₊ (block means of 200 replicas;
    analytic aliasing +0, +3·10⁻¹⁴ and +7.2);
  - no change for the anion, whose current has no band. C6 measured 7.2× for L₊₊ and −0.4 % for L₋₋.
- **The 1 ns run's −2.8 % at 20 fs** cannot be aliasing (wrong sign). It is the noise of the stride difference.

### D. Statistics: the most likely reading

- **Five blocks:** the paired SEM has 4 degrees of freedom.
  - P(|t₄| ≥ 3.7) = 0.021 (closed form).
  - The worst of the 12 rows C2 tested (4 quantities, 3 analyses) reaches 3.7 with probability up to 0.22 (rows
    independent; less for correlated rows).
- **Synthetic currents at the real design (`synthetic.py`):**
  - Setup: 1 ns, frames every 10 fs, 5 and 20 blocks, window 5–10 ps, lags to 10 ps. The species currents are
    stationary Gaussian processes, drawn on a 1 fs grid; the positions are their trapezoid integral there.
  - Matched to the run: C(0) = 47 k_BT/m; plateaus 13.0 and 13.4; first lobes of the running integral about 2.0 and
    2.5 × 10³⁸ by 0.1–0.25 ps, then down within 2–3 ps (`result/sc2_a15_long.json`).
  - Cation: the 12 THz cage band of C, as the velocity of a bound coordinate, so it carries no zero-frequency weight.
  - The slow negative lobe has width 0.6 ps (model A) or 1.0 ps (model B, noisier). These are a scan, not
    electrolyte values.
  - Model A reproduces the run's block scatter of Green–Kubo L₊₊ (24.7 % of L against 25.7 %), of the C3 drift
    (29 % against 28 %) and of the L₋₋ difference (10.2 % against 11.8 %). The run's values are relative to its
    Green–Kubo L, as the model's are to its exact L.
  - 200 replicas per model; `result/synthetic_gap.json`.

| model A, L₊₊, 5 blocks | value |
|---|---|
| bias of Einstein − Green–Kubo | −0.27 ± 0.31 % of L (model B: +0.76 ± 0.50 %; L₋₋: +0.19 ± 0.31 %, −0.53 ± 0.53 %) |
| consistency term | 2·10⁻⁷ of L |
| share of the difference's variance | kernel 43 %, edge 55 % |
| fraction with \|t\| > 2, 3, 3.7 | 0.115, 0.045, 0.010 (t₄: 0.116, 0.040, 0.021) |
| block scatter of the difference | 9.7 % of L (the run: 6.2 %) |
| spread of the difference / spread of Green–Kubo | median 0.41; ≤ 0.22 in 13.5 % (the run: 0.24, below) |

- **No bias.** Green–Kubo and Einstein agree in expectation to about 0.5 % for a caged current like Li⁺'s; 9 % is
  out of reach.
- **The paired t follows t₄.**
- **The run's paired SEM is low, by this model.** The run's spread ratio is 0.24 (0.36 / 1.49). That is about the
  17th percentile of the model's, by an F(4,4) estimate scaled to the replicas: 16–17 %. The same estimate gives
  12.8 % at 0.22, where the replicas gave 13.5 %. The exact fraction needs the replicas rerun with 0.24
  (`synthetic.py`, about 7 min on 6 cores). The earlier "0.22, 13th percentile" divided 5.6 % of Einstein's L by
  25.7 % of Green–Kubo's.
- **The same evidence, with a known scatter.** With the model's scatter the gap is
  1.33 / (0.097 × 13.0–14.3 / √5) = 2.1–2.4 SEM, p ≈ 0.02–0.04 (normal, two-sided). That is as strong as t₄'s
  0.021 for 3.7 paired SEM. Only the 12 rows of C2 (first bullet) weaken it.
- **The same sign in the 205 ps segment is not independent.** The 205 ps NVT segment and block 1 of the 1 ns run
  (20–220 ps) start from the same package, seed and velocities on the same GPU. They are the same trajectory if the
  HIP forces are deterministic, and they share the slow structure of the start in any case.

### E. What decides it: one CPU re-analysis of the existing trajectory (fixed 2026-12-24, before it runs)

`analyze.py --diagnose nvt-long OUT.json` splits Einstein − Green–Kubo per block into three terms that add up
exactly (`gap_terms`, tested on synthetic data with known answers):
- **kernel** = Green–Kubo with Einstein's weights − Green–Kubo. It is zero in expectation for a flat or linear
  running integral.
- **edge** = Einstein fit of R̃ − Green–Kubo with Einstein's weights, where R̃ = ∫J dt is the trapezoid integral
  of the stored velocities. Both come from the velocities and are equal in expectation for any stationary
  current; what is left are the edge terms of a finite block.
- **consistency** = Einstein fit of the stored positions − Einstein fit of R̃. If the positions are the integral of
  the velocities it is minus the 10 fs aliasing, ≤ 0. Positions carrying motion the velocities lack, or velocities
  too small, make it positive.
  - Known answers: 5 % too small cation velocities give 1 − 0.95² of the Einstein value (0.0973–0.0977 over 8 seeds);
    a random walk of 30 % of L₊₊ in the positions alone gives 0.30 ± 0.05.
  - `path_mismatch_nm`, max |R(t) − R(0) − R̃(t)| per block, shows jumps of the stored positions. A box vector is
    4.28 nm; the quadrature error of the cage oscillation in the synthetic currents is 0.02–0.03 nm.
  - Added 2026-12-27 (review): a jump of one Li⁺ by a box vector shows in full. A jump of one solvent molecule
    moves the barycentric Li⁺ sum by only 47 m L / M = 0.31–0.37 nm (EC, EMC; M ≈ 56 500 amu), below 0.5 nm; it
    would show in the consistency term. The bridge stops a run in which a molecule moves more than 0.6 nm
    between two identity reads (ucmd-engine `bridge/src/ucmd_bridge/identity.py`), so no such jump is expected.

What the run reports:
- The terms, with 5 blocks (C2's) and with 20 blocks of 50 ps for a firmer SEM.
- C2's values again.
- The label check at 10 fs, for information only: C1's bound was derived for 5 fs.

Expected if positions and velocities agree: consistency between −0.14 (−1.1 % of L₊₊, the 10 fs aliasing bounded
by C6) and 0, with a small scatter.

Verdict on L₊₊, 5 blocks (the conditions of (a) and (b) as fixed on 2026-12-24 are kept here for the record; they
are superseded by the amendment below the list):
- **(a) Statistics.** |consistency| ≤ 0.2 and a Li⁺ path mismatch < 0.5 nm (superseded): positions and velocities
  agree, and the gap is the kernel and edge terms of one 1 ns trajectory. Then:
  - C2 needs nothing more, and ucmd-analysis#2 closes on this result;
  - the NVE segment is not needed for this question.
- **(b) Positions and velocities disagree.** Consistency ≥ 0.66 (half the gap) and beyond 3 SEM with 20 blocks
  (superseded). Then the stored positions carry motion the velocities lack, or the velocities are too small.
  - It is a question for the bridge's output, independent of the thermostat.
  - A path mismatch ≥ 0.5 nm points to jumps of the positions; a smooth growth points to a scale error.
  - It goes to the author. A short run with every-step output on OpenMM's CPU platform would localise it; a GPU
    segment would not.
- **(c) Anything else:** reported as open, with the numbers.

**Amended 2026-12-27, the author's decision (given in the coordinating session), before any run.** The conditions
now read:
- **(a)** |consistency| ≤ 0.2 (the 5-block mean), **its 20-block SEM ≤ 0.1**, and a Li⁺ path mismatch < 0.5 nm.
  New: a condition on the term's error, so that a value such as 0.1 ± 0.5 is not read as agreement.
- **(b)** Consistency ≥ 0.66 (half the gap; the 5-block mean, as everywhere in this verdict), and its 20-block mean
  beyond 3 of its SEM (mean/SEM > 3). This states what the 2026-12-24 wording meant; it changes no outcome.
- **(c)** Unchanged: anything else.
- What follows from each outcome is unchanged. The review of #150 raised both points; section 10 H recommended them.

How it runs (changed 2026-12-27, section 10 H; the rule is that of the amendment above):
- A CPU job from the root of the queue's checkout, once this section's pull request is merged and that checkout is
  updated (`python3 tools/queue/update_checkout.py --links`). `--runs` names the folder that holds `nvt-long/`:
  section 8 wrote it under `../UnitcellMD-wtsc2`. The result goes next to the data, outside the live checkout.

```sh
S=studies/2026-12-07_sc2-a15-gk-velocities
D=../UnitcellMD-wtsc2/$S                       # holds runs/nvt-long (17 GB); adapt if the data moved
ls -l $D/runs/nvt-long/out/trajectory.h5       # must exist
python3 tools/queue/ucmd_queue.py submit command --needs cpu --priority 1 --as <session> \
    --title "SC-2/A1.5 README 10 E: split the L++ gap of nvt-long (about 30 min, up to 8 GB)" \
    -- ucmd-analysis/.venv/bin/python $S/analyze.py --diagnose nvt-long --runs $D/runs $D/result/sc2_a15_gap.json
```

- **What it checks first:** the file must be section 9's run (package hash, engine commit, 100 001 frames over
  20–1020 ps, from `result/sc2_a15_long.json`); anything else, or no file, ends with exit 2 and writes nothing.
- **What it prints last:** the terms of L₊₊ with 5 and 20 blocks, each with the Li⁺ path mismatch, and the verdict,
  (a), (b) or (c), by the amended rule above. The rule's numbers are constants at the top of `analyze.py`.
- **Cost:** reading 17 GB once and the C2 analysis of job 5e29 again, about 10–30 min on one core. Memory up to
  about 8 GB (section 10 H).
- **Window fix:** ucmd-analysis main has it since 2026-12-27 (#22, `84be7b9`). With it, `C2_reference` moves by
  about 0.1 % of L₊₊ against section 9; without it, it repeats section 9's values. The terms and the verdict do not
  depend on it. The output names the ucmd-analysis commit that ran (`analysis`).

### F. Also found: C2's Einstein window was one frame early (fixed in ucmd-analysis)

- **The defect.** `onsager_green_kubo` passed the fractions lo/(n dt) and hi/(n dt) to `slope`, which truncates.
  With frame times that carry rounding (this run: 0.010000000000012 ps), the Einstein fit of section 9 ran over
  4.99–9.98 ps, and section 7's over 4.995–9.99 ps. The Green–Kubo mean ran over 5–10 ps.
- **The fix.** It is on ucmd-analysis main since 2026-12-27 (#22, `84be7b9`): the fit now uses the window's own
  first and last lag.
  The test is an independent least-squares fit over the inclusive window; it failed by 0.25 % before the change.
- **The effect.** The window centre moves by 15 fs. With the running integral's slope in the window (about −1 per
  ps), that is about 0.02, roughly 0.1 % of L₊₊: not the gap.

### G. Commands and versions

- **Part B:** `ucmd-analysis/.venv/bin/python studies/2026-12-07_sc2-a15-gk-velocities/gap_from_results.py`.
- **Part D:** `… synthetic.py result/synthetic_gap.json --replicas 200 --workers 6`, about 7 min on 6 cores.
- **Tests:** `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-07_sc2-a15-gk-velocities` passes, 14 tests
  (9 new in `test_gap.py`); 18 since 2026-12-27 (section 10 H).
- **Versions:** ucmd-analysis branch `claude/2-gk-lpp-gap` (the window fix of F, on ca8d46c; merged into main as
  `84be7b9`, #22); Python 3.13, NumPy
  from its venv. The ucmd-engine bridge was read at 3060cc1 and checked against the run's engine d4aefdc:
  - `integrators.py` differs only in a docstring and an import;
  - `openmm_backend.py` at d4aefdc has the same write path: one `getState` after `integrator.step`, and the same
    `tracker.perm` for velocities and positions.

### H. Readiness of E (2026-12-27, before it runs)

A review of E's job before submitting it. The window and every criterion of sections 4–9 stay as they are. E's rule
was amended by the author on 2026-12-27, before any run (E).

**What was wrong with the job as written:**
- **Memory.** `com_trajectory` kept every chunk of atoms until the end, contrary to section 5 ("reduced on the
  way"). For the 1 ns segment that is 100 001 frames × 7036 atoms × 3 × 8 B × 2 (positions and velocities in
  float64), about 34 GB, more than the workstation's 31 GB of memory, while the GPU study runs beside it. How job
  5e29 got through (swap, presumably) is not recorded.
  - **Fixed:** each chunk is reduced to centres of mass as soon as it is read. The numbers are the same, bit for
    bit (test); the peak while reading is one chunk of atoms (0.7 GB) plus the centres of mass.
  - **Peak after reading,** measured on a scaled run (10 000 frames, 594 molecules like the box): Green–Kubo
    analysis 1.3 times, label check 1.8 times the 0.29 GB of centre-of-mass arrays; the gap terms add little. At
    100 001 frames: 2.9 GB of arrays plus up to 5.2 GB, so about 8 GB. CPU after reading: 13 s at 10 000 frames,
    so a few minutes at full length.
- **Data path.** The script looked for its segments only next to itself. The run had to use the copy in
  `../UnitcellMD-wtsc2`, which has no `--diagnose`, and the data are lost if that worktree is removed (the V-1
  water output was lost that way on 2026-12-04, docs/STATUS.md). `--runs` now names the data folder.
- **Not checked from here:** that `../UnitcellMD-wtsc2/…/runs/nvt-long` still exists on the workstation. The
  inventory of 2026-12-12 read the workspace's trajectories in full without an error (docs/STATUS.md); whether it
  covered this worktree is not recorded.

**Added to the script** (tested): the identity check against section 9's result file, the verdict of E as code,
and the provenance of the analysis code (this script's and ucmd-analysis's commit; invariant 9).

**For reading a (c), not a rule:** the path mismatch has a part that grows like a random walk (mine). The 10 fs
trapezoid of the stored velocities takes in the aliased part of the spectrum, which the positions do not carry. So
⟨|ΔR̃ − ΔR|²⟩ grows as 6 k_B T V |consistency| t. Over a block of 200 ps that is an RMS of 0.12 nm for a consistency
of −0.04 (0.3 % of L₊₊, C6's 10 fs value), 0.23 nm for −0.14 and 0.28 nm for −0.2, the edge of (a). By my estimate
the largest of five block maxima reaches 0.5 nm only near that edge. A path mismatch of 0.5 nm or more with a
consistency of −0.2 to 0 is then most likely this walk. A mismatch near a box vector (4.28 nm) is a jump of a
Li⁺ (a solvent molecule's jump moves the sum by 0.31–0.37 nm only, part E).

**For reading an (a), not a rule:** since the amendment of 2026-12-27, (a) also requires the consistency term's
20-block SEM to be ≤ 0.1. For consistent data the term is ≤ 0 (minus the aliasing). A positive value inside (a)'s
band that stands beyond 3 SEM with 20 blocks is still (a), because it is too small to explain the gap. Section 11
should say so: positions would then carry a little motion that the velocities lack.

**What follows from each outcome** (recommendation; closing the issue is the author's call):
- **(a):** the result and a section 11 with the numbers are committed, with a STATUS entry; ucmd-analysis#2 closes.
  No NVE segment and no further run are needed for #2. Whether τ = 0.1 ps changes L itself (C4 over 1 ns) is a
  separate question, and it matters only if Green–Kubo becomes a production estimator.
- **(b):** the A1.5 code is not at fault: the gap sits in the input. The finding goes to a new ucmd-engine issue
  (the bridge's output), with SC-2 reopened in `docs/tasks.toml`. The short run with every-step output on OpenMM's
  CPU platform of E localises it. #2 can then close with a link, since its acceptance items are met.
- **(c):** the numbers go into section 11 as open. #2 stays open until the author decides, with the paragraph
  above for a path mismatch that alone keeps (a) from applying.

**Review of #150 (2026-12-27), corrected in place above:** the run's spread ratio (0.24, not 0.22) and the
percentages behind it (D); the thermostat leftover (about 10⁻⁷, not 10⁻⁹, of v dt per step; A); the strength of
the evidence (Verdict, D); the kernel's grid error (B); "in expectation" and "consistent with" for the aliasing
(C); solvent jumps in the path mismatch (E); the window fix on main (F, G). The review reproduced the kernel term
(0.816) and `--diagnose` to 3·10⁻¹², and re-derived the thermostat exclusion from the bridge's code. Its two
questions on the rule of E (no error condition in (a); which block count (b) means) were decided by the author:
the amendment in E.

## 11. Result of section 10 E (2026-12-30; `result/sc2_a15_gap.json`, job `j20261229-194416-61d2`)

**Verdict: (a), statistics.** Positions and velocities agree. The gap of section 9 is the kernel and edge terms of one
1 ns trajectory. By the rule of section 10 E (fixed 2026-12-24, amended by the author 2026-12-27, both before the run),
ucmd-analysis#2 closes on this result, and no NVE segment is needed for it.

**The run.**
- CPU job on `workstation-cpu`, submitted 2026-12-29 (`docs/decisions/delegated-2026-12-29.md`, table of prepared
  jobs; in PR #177). It started after the reboot of 2026-12-30 and ended the same morning with exit 0.
- Same file as section 9: the identity check passed (100 001 frames over 20–1020 ps, engine `d4aefdc`, package hash as
  in `sc2_a15_long.json`).
- Analysis code: this folder at `5154fe1`, ucmd-analysis at `8d6b182`, both clean. That ucmd-analysis has the window fix
  of section 10 F.
- The output was written next to the data, in `../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/result/`.
  It is committed here unchanged (SHA-256 `717f3947…07ea`).

**L₊₊, Einstein − Green–Kubo over 5–10 ps, split into its three terms** (units 10³⁶ (J m s)⁻¹; mean ± SEM over blocks):

| term | 5 blocks of 200 ps (C2's) | 20 blocks of 50 ps |
|---|---|---|
| kernel | +0.785 ± 0.299 | +0.795 ± 0.333 |
| edge | +0.514 ± 0.202 | +0.972 ± 0.775 |
| consistency | +0.013 ± 0.013 | +0.017 ± 0.008 |
| **total** | **+1.311 ± 0.363** | +1.785 ± 0.921 |
| Li⁺ path mismatch, largest block | 0.024 nm | 0.021 nm |

**The rule, term by term.**
- |consistency| = 0.013 ≤ 0.2 (5-block mean): met.
- Its 20-block SEM, 0.008 ≤ 0.1: met.
- Li⁺ path mismatch 0.024 nm < 0.5 nm: met. Per block 0.017–0.024 nm, the size of the synthetic currents' quadrature
  error (0.02–0.03 nm, section 10 E). PF₆⁻: at most 0.007 nm.

**Reading.**
- **Total:** with the window fix, C2's gap is 1.311 ± 0.363, against 1.33 ± 0.36 in section 9. The fix moved it by
  about 0.1 % of L₊₊, as section 10 E said it would.
- **Kernel:** 0.785 on every frame, against the grid estimate of 0.82 (grid error up to about 0.15) in section 10 B.
  It is positive in 4 of the 5 blocks.
- **Edge:** 0.514 ± 0.202, the rest. With 20 blocks it is 0.97 ± 0.77 and not resolved.
- **Consistency:** small and slightly positive, +0.017 ± 0.008 with 20 blocks (2.2 SEM). That is 0.12 % of L₊₊ and too
  small to matter for the gap. For consistent data the term is expected between −0.14 and 0 (section 10 E). A value
  this small and inside (a) is still (a) (section 10 H, "For reading an (a)"). It is not explained here.
- **C2's other rows**, again with the window fix: GK − Einstein for L₋₋ −0.80 ± 0.70, κ −0.014 ± 0.050 S/m and
  t₊ −0.013 ± 0.009, as in section 9's table. L₊₋, which that table does not list, is −0.79 ± 0.47. All are within
  2 SEM.
- **Label check at 10 fs** (for information only, section 10 E). Li⁺ RMS 0.111, others 0.010–0.017; no molecule has
  r > 1 in any frame. C1's bound (RMS ≤ 0.10) was derived for h = 5 fs from an error of (ωh)²/6 (section 4).
  At h = 10 fs the same estimate gives 4 × 0.027 ≈ 0.11 for Li⁺, which is what the run shows. So the flag `pass: false`
  in the file is the 10 fs interval, not a fault. C1 stays as decided in section 7.

**What follows** (section 10 H, outcome (a)):
- ucmd-analysis#2 closes.
- No NVE segment and no further run are needed for #2.
- Whether τ = 0.1 ps changes L itself (C4 over 1 ns) remains a separate question. It matters only if Green–Kubo becomes
  a production estimator.

**Command** (as in section 10 E; run from the queue's checkout):

```sh
ucmd-analysis/.venv/bin/python studies/2026-12-07_sc2-a15-gk-velocities/analyze.py --diagnose nvt-long \
    --runs ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/runs \
    ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/result/sc2_a15_gap.json
```
