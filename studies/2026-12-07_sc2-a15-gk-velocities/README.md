# SC-2 / A1.5 Q2 — velocities from the GPU bridge: HIP label check and the Green–Kubo table

- **Status:** done 2026-12-08 (section 7): C1 and C2 pass; C3's longer NVT segment follows (section 8).
  Planned 2026-12-07, criteria fixed before any run (section 4). Decided under the author's delegation
  (`docs/decisions/delegated-2026-12-07-board.md`, D2).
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

