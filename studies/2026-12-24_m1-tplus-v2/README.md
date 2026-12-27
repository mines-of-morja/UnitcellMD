# t₊ and the Onsager coefficients of M1 from V-2's trajectories

- **Label:** exploration (publication.md rule 1: engine and bridge are not tagged releases, two or three runs per box size).
- **State:** prepared 2026-12-24, **not run**. Question, method, checks and readings below were written before any
  trajectory was read for this purpose.
- **Question:** what are t₊ (solvent frame) and L₊₊, L₋₋, L₊₋ of the model M1 for 1 M LiPF₆ in EC:EMC 3:7 at 20 °C?
- **Why:** the analysis repository `ucmd-inverse` asks which ion M1 gets more wrong (its rule R1, `docs/design.md` §5). κ
  alone cannot say; the split into σ₊ and σ₋ needs t₊ in the frame of the measured value, the solvent frame (SOL, ADR 0013).
  `ucmd-inverse/docs/findings.md` §1 therefore reports R1 as "not evaluable".
- **No new MD.** V-2 computed κ from these runs but did not store L_ij or t₊.
- **Requested by:** task INV-1 (`docs/tasks.toml`). Prepared by Claude Opus 5.6 (`claude-opus-5-6`).

## Input

The seven NVT runs of V-2 ([README](../2026-11-28_box-size-1M/README.md)), 10 ns each, a frame every 4 ps:

| size | runs | atoms |
|---|---|---|
| 1× | `2026-11-28_box-size-1M-nvt1x`: `m1_1x_s1`, `_s2`, `_s3` | 7036 |
| 2× | `2026-11-28_box-size-1M-nvt2x`: `m1_2x_s1`, `_s2` | 14072 |
| 8× | `2026-11-28_box-size-1M-nvt8x`: `m1_8x_s1`, `_s2` | 56288 |

Each is `studies/<study>/runs/<run>/T20C/out/trajectory.h5` on the compute workstation (not in git).

**Already known when this was written:**

- **κ of the seven runs** (`docs/research/finite-size/v2.json`, field `kappa`): 0.352, 0.321, 0.099, 0.422, 0.449, 0.469,
  0.319 S/m; mean 0.347 ± 0.047. `m1_1x_s3` is the low one.
- **D of the ions** (same file, `D_Li_blocks`, `D_PF6_blocks`). Without any correlation between ions they give
  D₊/(D₊ + D₋) = 0.38 (mean over the runs).
- **One short-time t₊ of the same box:** t₊^COM = 0.49 ± 0.03 from Green–Kubo up to 10 ps, 1 ns of NVT
  ([SC-2 / A1.5](../2026-12-07_sc2-a15-gk-velocities/README.md), §9). The ions are not diffusive at 10 ps, so it does not
  answer the question.

## Method, fixed

`tplus.py` runs `ucmd_analysis.transport.transport` on each run with the settings of V-2's κ: 0.5 ns skipped, 5 blocks, a
line over 10–50 % of a block's lags, formal charges ±1, 293.15 K. Run list, skip, blocks, temperature and jackknife are
imported from V-2's `analyze.py`.

1. **Pooled value: average L_ij over the seven runs, then form t₊** (ratio of means).
   - Reason: t₊ = (L₊₊ − L₊₋)/(L₊₊ + L₋₋ − 2L₊₋), and the denominator is κ. In a single run it can come close to zero
     (0.099 S/m), so a mean of single-run ratios is dominated by the worst run.
2. **Every run has the same weight.**
   - Reason: L_ij comes from one collective coordinate per run. Its noise does not fall with the number of ions, which is
     V-2's argument for its unweighted κ line.
3. **Error: jackknife over runs**, one run left out at a time. Blocks of one run are not independent starts
   (publication.md rule 2).
4. **Frames.** The library gives L_ij in the centre-of-mass frame (COM) and t₊ in COM and SOL. L_ij is also reported in SOL,
   transformed as in design A11 §2.
5. **Variants, reported and never the headline:**
   - the mean over runs of each run's own t₊, formed from that run's L_ij;
   - the pooled t₊ and κ without `m1_1x_s3`. The run stays in the headline: nothing is known to be wrong with it.
6. **Per box size:** t₊ pooled within 1×, 2× and 8×.

In the result file, `t_plus_*` under `runs` is the library's mean over five block ratios. It can be far off when one
block's κ is near zero. It is a record of the library's output and enters no other number.

## Checks: if one fails, no result is written

| check | tolerance | why |
|---|---|---|
| κ, κ_NE, D(Li⁺), D(PF₆⁻) of every run equal `v2.json` | 10⁻⁶ relative | same runs, same estimator; D notices swapped ions |
| t₊^SOL from the transformed L_ij equals the library's, in every block | 10⁻⁹ | ADR 0013, decision 5 |
| the mass fractions are the same in all runs | 10⁻⁹ | one composition at every size |

**Why 10⁻⁶.** Both codes fit the same line to the same κ, but take the frame interval differently (first difference against
median), which gives 2·10⁻¹⁰ on synthetic runs with the real time axis. The likely mistake is far larger: starting one frame
later moves κ of the three 1× runs by 0.27 to 0.42 %. That is the difference between `kappa` and `trial_protocol` in
`v2.json`: `trial_protocol` rounds the start up to frame 126, because the time axis is a running sum of 1 fs steps and its
first interval is just below 4 ps. This study uses frame 125, as `kappa` does.

## Readings, fixed

- **Headline:** the pooled t₊^SOL ± SE. This study only measures; R1 is evaluated in `ucmd-inverse`.
- **Box size:** t₊ depends on the box size only if |t₊(8×) − t₊(1×)| > 2 combined SE. Otherwise "not resolved": three,
  two and two runs cannot show a trend smaller than that. With two runs even the SE is a rough number.
- **Robustness:** if a variant differs from the headline by more than the headline's SE, the result says so. The headline
  does not change.
- No parameter is chosen from t₊ or L_ij (ADR 0027).

**What it can resolve.** `ucmd-inverse/docs/roadmap.md` expects an SE of t₊ of about 0.06. `planning/expected_error.py`
replaces the ions by ideal random walks with V-2's D and κ/κ_NE and gets 0.04 to 0.06, depending on where the correlations
sit. Real ions are subdiffusive at these lags (V-2, decision 3), so the true error may be larger.

- **κ of `m1_1x_s3` is not strange:** the same walks give κ a spread of about 30 % between runs; V-2's is 36 %.
- **The measurement limits R1, not this study.** The measured t₊ is 0.16 (ledger `landesfeind2019_tplus_1M_20C_ec_emc`) with
  the project's band of ±0.1 (`docs/research/targets/targets.json`, T4). To first order in the errors, R1 names an ion only
  if M1's t₊^SOL is at least 0.48 (same script). Below that the answer will be "not resolved".

**Limits.** One concentration and temperature. The lags (0.19–0.94 ns) are before the ions' diffusive regime. V-2 predates
ADR 0020: its slow modes are about 3.6 K warm (V-2's README).

## Running it

**Cost:** 1 to 2 min of computing on one core and **about 6 GB of memory** for an 8× run, one run at a time.

- Basis: `tplus.py`'s per-run function on synthetic files of the real shape, on another computer, with the file in memory:
  3.3, 5.9 and 12.5 s and 0.79, 1.48 and 2.89 GB for 7036, 14072 and 28144 atoms. The 8× value is a linear extrapolation.
- Reading comes on top: 4.9 GB of trajectories (atoms × 2501 frames × 12 bytes), read fully once before the analysis. The
  speed of that disk is not known here.

From the root of the workspace on the compute workstation:

    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as SESSION \
        --title "INV-1: t+ and L_ij of M1 from V-2 (about 10 min)" -- \
        bash studies/2026-12-24_m1-tplus-v2/run.sh

`run.sh` first reads every input to its last byte and stops by name if one is missing or gives an I/O error (docs/STATUS.md,
#79). It needs `ucmd-analysis` with `solvent_frame_l` (commit 4ab01a7 or later). Data in another place: `UCMD_STUDIES`,
`UCMD_RUNS_DIR`, `UCMD_ANALYSIS_PYTHON`, see its header. It writes `result/tplus.json` and never replaces an existing one.

Tests, on seven synthetic runs with a known t₊: `ucmd-analysis/.venv/bin/pytest studies/2026-12-24_m1-tplus-v2`.

## Result

Not run yet.
