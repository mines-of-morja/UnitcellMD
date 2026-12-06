# V-2: box-size series of the 1 M box: D at infinite size and η without new code

- **Label:** measurement, exploration under publication.md rule 1 (engine and bridge are not tagged releases).
  - The plan, the analysis and its tests were committed before the first V-2 run.
  - A draft of `analyze.py`, the recipes and the three 1× NVT packages went into the author's commit c91457f first. No V-2 run
    had started then.
- **Question.** How do D of Li⁺, PF₆⁻, EC and EMC depend on the box edge L of the 1 M M1 box at 20 °C? The answers wanted:
  - D at infinite size;
  - from the Yeh–Hummer slope, the model's shear viscosity η: D(L) = D∞ − ξ k_B T/(6π η L), ξ = 2.837297. This is an
    independent check of V-1 (Green–Kubo);
  - whether the collective κ depends on L.
- **Why:** Jo's feedback §1. κ_NE is compared with experiment without the finite-size correction, which for this box is
  +30 to +60 % on κ_NE for η = 7 to 3.5 mPa s, and κ/κ_NE = 0.90 is then biased high.
- **Requested by:** task V-2 (`docs/tasks.toml`). Planned by the agent finite-size under the author's delegation of 2026-11-28.
  The orchestrator accepted the sizes and the cost the same day.
- **Folders:**
  - this study: stage 1, NPT of the 2× and 8× boxes. It also holds the plan, `analyze.py` and its tests;
  - `2026-11-28_box-size-1M-nvt1x`, `-nvt2x`, `-nvt8x`: stage 2, NVT productions.

## Design

| Size | Atoms (LiPF₆ / EC / EMC) | L (nm) | 1/L (nm⁻¹) | Seeds | NPT (stage 1) |
|---|---|---|---|---|---|
| 1× | 7036 (47 / 168 / 332) | 4.282 | 0.2335 | 3: the scan's `base_s1..3` (T2 M1 packings 20261124–26) | the scan's own 5 ns runs (same engine and protocol) |
| 2× | 14072 (94 / 336 / 664) | about 5.40 | 0.185 | 2 new packings (20261191, 92) | 3 ns, this study |
| 8× | 56288 (376 / 1344 / 2656) | about 8.56 | 0.117 | 2 new packings (20261195, 96) | 3 ns, this study |

- **Composition:** k× Lehnert's 1 M counts (SI Table S1), so concentration and force field (T2 M1: EC Caleman 2012, EMC LigParGen, JJ06 Li⁺,
  CL&P PF₆⁻, ζ = 0.75) are those of the 1× box. The 1× box edges are 4.282–4.283 nm in T2 and in the scan (V-6 groundwork).
- **Stage 1 (NPT):** the scan's (T2) protocol, 3 ns from packing: 1 atm, 1 fs, Nosé–Hoover τ 0.1 ps, C-rescale (on the GPU the
  Monte Carlo barostat) τ_p 1 ps every 25 steps, 1.4 nm, PME 10⁻⁵, LJ tail, HIP mixed, `ucmd` 2ea7e82.
- **Stage 2 (NVT):** start at the mean volume of the last 1 ns of the NPT run, scaled from its last frame
  (`tools/study/package_from_run.py`; `make_nvt_packages.sh` for 2× and 8×; Lehnert SI S1.1, as the pilot).
  - 10 ns at 1 fs, Nosé–Hoover chain τ 0.1 ps, otherwise as stage 1.
  - A frame every 4 ps, a checkpoint every 0.1 ns. The first 0.5 ns are skipped.

### Decisions (agent finite-size, under the author's delegation)

1. **Decided 2026-11-28 by agent finite-size under the author's delegation: sizes 1×, 2×, 8× (L × 1, 1.26, 2).**
   - Reason: the 1/L range is 0.117 nm⁻¹ instead of 0.086 for 1×/2×/4×. At about the same cost the slope error is about
     0.7 times as large (decision 2, `planning/design.py`).
   - The literature's "box-size independent" checks only doubled the volume (L × 1.26), which cannot resolve the correction
     (agent literature, `docs/research/literature-2026-11-28/viscosity-transport.md`).
   - **Rejected alternative:** 1×/2×/4× with three seeds each, about 45 GPU-h, about 1.4 times the error on η.
   - What would change it: an 8× throughput far below the estimate (decision 6).
2. **Decided 2026-11-28 by agent finite-size under the author's delegation: seeds 3 / 2 / 2.**
   - Measured noise: nine existing 1× runs (the scan's, T2 M1's and SC-1's 0.5 fs baselines, 3.5 ns analysed, lags
     0.2–1 ns). Per-run SD of ln D is about 5 % for EMC, 5.5 % for EC, 8 % for Li⁺ and 12 % for PF₆⁻.
     `planning/noise_1x.py` computes these.
   - **Planning model:** noise ∝ 1/√(N t). Splitting the molecules of each run in halves predicts a spread of 3.7–10 %; the
     spread between runs is 1.15–1.3 times that. So most of the noise is particle statistics and falls with N. The
     pessimistic model keeps the 1× noise at every size.
   - At η = 5 mPa s the relative error of S is 0.06–0.09 in the planning model and 0.10–0.15 in the pessimistic one. The two
     ends are the common slope with independent species and the best single species (`planning/design.py`). For
     1×/2×/4× (3/3/3) it is 0.09–0.12 and 0.12–0.17.
   - 1× is cheapest and noisiest, so it gets the third seed. Fewer than publication.md rule 2's four replicas, hence the
     exploration label.
   - What would change it: an 8× spread between seeds larger than the 1× spread. More seeds would then go in a new study.
3. **Decided 2026-11-28 by agent finite-size under the author's delegation: 10 ns NVT, D fitted over lags 0.5–2.5 ns.**
   - **The ions are not diffusive at the lags the trials used.** Measured in the scan's base runs, β = d ln MSD/d ln t of
     Li⁺ is 0.77 at 0.2 ns, 0.80 at 0.4 ns and 0.87 at 0.8 ns; PF₆⁻ is similar; EC and EMC are 0.93–0.99 at 0.4–0.8 ns.
   - The trials' block estimator (5 blocks of 0.7 ns, lags 70–350 ps) reads D_Li 14–36 % above a fit over lags
     0.35–1.75 ns (three groups of three runs), and D_PF6 −4 to +21 %.
   - Lags up to 2.5 ns need about 4 times that in run length for averaging over time origins, hence 10 ns. A check window
     of 1–4 ns shows whether D has converged (trials rule 6).
4. **Decided 2026-11-28 by agent finite-size under the author's delegation: 1 fs** (ADR 0017).
   - The 1× point then continues the scan's baselines: same packings, engine and protocol as T2 and the scan.
   - η is that of the 1 fs liquid, which is about 3 K warm, with D 5–10 % high against 0.5 fs (SC-1). V-1 should be
     compared at the same step.
5. **Decided 2026-11-28 by agent finite-size under the author's delegation: Nosé–Hoover in NVT, 1× from the scan's ends.**
   - **The thermostat must conserve momentum.** Nosé–Hoover is deterministic and conserves momentum, so the
     hydrodynamics behind the 1/L term stays intact. A per-particle stochastic thermostat (Langevin) damps it and biases
     the slope. τ = 0.1 ps is the pilot's and Lehnert's value. V-3 tests coupling effects, and its result is to be read
     against this choice.
   - **1× starts from the scan's ends.** The 1× NVT runs start from the 5 ns NPT ends of the scan's baselines instead of
     new NPT runs. This saves three runs and pairs NPT (scan) with NVT on the same packings.
   - The equilibration age differs: 5 ns from packing for 1×, 3 ns for 2× and 8×. In the nine 1× runs, D shows no resolved
     drift after 2 ns from packing: 1 ns segments, trend −2 ± 2 % per ns at most (EMC, Li⁺), the 1–2 ns segment 7–10 % high
     (`planning/noise_1x.py`).
   - What would change it: a drift in the NVT halves (reported).
6. **Decided 2026-11-28 by agent finite-size under the author's delegation: a cost rule for 8×, fixed before any run.** If the
   8× NPT runs slower than 150 steps/s, so that 10 ns NVT would exceed 18.5 h, the 8× NVT is 6 ns instead, with the same fit
   window. This is decided on cost alone, before any result. It changes `-nvt8x/study.toml` before any job is queued for it.

### Cost (GPU throughput from the run logs, HIP mixed, MI50)

| Stage | Throughput | Wall time per run | Runs | GPU-h |
|---|---|---|---|---|
| 1× NVT 10 ns | 1230–1640 steps/s at 7036 atoms (scan `base_s3`, T2) | 1.7–2.3 h | 3 | about 6.6 |
| 2× NPT 3 ns + NVT 10 ns | about 850 steps/s (13392 atoms ran 886 in SC-4) | 1.0 + 3.3 h | 2 | about 8.6 |
| 8× NPT 3 ns + NVT 10 ns | about 225 steps/s, extrapolated at 12–13 million atom-steps/s (10000–13392 atoms measured) | 3.7 + 12.3 h, plus 3 min packing | 2 | about 32 |
| **Total** | | | 7 | **about 47; about 60 with a 30 % margin for GPU hangs** |

Disk: about 5.5 GB of trajectories (8×: 1.7 GB per NVT run).

## Analysis, fixed before the runs (`analyze.py`, tests in `test_analyze.py`)

Per NVT run, after skipping 0.5 ns:

1. **D of each species.**
   - Input: the molecular centres of mass in the barycentric frame, and their self-MSD averaged over time origins.
   - D = slope/6 of a straight line over lags **0.5–2.5 ns**. β is reported over the same window.
   - Check window: lags 1–4 ns. Drift: D on the two halves, lags 0.25–1.25 ns.
2. **κ and κ_NE, the trials' estimator:** formal charges ±1, 5 blocks, a line over 10–50 % of a block's lags. For 1× the
   library's `transport` is also run, for direct comparison with the scan's NPT numbers.

Across the seven runs:

3. **Joint Yeh–Hummer fit:** D_i,r = D∞_i − S/L_r, with S common to the four species.
   - Weights ∝ atoms/7036 per run, and 1/s_i² per species from that species' own line.
   - Errors: jackknife over runs, leaving all species of a run out together.
   - **η = ξ k_B T/(6π S)**, with the interval from S ± 2 SE.
4. **D∞_i:** the intercepts of the joint fit, with their jackknife SE.
5. **κ_NE∞ = e² n (D∞_Li + D∞_PF6)/(k_B T)** in the long-time sense. **κ/κ_NE, corrected:** κ and κ_NE both from the block
   estimator, with each run's κ_NE raised by the fitted shift 2S/L.
6. **κ against 1/L:** an unweighted line, because the collective noise does not fall with N. Slope ± jackknife SE.

**Readings, fixed before the runs:**

- **R1:** η is *resolved* if S ≥ 3 SE. Otherwise only a lower bound is given: η > ξ k_B T/(6π (S + 2 SE)).
- **R2:** the species agree if χ² of the per-species slopes against the common one is ≤ 7.81 (3 dof, 95 %). Otherwise the
  common fit stays the reported number, with the deviating species named and its own slope given.
- **R3:** linearity. The 2× point's residual from the joint line is reported, in SE.
- **R4:** against V-1 (Green–Kubo), V-2 and V-1 *agree* if 1/η differs by at most 2 combined SE; 1/η is the quantity the
  slope measures. Against measurement, reported only:
  - Logan 2018, EC:EMC 3:7 at 1.0 mol/kg, 20 °C: 3.05 cP (ledger `logan2018a21_eta_ec_emc_3_7`; molal);
  - Gruber 2026, 1 M, 20 °C: 3.16 mPa s, another solvent, so a band (ledger `gruber2026_si1_eta_rho_ec_dmc_emc_vc`).
  - η is a test quantity: no parameter is chosen from it, nor from D or κ.
- **R5:** κ depends on box size if |slope| > 2 SE. Otherwise the size of change that 1× to 8× could have resolved is stated.
- **R6:** settling. The NPT densities of 2× and 8× must settle: halves within 0.3 %, SC-4's rule. They are reported against
  the 1× density, a finite-size check for V-4's assumption. NVT drifts are reported. No run is extended after looking.

**Prediction (before the runs):**
- η between 3 and 10 mPa s, likely above the measured ≈ 3.1, because EMC is about 30 % over-cohesive (SC-7 step 0). Then
  ΔD(1×) = 1.4–4.1 × 10⁻¹¹ m²/s per species.
- D_Li at lags 0.5–2.5 ns comes out 10–30 % below the trials' block values, D_PF6 less. So κ_NE∞ can stay below the 0.65–0.80 S/m
  of Jo's table even with η in that range.
- κ shows no resolved size dependence; a single run has about ±20–30 %.

**Already seen:** the scan's base runs (NPT, 5 ns) and the noise and β numbers above. None of the NVT runs exists.
(This was the state before the runs. All seven NVT runs are done; see [Result](#result).)

## Running it (workspace root)

    # stage 2, 1x, and stage 1 (priority 1, one job per run)
    python3 tools/queue/ucmd_queue.py submit study 2026-11-28_box-size-1M-nvt1x --needs gpu-hip-mixed --runs m1_1x_sK/T20C ...
    python3 tools/queue/ucmd_queue.py submit study 2026-11-28_box-size-1M --needs gpu-hip-mixed --runs m1_2x_sK/T20C ...
    # after the NPT jobs of a size: its packages (CPU, seconds), then its NVT jobs
    bash studies/2026-11-28_box-size-1M/make_nvt_packages.sh 2x
    # analysis (ucmd-analysis venv)
    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-11-28_box-size-1M/analyze.py \
        docs/research/finite-size/v2.json            # add --partial for a look before all runs are done

**Missing literature (for the author):**
- Jamali et al., J. Chem. Theory Comput. 14, 5959 (2018): η from finite-size D, the method of this study and Lehnert's
  ref. 101;
- Yeh & Hummer, J. Phys. Chem. B 108, 15873 (2004);
- Shao et al., J. Phys. Chem. B 124, 4774 (2020): the box-size dependence of the Nernst–Einstein deviation.

None is in `../Lit`.

## Result

Analysed 2026-12-04 by queue job `j20261204-195104-03d2` (CPU), from the workspace root:

    env HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-11-28_box-size-1M/analyze.py \
        docs/research/finite-size/v2.json

Every number below is a field of [`docs/research/finite-size/v2.json`](../../docs/research/finite-size/v2.json) (rounded;
`preliminary` false, `not_finished` empty), or plain arithmetic on its fields where the text says so. The trajectories
stay local. All seven NVT runs ran 10 ns at 1 fs (9.5 ns analysed after the 0.5 ns skip), so the 8× cost rule
(decision 6) did not shorten them.

**Per size** (mean ± SE over runs; D in 10⁻¹¹ m²/s from lags 0.5–2.5 ns; κ and κ_NE in S/m):

| size | runs | L (nm) | D Li⁺ | D PF₆⁻ | D EC | D EMC | κ | κ_NE |
|---|---|---|---|---|---|---|---|---|
| 1× | 3 | 4.283 | 4.54 ± 0.13 | 8.52 ± 0.09 | 14.49 ± 0.46 | 9.05 ± 0.16 | 0.257 ± 0.080 | 0.496 ± 0.002 |
| 2× | 2 | 5.397 | 4.87 ± 0.01 | 8.32 ± 0.04 | 14.55 ± 0.13 | 9.60 ± 0.46 | 0.436 ± 0.014 | 0.500 ± 0.001 |
| 8× | 2 | 8.566 | 5.40 ± 0.23 | 8.26 ± 0.11 | 14.50 ± 0.24 | 10.06 ± 0.12 | 0.394 ± 0.075 | 0.518 ± 0.013 |

Per run (field `runs`), κ is 0.352, 0.321, 0.099 (1×), 0.422, 0.449 (2×) and 0.469, 0.319 S/m (8×).

**Joint Yeh–Hummer fit** (field `fit`; estimate ± jackknife SE):

| quantity | value |
|---|---|
| common slope S | 1.24 ± 2.77 × 10⁻¹¹ m²/s·nm |
| η from S (2 SE interval) | lower bound 8.99 mPa s, upper bound ∞ (`resolved` false) |
| D∞ Li⁺, PF₆⁻, EC, EMC | 5.37 ± 0.57, 8.49 ± 0.53, 14.68 ± 0.60, 10.03 ± 0.49 × 10⁻¹¹ m²/s |
| own slope Li⁺, PF₆⁻, EC, EMC | 7.42 ± 3.06, −1.84 ± 1.55, −0.11 ± 4.28, 8.15 ± 2.37 × 10⁻¹¹ m²/s·nm |
| χ² of the own slopes against S (3 dof) | 16.6 (`consistent` false) |
| κ_NE∞ | 0.526 ± 0.041 S/m |
| κ, mean of the seven runs | 0.347 ± 0.047 S/m |
| κ against 1/L: slope, intercept | −1.18 ± 1.12 S/m·nm, 0.568 ± 0.209 S/m |
| κ/κ_NE uncorrected; corrected (κ mean / κ_NE,blocks∞) | 0.68 ± 0.09; 0.66 ± 0.12 |

**Readings fixed before the runs:**

| | rule | outcome |
|---|---|---|
| R1 | η resolved if S ≥ 3 SE | **not resolved**: S/SE = 0.45 (arithmetic). Only the lower bound is given: η > 9.0 mPa s. |
| R2 | species agree if χ² ≤ 7.81 | **not held**: χ² = 16.6. The common fit stays the reported number. Deviation of each own slope from S, in its own SE (arithmetic): EMC +2.9, Li⁺ +2.0, PF₆⁻ −2.0, EC −0.3. |
| R3 | residual of the 2× point from the joint line, in SE | **not reported**: `analyze.py` does not compute it and it is not in `v2.json`. |
| R4 | V-2 and V-1 agree if 1/η differs by ≤ 2 combined SE | 1/η = 0.020 ± 0.045 (V-2) against 0.078 ± 0.011 (mPa s)⁻¹ (V-1, 12.8 ± 1.7): 1.2 combined SE (arithmetic). Formally they agree, but V-2's 1/η is consistent with zero, so this is no check of V-1 (R1). Against measurement (reported only): Logan 2018 3.05 cP, Gruber 2026 3.16 mPa s (band); V-2's lower bound is already about three times both. |
| R5 | κ depends on L if \|slope\| > 2 SE | **no resolved dependence**: \|slope\|/SE = 1.06 (arithmetic). From 1× to 8× (Δ(1/L) = 0.117 nm⁻¹) a change of about 0.26 S/m could have been resolved (2 SE × Δ(1/L), arithmetic). |
| R6 | NPT densities settle: halves within 0.3 % | **held**: largest \|halves\| 0.16 % (1× `s1`). Densities 1.1937–1.1949 (1×), 1.1937, 1.1940 (2×), 1.1941, 1.1941 g/cm³ (8×): 2× and 8× agree with 1× to better than 0.1 %. |

NVT drifts (two halves, lags 0.25–1.25 ns; field `drift_*_pct`) range from −13.0 to +8.0 % for Li⁺, −3.4 to +14.4 % for
PF₆⁻, −1.7 to +2.7 % for EC and −1.9 to +8.0 % for EMC. β over the fit window is 0.85–0.90 (Li⁺), 0.92–0.97 (PF₆⁻),
0.95–1.00 (EC) and 0.92–0.96 (EMC).

**Reading** (as in `docs/decisions/delegated-2026-12-04.md`, "Reading today"; nothing beyond it). D(Li⁺) rises with L,
but the four species do not follow one 1/L law, and the common slope is unresolved. Its η bound (> 9 mPa s) is
consistent with V-1's 12.8 mPa s but does not check it. The finite-size correction of κ_NE from the fit is +6 % (0.526
at infinite size against 0.496 at 4.3 nm). With V-1's η, Yeh–Hummer gives about +17 %. So the correction lies between
+6 % and +17 %, not the +45 % that the measured viscosity implied. The Onsager κ has no resolved size slope, and κ/κ_NE
is 0.66 ± 0.12 at infinite size. Limits stated there: V-2 predates ADR 0020 (slow modes about 3.6 K warm), and it has
two or three runs per size.
