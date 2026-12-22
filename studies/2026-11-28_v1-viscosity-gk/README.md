# 2026-11-28 — V-1: Green–Kubo shear viscosity of pure EMC and of the 1 M M1 box (GPU)

Planned by agent viscosity under the author's delegation of 2026-11-28 (task V-1, `docs/tasks.toml`). Design and
decisions: [docs/design/V-1-viscosity-gpu.md](../../docs/design/V-1-viscosity-gpu.md). This README, `analyze.py` and its
tests were committed before the first run.

## 1. Question

What is the shear viscosity η of the model, for pure LigParGen EMC at 25 °C and for the 1 M LiPF₆ EC:EMC 3:7 box of
model M1 at 20 °C? It decides:

- **T4** (slow ions, `docs/research/trials/T4-slow-ions.md`): solvent too viscous (a) or Li⁺ bound too strongly (b), by
  the rule fixed there with the approved 25 % margin;
- the **Yeh–Hummer correction** of D and κ_NE of the 1 M box (Jo's feedback §1): ΔD = ξ k_B T/(6π η L), ξ = 2.837297;
- the reading of **SC-7 step 0** (EMC 30 % over-cohesive: is it also too viscous?).

η is a test quantity. No parameter is chosen from it.

## 2. Method

Green–Kubo with the bridge's atomic pressure tensor (spec 0.1.1 columns; strain finite differences, design §2–§4),
written every 4 fs. The bridge code is on ucmd-engine branch `v1-bridge-pressure-tensor` (worktree `ucmd-engine-visc`),
not on the queue's engine copy, so every run is a queue *command* job: `bash studies/2026-11-28_v1-viscosity-gk/run.sh RUN`.

**Validity conditions (fixed now, checked before the result is read):**

1. The GPU validation `ucmd-engine-visc/validation/v1-pressure-tensor` passes: bridge tensor equals the CPU engine's
   within 1 bar per component on the water and 1 M single points (double precision), and the GPU Green–Kubo η of SPC/Fw at
   Wu 2006's conditions agrees with Wu's 0.75 cP and with our CPU value 0.768 ± 0.015 mPa s (design §6).
2. The sampling check of the same job: η from the every-step EMC and 1 M runs, subsampled to 4 fs, within 1 % of the
   1 fs value at every lag ≥ 0.5 ps. If not, these runs are repeated with `every = 2`.
3. The fitted slow time τ₂ lies below t_cut (the window). If τ₂ ends on the window's edge, the plateau was not reached and
   η is reported as a lower bound, not a value.

## 3. Protocol

| | EMC | M1, 1 M |
|---|---|---|
| packages | the ends of the 1 fs NPT runs `2026-11-25_timestep-emc-1fs/runs/emc_500_s1..3` (500 EMC, 7500 atoms) | the ends of the scan baselines `2026-11-24_parameter-sensitivity-1M/runs/base_s1..3` (7036 atoms; the same as V-2's 1x NVT) |
| volume | scaled to the mean of the last 1000 ps of each NPT run (`tools/study/package_from_run.py`): 83.57, 83.58, 83.64 nm³ | 78.49, 78.60, 78.61 nm³ |
| T | 298.15 K (the reference is at 25 °C) | 293.15 K (the D and κ runs and the 1 M references are at 20 °C) |
| runs | `emc_s1a`, `emc_s2a`, `emc_s3a`, `emc_s1b` (1 ns each) | `m1_s1a` … `m1_s3a`, `m1_s1b` … `m1_s3b` (1.5 ns each) |
| skip, segment | 50 ps, 250 ps | 100 ps, 500 ps |

Common: NVT, velocity Verlet at 1 fs (ADR 0017), Nosé–Hoover chain τ = 1 ps, chain 3, Maxwell–Boltzmann start (seed per
run), centre-of-mass motion removed every 100 steps, PME 10⁻⁵, cutoff 1.4 nm, LJ tail; HIP, mixed precision; thermo with
the tensor every 4 steps, a frame every 10 ps. Packages are in `packages/` (not in git, made 2026-11-28 by agent viscosity).

**Cost:** the tensor of the 1 M box costs about twelve energy evaluations (design §5). Expected 2–4 ms per fs, i.e.
1–2 GPU hours per ns; about 13 ns in all, 13–26 GPU hours. Each job stops gracefully after 115 min and the same run is
submitted again until it is complete. The jobs wait behind the NaCl job (`--after j20261127-103254-9aef`).

## 3a. Amendment 2026-11-29, before any run (agent viscosity, under the author's delegation)

The GPU validation job `j20261128-195319-5487` and V-3's ADR 0020 changed the protocol above. No run of this study
had started. Where this section and §3 differ, this section holds.

- **Sampling every 2 fs, not 4.** Validity condition 2 failed at 4 fs.
  - In the every-step runs the running integral subsampled to 4 fs differs from the 1 fs one by at most 1.30 % (EMC)
    and 1.39 % (1 M) over lags 0.5–2 ps. At 2 fs it is 0.23 % and 0.26 %, at 3 fs 0.68 % and 0.68 %
    (`ucmd-engine-visc/validation/v1-pressure-tensor/out/gpu_report.json`, part B).
  - At 2 ps lag the 4 fs value is within 0.06 % (EMC) and 0.23 % (1 M) of the 1 fs value, so the end value may well be
    insensitive. The rule fixed beforehand looks at every lag, and it is applied as written.
- **Temperature: ADR 0020's transport protocol.** V-3 found the slow modes 3.6 K (1 M) and 4.0 K (EMC) above an
  on-step Nosé–Hoover target at 1 fs, whatever τ is.
  - The target is therefore T₀ − (2/3)·ΔT_half, taken from V-3's `prediction.json` by `run.sh`: 289.554 K for the 1 M
    box (T₀ = 293.15 K) and 294.121 K for EMC (T₀ = 298.15 K).
  - The analysis uses T₀.
  - Velocities are stored every 1 ps. The molecule-centre temperature T_com must lie within 2 SE or 0.5 K of T₀
    (validity condition 4). `analyze.py` reproduces V-3's arm `nhc-shift`: 293.65 ± 0.49 K.
  - τ stays 1 ps: V-3 measured no dependence on τ (−0.23 ± 0.16 K over 0.025–1 ps), and the water validation uses
    1 ps.
- **Volume:** the packages are the ends of SC-1's 0.5 fs NPT runs, scaled to the mean volume of their last 1000 ps
  (`packages/*_0p5.ucsys`): 1 M 78.31, 78.39, 78.31 nm³; EMC 83.34, 83.29, 83.35 nm³.
  - These are about 0.3 % smaller than the 1 fs volumes of §3 (1 M and EMC).
  - That is close to the Δt → 0 density, which ADR 0020 asks of the transport runs. V-3's BAOAB density of the 1 M
    box is 0.1 % higher still.
  - The packages of §3 (`m1_s1` …, `emc_s1` …) are not used.
- **Length and segments, from the measured cost.**
  - A tensor costs 9–10 ms on HIP in mixed precision. A tensor row of the 1 M box cost 21 ms in the every-step run,
    3 ms of it the identity tracker, now skipped on tensor rows (ucmd-engine 5c38cb2).
  - Expected about 9 ms per fs at 2 fs sampling, i.e. 2.6 GPU hours per ns.
  - Runs: EMC `emc_s1a`, `emc_s2a`, `emc_s3a`, 0.6 ns each, segments of 125 ps. 1 M: the six runs of §3, 1.0 ns
    each, segments of 450 ps. About 20 GPU hours.
- **Validity condition 1** is met for single points: on HIP in double precision, bridge minus engine is 0.62 bar
  (water), 0.33 (1 M) and 0.38 (EMC).
- **The water Green–Kubo part runs again in double precision.** In mixed precision the bridge refused the SPC/Fw
  package at its model-identity check: energy 30293.716 against 30293.684 kJ/mol, 1.1·10⁻⁶ relative against the
  tolerance 10⁻⁶, which is unchanged.
  - Jobs `j20261129-084427-030b` and `j20261129-084441-0a22`.
  - The study jobs wait for the second. It fails if the water criterion fails.
- **Mixed precision for the study runs, as planned.** If a run fails the identity check, it is reported, not rerun with
  a looser tolerance.
- **State relative to V-2** (reading R4 and the Yeh–Hummer correction): V-2's 1x runs hold the on-step temperature at
  293.15 K at the 1 fs NPT volume, so its slow modes are about 3.6 K warmer and its volume about 0.3 % larger.
  - `analyze.py` reports the Arrhenius factor that Lehnert's E_a (16.13 kJ/mol at 1.0 m) gives for 3.6 K. It is
    stated next to the comparison, not applied.
  - The Yeh–Hummer ΔD of V-2's and T2's D uses this η, with that difference stated.

## 4. Analysis (`analyze.py`, tests in `test_analyze.py`)

- Per run, after the skip, consecutive segments; per segment the running Green–Kubo integral of the five traceless
  components (xy, xz, yz, (xx−yy)/2, (yy−zz)/2) up to 40 % of the segment, without centring (their mean is zero; the test
  shows that centring a segment biases η low).
- **Plateau rule, the time-decomposition method** (Zhang, Otani, Maginn, J. Chem. Theory Comput. 11, 3537 (2015)):
  η̄(t) and σ(t) over segments; t_cut where σ(t) first exceeds 0.4 η̄(t); fit of η̄(t) on [0.5 ps, t_cut] with weights
  t^(−b) (σ ≈ A t^b) by two exponentials whose times lie within the window; η = c₁ + c₂.
- **Error:** bootstrap over segments (300 resamples). Model-free check: η̄(t_cut/2) ± its standard error.
- Test of the analysis: a Maxwell fluid (Ornstein–Uhlenbeck stress, η = 3 mPa s, τ = 1 ps) is recovered as 3.02 ± 0.23
  from 20 segments of 100 ps.
- **Runs that fail condition 4 (added 2026-12-22, #119):** `analyse_system` leaves out a run whose T_com check fails, or
  that cannot be checked (no trajectory, no velocities), lists it in `excluded_runs` and names it on stderr. Until then it
  only recorded the check, and a failed run still entered the average. A study whose README only reports the check opts
  in with `t_com_report_only=True`. This study's nine runs all pass, so its result (§6) is unchanged.

    ucmd-analysis/.venv/bin/python studies/2026-11-28_v1-viscosity-gk/analyze.py --out result.json \
        [--transport transport.json]

## 5. Criterion and readings (fixed now)

**References** (ledger `docs/research/summary/literature.json`; test quantities):

| system | value | ledger id |
|---|---|---|
| pure EMC, 25 °C | 0.65 cP | `logan2018a21_eta_ec_emc_3_7`, `hou2021_quoted_solvent_viscosities` |
| LiPF₆ EC:EMC 3:7 w:w, 1.0 mol/kg, 20 °C | 3.05 cP (Table III; checked against the paper 2026-12-08) | `logan2018a21_eta_ec_emc_3_7` |
| the same, Lehnert's Arrhenius fit of Logan | 3.30 cP | `lehnert2025_table_s8_eta_fit_logan` |
| EC:DMC:EMC + VC, 1 M, 20 °C (band only) | 3.16 mPa s | `gruber2026_si1_eta_rho_ec_dmc_emc_vc` |

**T4 verdict** (rule of `trials/T4-slow-ions.md`, margin 25 % approved 2026-11-27), applied to the central values against
0.65 and 3.05: both > 1.25 × reference → cause (a), M2; both within → cause (b), M3; EMC within and the 1 M box above →
cause (b), M3 first. If the ±2σ interval of a value contains its 1.25 × reference line, the verdict is reported as
"undecided at 2σ" together with the central-value reading.

**Bands stated with the result, not applied to it:**
- time step: SC-1 found D 6–13 % lower at 0.5 fs than at 1 fs; η at 1 fs is expected low by a similar amount (T4
  amendment);
- the references scatter 15–25 % between laboratories (literature note 2026-11-28); Logan's 1.0 mol/kg is about 1.04 M.

**Yeh–Hummer (M1):** ΔD = ξ k_B T/(6π η L) with L = V^(1/3) of these NVT boxes, the same for every species. The corrected
D(Li⁺), D(PF₆⁻), κ_NE and κ/κ_NE use the transport of V-2's 1x NVT runs (`2026-11-28_box-size-1M-nvt1x`, the same
packages and temperature) when they are analysed, and, for comparison with Jo's table, the T2 values of the summary of
26 November. V-2's slope of D against 1/L is the independent check of η.

## 6. Result

Analysed 2026-12-04 by queue job `j20261204-195505-661c` (CPU), from the workspace root:

    env HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-11-28_v1-viscosity-gk/analyze.py \
        --out studies/2026-11-28_v1-viscosity-gk/result/viscosity.json

Every number below is a field of [`result/viscosity.json`](result/viscosity.json) (rounded), or plain arithmetic on its
fields where the row says so. The raw run output stays local.

| | EMC, 25 °C | M1, 1 M, 20 °C |
|---|---|---|
| runs, time analysed | 3 (`emc_s1a` … `emc_s3a`), 1500 ps | 6 (`m1_s1a` … `m1_s3b`), 5400 ps |
| segments | 12 | 12 |
| **η (fit, c₁ + c₂)** ± bootstrap SD | **1.80 ± 0.13 mPa s** | **12.8 ± 1.7 mPa s** |
| fit c₁, c₂ (mPa s) | 0.36, 1.44 | 0.96, 11.84 |
| fit τ₁, τ₂ (ps) | 0.23, 3.77 | 0.85, 31.2 |
| t_cut (ps); weight exponent b | 47.9; 0.66 | 84.2; 0.96 |
| model-free check η̄(t_cut/2) ± SE, at lag | 1.71 ± 0.18 mPa s, 24.0 ps | 9.49 ± 0.72 mPa s, 42.1 ps |
| reported as a lower bound | no | no |
| reference (§5) | 0.65 cP, Logan 2018 | 3.05 cP, Logan 2018 (1.0 mol/kg) |
| ratio to reference | 2.77 | 4.20 |
| ±2 SD interval (arithmetic: η ± 2 SD) against 1.25 × reference | 1.53–2.06 against 0.81 | 9.35–16.26 against 3.81 |
| box edge L (nm) | 4.368 | 4.279 |
| Yeh–Hummer ΔD = ξ k_B T/(6π η L) | 7.9 × 10⁻¹¹ m²/s | 1.11 × 10⁻¹¹ m²/s |
| T_com per run (K), all `ok` | 298.17, 297.90, 298.07 | 293.08, 293.21, 293.30, 293.11, 293.51, 293.45 |

**T4 verdict** (field `t4_verdict`): *rule 1: both more than 25 % above experiment → cause (a), the solvent is too
viscous; next M2.* Neither ±2 SD interval contains its 1.25 × reference line, so the verdict is not "undecided at 2σ".

**Validity conditions of §2 (and the fourth one added in §3a):**

| # | condition | state |
|---|---|---|
| 1 | bridge tensor = CPU engine within 1 bar per component; GPU Green–Kubo η of SPC/Fw agrees with Wu 2006 and our CPU value | **held.** Single points in HIP double: 0.62 bar (water), 0.33 (1 M), 0.38 (EMC). Water Green–Kubo in HIP double: η = 0.661 ± 0.067 mPa s, `pass_wu` and `pass_cpu` true (queue log `j20261129-084441-0a22`). The raw output of the water run was lost on 2026-12-04, so the pass cannot be re-checked from data; the judgement is in `ucmd-engine/validation/v1-pressure-tensor/REPORT.md` §5. |
| 2 | 4 fs subsampling within 1 % of 1 fs at every lag ≥ 0.5 ps | **not held at 4 fs** (1.30 % EMC, 1.39 % 1 M). As the rule required, the runs sampled every 2 fs instead (0.23 % and 0.26 %; §3a, decided before any run). |
| 3 | τ₂ below t_cut | **held.** EMC 3.77 < 47.9 ps; 1 M 31.2 < 84.2 ps; `lower_bound` false for both. |
| 4 (§3a) | T_com of each run within 2 SE or 0.5 K of T₀ | **held** for all nine runs (`T_com[*].ok`; largest offset 0.36 K, `m1_s2b`). |

**Bands stated with the result (§5), not applied:** at 1 fs η is expected to be low by about the 6–13 % SC-1 found for D
against 0.5 fs; the references scatter 15–25 % between laboratories. At V-2's slow-mode temperature (3.6 K warmer,
`m1.v2_state`), η would be about 0.92 × this value; V-2's 0.3 % larger volume is not included in that factor.

**Not done:** the analysis ran without `--transport`, so the Yeh–Hummer-corrected D(Li⁺), D(PF₆⁻), κ_NE and κ/κ_NE of
§5 are not in `viscosity.json`. Only ΔD is.

**Reading** (as in `docs/decisions/delegated-2026-12-04.md`, "Reading today"; nothing beyond it). The model's solvent is
too viscous: pure EMC by ×2.8 and the 1 M electrolyte by ×4.2, both well outside the 25 % margin. So T4 rule 1 applies,
and the next step is M2 (SC-7, the EMC refit), then V-1 again on the refit solvent. For the 1 M box the fitted η (12.8)
lies above the model-free plateau check (9.5 ± 0.7); the decision file reports both. The decision file turns ΔD of the
1 M box into κ_NE about +17 %, against V-2's fitted +6 %. V-2's own slope does not resolve η (see
[../2026-11-28_box-size-1M/README.md](../2026-11-28_box-size-1M/README.md), Result). η is a test quantity: no parameter
was chosen from it.
