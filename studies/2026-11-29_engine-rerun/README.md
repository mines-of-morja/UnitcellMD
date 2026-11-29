# 2026-11-29 — Rerun of the older GPU results of the 26 November summary on the current engine

- **Label:** confirmatory (a regression check). Plan, criteria, `run.sh` and `compare.py` are committed before
  the first run.
- **Asked by** the author, 2026-11-29 (step 2 of the plan of that day; step 1 is
  `studies/2026-11-29_engine-reproduction`).
- **Question:** these results ran on bridges older than c2cc427, with fixes made since: identity tracking
  (labels of identical molecules), the LJ tail count of the bridge (afbc3b2), the pressure probe that no longer
  steps the integrating context (c2cc427), and for the oldest ones OpenCL instead of HIP. Run again with
  identical packages, settings and seeds on engine `main` (dea7ebd), do they give the same numbers within
  their noise?

## Runs

All on the new arm of step 1: engine copy `~/.cache/ucmd-rerun/ucmd` (36b2837, Rust code equal to dea7ebd)
and the bridge of worktree `ucmd-engine-rerun` (dea7ebd), HIP. Each run uses the original `run.toml`
unchanged except for the path of the package (the original package, relative to the new run folder).

| Set | Original study | Runs | Length | Precision (original) |
|---|---|---|---|---|
| `t2` | `2026-11-21_trial-t2-ec-model-1M` | M0 and M1, seeds 1–3 | 6 × 5 ns NPT | mixed (HIP mixed, bridge of `ucmd-engine-identity`) |
| `pilot` | `2026-11-19_transport-pilot` | M0, 1 M | 20 ns NVT | mixed (OpenCL mixed) |
| `solvents` | `2026-11-17_solvent-densities-tail-on` | DMC, EC, EMC, MP, PC at 25 and 40 °C | 10 × 0.5 ns NPT | mixed (OpenCL mixed) |
| `ec` | `2026-11-20_ec-opls-test` | EC LigParGen and OPLS-AA, 39 °C | 2 × 2 ns NPT | mixed (HIP mixed) |
| `npt1M` | `2026-11-17_electrolyte-npt-gpu` | M0, 1 M | 3 ns NPT | mixed (OpenCL mixed) |
| `wu` | `2026-11-20_water-spcfw-wu` | SPC/Fw, 512 molecules | 6.5 ns NPT | double (HIP double) |

About 69 ns, roughly a day of GPU time, queued behind the author's V tasks.

## Quantities (original and rerun analysed now by the same script)

- **Every run:** mean potential energy per atom and, for NPT runs, the density (mass of the package over the
  thermo volume), after a skip; error from 5 blocks.
- **`t2`:** per run also EC carbonyl O within 0.28 nm of Li⁺, κ_NE and D(Li⁺) (`ucmd-analyze shell`,
  `transport`, formal charges); skip 1 ns, as in T2.
- **`pilot`:** κ (Onsager), κ_NE, D(Li⁺), D(PF₆⁻) (`ucmd-analyze transport`, 5 blocks, formal charges, skip 1 ns).
  The original is read from its repaired trajectory (`trajectory.repaired.h5`), as in the summary.
- **Skips:** t2 and pilot 1 ns, solvents 0.25 ns, ec 1 ns, npt1M 1.5 ns, wu 0.5 ns.

## Criteria (fixed before the runs)

- **One run against one run** (all sets except `t2`): the rerun **agrees** if
  |rerun − original| ≤ 2.776 · √(SE₁² + SE₂²) (95 %, t with 4 degrees of freedom, block errors).
- **`t2`, per model:** the mean of the three reruns against the mean of the three originals; s² is the variance
  between seeds pooled over both sets (4 degrees of freedom); **agrees** if |Δ| ≤ 2.776 · √(2 s²/3).
- **Multiplicity:** about 60 comparisons, so about three "differs" are expected by chance at 95 %. A single
  "differs" is reported and looked at, not taken as a change of the engine. The verdict "the engine changed a
  result" needs either |Δ| above twice the limit, or the same direction in several runs of one set.
- **Not judged:** pressure columns (their estimator changed on purpose), and the platform change OpenCL → HIP
  is not separated from the code changes for the three OpenCL sets.

No run, skip or limit is changed after looking.

## Running it

One queue job per set, behind everything queued, after step 1 has reported:

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as <session> -- \
        bash studies/2026-11-29_engine-rerun/run.sh t2        # and pilot, solvents, ec, npt1M
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double --as <session> -- \
        bash studies/2026-11-29_engine-rerun/run.sh wu

`run.sh` skips finished runs and continues a stopped one from its checkpoint, so a stopped or requeued job
loses little. Then `HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-11-29_engine-rerun/compare.py`
(writes `result.json`).
