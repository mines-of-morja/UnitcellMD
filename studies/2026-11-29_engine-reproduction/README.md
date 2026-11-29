# 2026-11-29 — Does the current engine reproduce the GPU runs of the 26 November summary?

- **Label:** confirmatory (a regression check). Plan, criteria, `run.sh` and `compare.py` are committed before
  the first run.
- **Asked by** the author, 2026-11-29: "rerun a lot of the results from summary_261126 to see how our current
  engine changed". This is step 1 of the plan agreed that day. Step 2 (full reruns of the results made
  with older bridges: T2, solvent densities, EC test, Wu water, transport pilot) is a separate study.
- **Question:** the runs of the scan, SC-1, SC-4, the 3 M map and the 1 fs water reference (about 140 ns) used
  engine binary 2ea7e82 with the bridge at c2cc427 (worktree `ucmd-engine-scan`). Engine `main` (dea7ebd)
  has since changed the bridge: velocities and forces in trajectories (2a4cc49), the opt-in molecular
  pressure column (f291a40), and a rebuilt LJ force with per-pair overrides (merge of `s012-pair-overrides`).
  Do the GPU dynamics still give the same trajectory?

## Design

Three original runs, the first 20 ps each (20 000 steps, thermo every 100 steps, 201 rows), with the
original package, `run.toml` and seed:

| Case | Original run | Precision |
|---|---|---|
| `m1_1M` | `2026-11-24_parameter-sensitivity-1M/runs/base_s1/T20C` (7036 atoms, NPT, 1 fs) | HIP mixed |
| `emc` | `2026-11-25_timestep-emc-1fs/runs/emc_500_s1/T25C` (pure EMC, NPT, 1 fs) | HIP mixed |
| `water` | `2026-11-25_water-npt-gpu/runs/spcfw_512_s1/T25.01C` (SPC/Fw, NPT, 1 fs) | HIP double |

Two arms per case, run now:

- **old:** engine copy `~/.cache/ucmd-scan/ucmd` (2ea7e82) and the bridge of `ucmd-engine-scan` (c2cc427),
  profiles `machine-gpu-{mixed,double}-scan.toml`: the original code.
- **new:** engine copy `~/.cache/ucmd-rerun/ucmd` (36b2837; its Rust code equals main dea7ebd) and the bridge
  of worktree `ucmd-engine-rerun` (detached at dea7ebd), profiles `machine-gpu-{mixed,double}-rerun.toml`.

Compared columns: step, time, potential, kinetic, total and conserved energy, temperature, volume, as the
text the engine wrote. The pressure column is not compared (its estimator changed on purpose in c2cc427 and
is not part of the dynamics); it is reported.

## Criteria (fixed before the runs)

1. **Determinism:** the old arm equals the original in every compared column of all 201 rows, as text.
2. **Unchanged dynamics:** the new arm equals the original in the same way.

Reading:

- 1 and 2 hold for all three cases: the GPU dynamics did not change, and the results of bridge c2cc427
  stand without a rerun.
- 1 holds and 2 fails for a case: the dynamics changed. Reported: the first differing row and the relative
  difference of the potential energy at step 0. Then the three scan baselines (`base_s1..3`, 3 × 5 ns) are
  rerun in full on the new arm and judged against the originals by the seed noise of the scan (κ_NE: SD of
  ln 0.107 per run; density: the baselines' spread), in a study of their own with its criterion first.
- 1 fails: the GPU is not deterministic, so text equality cannot decide. Reported: the largest relative
  difference per column over the 201 rows for both arms; the same full rerun as above follows.

No row, tolerance or case is changed after looking.

## Running it

Two queue jobs (CLAUDE.md, "Compute jobs"), each about 10 minutes of GPU:

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as <session> -- \
        bash studies/2026-11-29_engine-reproduction/run.sh mixed
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double --as <session> -- \
        bash studies/2026-11-29_engine-reproduction/run.sh double

`run.sh` skips finished runs, so it may be started again. Then
`python3 studies/2026-11-29_engine-reproduction/compare.py` (standard library; writes `result.json`).

## Result (2026-11-29, queue jobs j20261129-083507-ae7b and -9e2f, 09:10–09:15 UTC)

**Both criteria hold for all three cases: the dynamics did not change.** `compare.py`, `result.json`.

| Case | old arm against the original | new arm against the original |
|---|---|---|
| `m1_1M` (HIP mixed) | identical, 201 rows | identical, 201 rows |
| `emc` (HIP mixed) | identical | identical |
| `water` (HIP double) | identical | identical |

- The GPU runs are deterministic, and engine `main` (dea7ebd) with its bridge reproduces the 20 ps of the
  originals to the last printed digit, the pressure column included (largest difference 1e-8 bar, one rounding
  step of the last digit).
- So the rebuilt LJ force of the pair-override merge and the other bridge changes since c2cc427 do not change
  these trajectories. The results made on bridge c2cc427 stand without a rerun: the scan, SC-1, SC-4, the
  3 M map and the 1 fs water reference.
- Each arm used the bridge it was meant to (wrapper paths and versions in `runs/*/*/run.log`).
- Limit of the check: 20 ps of three systems without pair overrides or constraints. Packages that use those
  features are not covered.
- Step 2 (`studies/2026-11-29_engine-rerun`) is queued next, as planned.
