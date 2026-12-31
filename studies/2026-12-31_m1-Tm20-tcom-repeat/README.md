# 2026-12-31 Is M1's liquid at −20 °C at its temperature? The failed T_com check, three more times

**Status: done, outcome A (target confirmed); see "Result".** Written by Claude, for the author to check. Asked for in "Open", item 1, of
[the 100 ns run](../2026-12-16_gruber-vc-nvt-Tm20-long/README.md). The readings below were committed before the first run started.

**Question.** ADR 0020 asks that the molecule centres of a transport run sit at T₀ within 2 SE or 0.5 K. The 100 ns run at −20 °C
failed its separate 1 ns check. Is that chance, or is the thermostat target wrong for this run?

| check at T₀ = 253.15 K | target T_set (K) | T_com (K) | deviation (K) | allowed (K) | |
|---|---|---|---|---|---|
| 100 ns run, separate 1 ns (job `ecbc`, 2026-12-23) | 250.134 | 252.33 ± 0.32 | −0.82 | 0.65 | **fails** |
| 20 ns run of 12-13, separate 1 ns | 250.134 | 253.29 ± 0.24 | +0.14 | 0.50 | passes |
| M1 control A1, three NVT runs (smaller box) | 250.171 | 253.17, 253.18, 253.10 (each ± 0.08) | −0.05 to +0.03 | 0.50 | pass |

The control's box has its own target, 0.04 K higher. It says that the target formula works for M1 at −20 °C. It does not test this package.

## Protocol

Three runs of 1 ns, seeds **20261401, 20261402, 20261403** (number and seeds fixed now). Everything else is the failed check again:

| | first check (job `ecbc`) | the repeats |
|---|---|---|
| `run.toml` | `run_first_check.toml` (its copy) | the same file, only `seed` differs; `run.sh` checks that |
| package | `gruber_vc_Tm20_long.ucsys`, start of the 100 ns run | a copy with the same checksums |
| velocities | new, Maxwell–Boltzmann at T_set | the same, other seed |
| engine `ucmd` | `d4aefdc` | **the same binary**, saved before the main checkout was rebuilt on 2026-12-30 |
| bridge (does the dynamics) | main checkout at `a91ed6b` | a detached worktree at `a91ed6b` |
| image | `ucmd-openmm:gfx906-hip`, ID `b03b4b35…` | the same ID; `run.sh` refuses another one |
| T_com | `tcom_check.py`, 100 ps skipped, 1801 frames, 10 blocks | the same script and settings |

- **No change of build.** On the first check's stored reference positions the saved binary gives the stored energy and forces bit for bit (checked
  2026-12-31). `d4aefdc` and `a91ed6b` differ only in two validation reports. One thing cannot be checked afterwards: whether the main
  checkout had uncommitted bridge changes on 2026-12-23. Nothing recorded says so.
- **The queue's own build of `gpu-hip-mixed` is not used.** Its bridge (`c2cc427`) writes no velocities (#117), so there would be no T_com. The job
  sets its own machine profile, as the first check did. The tag only reserves the GPU.
- **The host kernel** may differ from the first check's (7.3.4). Each trajectory records it.

## Reading (fixed 2026-12-31, before the first run)

**The rule is ADR 0020's own:** |T_com − T₀| ≤ max(2 SE, 0.5 K). It is applied to the **mean of the three new runs**. The failed check is
not in that mean, because it is the reason for the repeats.

- **SE of the mean:** √(SE₁² + SE₂² + SE₃²)/3 from the block errors, the errors ADR 0020 uses. At about 0.3 K per run this is
  below 0.2 K, so the 0.5 K decides. The error from the scatter of the three runs is reported next to it. If it would
  change the verdict, the result says so.
- **Also reported, without a verdict:** each run by itself, and the mean of all four.
- **No verdict before all three runs are complete.** A run that breaks is repeated with the same seed. No fourth seed is added afterwards.

| outcome | what it means for the target | what it means for the 100 ns run |
|---|---|---|
| **A.** The mean passes | The target stays. The failure counts as scatter of a 1 ns check. No new calibration. | Its limits are limits at −20 °C. The failed check stays on record next to this result, and the estimate "D at T₀ would be 5–6 % higher" is dropped. |
| **B.** It fails, too cold | The target is too low for this package. ADR 0020 then asks to calibrate the shift on the measured T_com. This study gives the measured offset; the new target is the author's decision. | It stays flagged. Its limits belong to the measured temperature, not to −20 °C. The 20 ns run has the same target, so its passed check must be read again too. |
| **C.** It fails, too warm | The first check and the repeats disagree in sign. Neither gives a calibration. The target is open. | It stays flagged, and the author decides about longer checks. |

**In every case the 100 ns result stays "upper limits".** That verdict comes from the slope of the MSD, not from T_com. No run is started or
repeated because of this study without the author.

**What the test can and cannot see (estimate).** If the liquid really sat 0.82 K too cold, the mean of three would fail with about 95 %
probability at the block errors (about 80 % if the true scatter is twice that, as ADR 0020 saw in its arms). An offset below
0.5 K passes: the rule allows it, and this test does not exclude it.

## Running

From the UnitcellMD root, one queue job per seed (tag `gpu-hip-mixed`, priority 0, about 20 min of GPU each). `CHECKOUT` is the worktree of this branch:

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as claude-confirm \
        --title "T_com check M1 -20 C, repeat SEED (about 20 min)" -- bash CHECKOUT/studies/2026-12-31_m1-Tm20-tcom-repeat/run.sh SEED

Data: `~/ucmd-runs/2026-12-31_m1-Tm20-tcom-repeat` (about 0.6 GB per run). When all three are done:

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python CHECKOUT/studies/2026-12-31_m1-Tm20-tcom-repeat/evaluate.py

It checks that each trajectory records the first check's engine, package, image and start positions, applies the rule, and writes
`result/result.json`. Tests: `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-31_m1-Tm20-tcom-repeat`.

## Result (2026-12-31)

**Outcome A: the target stays.** The mean of the three new runs is **253.153 ± 0.144 K**, 0.003 K from T₀ (allowed: 0.5 K). The scatter of the runs gives the same
error (0.137 K). All numbers: `result/result.json`.

| run | T_com (K) | deviation (K) | allowed (K) | |
|---|---|---|---|---|
| seed 20261401 | 253.38 ± 0.27 | +0.23 | 0.53 | passes |
| seed 20261402 | 253.18 ± 0.25 | +0.03 | 0.50 | passes |
| seed 20261403 | 252.90 ± 0.23 | −0.25 | 0.50 | passes |
| mean of all four, with the failed check (no verdict) | 252.95 ± 0.13 | −0.20 | 0.50 | |

- The failed check (−0.82 K) counts as scatter of a 1 ns check. Its limits for the 100 ns run are limits at −20 °C, and the estimate "D at T₀ would be 5–6 % higher" is
  dropped, as the reading above says. They stay upper limits.
- **One change to `evaluate.py` after the runs.** It first refused all three, because `reference_energy_kjmol` differed from the first check's. That value cannot agree:
  the engine takes it at positions displaced at random with the run's own seed (`STREAM_CONFORMANCE` in `ucmd-cli`). It now compares the first stored positions instead, a
  stricter proof of the same start; all four runs agree bit for bit. The rule, the seeds and the data are unchanged.
