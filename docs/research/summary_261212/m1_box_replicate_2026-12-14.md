# M1 1x box replicate (3 new seeds) vs V-2 1x, 2026-12-14

Study: `studies/2026-12-08_m1-box-replicate` (replicate of `studies/2026-11-28_box-size-1M-nvt1x`, V-2 stage 2, 1x box).
Fixed-charge M1, 1 M LiPF6 in EC:EMC 3:7 (w:w), 20 °C, NVT at the NPT mean volume, 10 ns, 1 fs. Same start packages and
protocol; only the seed differs. Method: `studies/2026-11-28_box-size-1M/analyze.py` (unchanged), D = slope/6 of the
self-MSD of molecular centres of mass over lags 0.5–2.5 ns after skipping the first 0.5 ns.

## Per-run D (10⁻¹¹ m²/s; ± block SEM from 3 consecutive ~3.2 ns blocks, same lag window)

| run | Li⁺ | PF₆⁻ | EC | EMC |
|---|---|---|---|---|
| replicate s1 | 5.60 ± 0.98 | 9.24 ± 0.85 | 12.97 ± 0.10 | 9.67 ± 0.24 |
| replicate s2 | 4.48 ± 0.52 | 8.29 ± 0.78 | 13.71 ± 0.48 | 9.34 ± 0.40 |
| replicate s3 | 4.57 ± 0.49 | 7.64 ± 0.88 | 13.73 ± 0.71 | 9.76 ± 0.14 |
| V-2 1x s1 | 4.38 ± 0.85 | 8.68 ± 0.42 | 13.73 ± 0.83 | 8.77 ± 0.21 |
| V-2 1x s2 | 4.45 ± 0.17 | 8.51 ± 0.63 | 15.32 ± 0.51 | 9.05 ± 0.71 |
| V-2 1x s3 | 4.79 ± 0.08 | 8.36 ± 1.18 | 14.41 ± 0.91 | 9.32 ± 0.19 |

Group means over the three runs, ± SEM (SD/√3 across runs), and comparison (criterion fixed in the study README:
agreement if the difference is within 2 combined SE):

| species | replicate | V-2 1x | difference | combined SE | in SE | verdict |
|---|---|---|---|---|---|---|
| Li⁺ | 4.88 ± 0.36 | 4.54 ± 0.13 | +0.34 | 0.38 | 0.9 | agree |
| PF₆⁻ | 8.39 ± 0.46 | 8.52 ± 0.09 | −0.13 | 0.47 | 0.3 | agree |
| EC | 13.47 ± 0.25 | 14.49 ± 0.46 | −1.02 | 0.52 | 2.0 | agree (borderline) |
| EMC | 9.59 ± 0.13 | 9.05 ± 0.16 | +0.54 | 0.21 | 2.6 | **disagree** |

Run-to-run spread (SD/mean across the three runs): replicate Li⁺ 13 %, PF₆⁻ 10 %, EC 3 %, EMC 2 %;
V-2 1x Li⁺ 5 %, PF₆⁻ 2 %, EC 6 %, EMC 3 %. The replicate's Li⁺ spread comes from s1 (5.60); without s1 its mean is
4.53, equal to V-2's. This is an observation after the fact, not a change of the criterion, and not a reason to drop s1.

## Trajectory integrity

- All six `trajectory.h5` files: 2501 frames, t = 0 to 10000 ps, uniform 4 ps spacing (no duplicate or missing frames),
  no NaN in the final frame, and the full file reads without I/O error.
- The three replicate runs were stopped and continued from checkpoints (driver log); the frame record shows no seam.
- Replicate `thermo.tsv` files: readable, 20002 lines each.
- **Unreadable file (V-2 baseline):** `thermo.tsv` of all three V-2 1x runs
  (`studies/2026-11-28_box-size-1M-nvt1x/runs/m1_1x_s{1,2,3}/T20C/out/thermo.tsv`) returns an I/O error on a full read
  (EIO, same symptom as the ntfs data disk). The D analysis does not read thermo files, so the numbers above use the
  readable trajectories. The V-2 pressures and densities in its INDEX came from an earlier read and are not re-checked here.

## What the replicate can and cannot say

- Only one box size (1x, L ≈ 4.28 nm) is covered. It cannot test the box-size dependence that V-2 was set up to answer
  (D at infinite size, η from the Yeh–Hummer slope against 1/L, and κ against L; the 2x and 8x boxes are in other folders).
- The replicate tests seed reproducibility of the 1x box only. Li⁺ and PF₆⁻ rest on 3 runs each, so an SEM of this size
  is weak; the 3-block SEM is a crude estimate.
- EMC differs by 2.6 SE. With three runs per group this is a finding about run-to-run spread, not a settled offset.
- Ion diffusion is not fully linear in this window: β (d ln MSD/d ln t) is 0.85–0.92 for Li⁺ and 0.92–1.00 for PF₆⁻ in
  the replicate, so the Li⁺ and PF₆⁻ values depend on the lag window.
- Within-run drift (block halves, lags 0.25–1.25 ns) reaches −16 % to +23 % for Li⁺ in the replicate. Run length
  (10 ns) is therefore not obviously converged for the ions.
- No polarization: the model is fixed-charge OPLS-AA with the M1 EC model, as in V-2.
