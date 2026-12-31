# 2026-12-16 Gruber electrolyte, long run at −20 °C (M1, NVT)

**Status: done.** The run ended on 2026-12-23. By the criterion below D and κ_NE at −20 °C are upper limits, and the
T_com check fails. Numbers and reading: "Result", at the end.

**Question.** Does the model reach normal diffusion at −20 °C? In the 20 ns run the slope β = d ln MSD / d ln t of Li⁺ is
0.65 in the fit window and 0.76 at 2–6 ns, so its D and κ_NE are upper limits.

**System and protocol.** Start: the end of the 20 ns run at −20 °C of `../2026-12-13_gruber-vc-nvt-Tscan-M1`, whose ion
pairing had stopped drifting in its second half. 100 ns NVT with the same protocol and T_set, new velocities; a frame
every 10 ps.

**Analysis and criterion (fixed now).** MSD and β of Li⁺ and PF₆⁻ with T₀ = 253.15 K. D and κ_NE at −20 °C count as
values, not limits, only if β ≥ 0.95 for both ions over a fit window of at least a factor 3 in lag, with lags up to
30 ns at most. Otherwise the lower D is reported as a tighter upper limit. Whether 100 ns is enough is not known in
advance: the 0 °C run, where Li⁺ is about five times faster, reaches β ≈ 0.91 at 2–6 ns.

**Running the analysis** (added 2026-12-22, before the run finished; the criterion above is unchanged).
`analyze.sh` checks that the run is complete (status done with exit 0, last frame at the last step), then writes into
`result/` next to the runs: `msd_beta.json` from `analyze_msd.py` (the criterion as stated above; the docstring says
how each phrase is applied, and the run's two halves are reported as a consistency check), and the transport set of
the 20 ns runs of `../2026-12-13_gruber-vc-nvt-Tscan-M1/analyze_nvt.sh` with the same settings (transport with formal
and scaled charges, Stefan–Maxwell with six species and with the solvent merged, structure). Those count as values or
limits by the verdict in `msd_beta.json`. T_com is not part of it: the trajectory has no velocities (#117).
Tests: `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-16_gruber-vc-nvt-Tm20-long`.

**No velocities in the trajectory (#117).** The run (job `j20261216-095230-81c0`) asks for `velocities = true`, but the queue's
`gpu-hip-mixed` bridge (`ucmd-engine-scan`, `c2cc427`) ignores the key: the trajectory has no velocity group (checked at 35 of
100 ns, 2026-12-22; the run was at 52.4 ns later that day). The question above needs positions only. Velocities serve the T_com check of ADR 0020 (T₀ within 2 SE or
0.5 K). Options for the user (not decided; written down 2026-12-22 by Claude Opus 5.5, `claude-opus-5-5`):

| | what | GPU cost | what is lost or gained |
|---|---|---|---|
| A | let the run finish on its build, then a separate 1 ns NVT of the same package at T_set with velocities every 0.5 ps on a build that writes them (job `ecbc`, queued after `81c0`, result `result/tcom.json`) | about 0.5 h | nothing lost; T_com comes from a separate segment at the same state point, as for every M1 transport run so far |
| B | cancel, restart the 100 ns on a build that writes velocities (a new tag or the moved `gpu-hip-mixed`) | 100 ns = 43–71 h instead of the remaining 21–34 h (at 52.4 ns), so 23–37 h more; the 52 ns already run are not part of the 100 ns | T_com from the production trajectory itself (one frame every 10 ps) |

- Throughput: 1.40–2.32 ns per hour of running (34–56 ns/day) between three resumes up to 35.2 ns; 47.6 ns were left at
  52.4 ns.
- For A: ADR 0020 found T_com set by the thermostat's definition and ΔT_half, not by the coupling. The 20 ns run of
  `../2026-12-13_gruber-vc-nvt-Tscan-M1` at the same T_set, whose end is this run's package, passed: T_com 253.29 ± 0.24 K
  from a separate 1 ns run (`result/tcom_Tm20.json` there). This run's on-step temperature over 17.6–35.2 ns (250.14 K)
  equals that run's (250.16 K).
- The queue's `gpu-hip-mixed` must not move to a velocity-writing build while this run is unfinished: such a bridge
  refuses to continue a trajectory without the velocity series (`tools/queue/docs/agents.md`, #117).

**State on 2026-12-22, 11:25 UTC (queue audit of #117):** 59.4 of 100 ns at 2.4 ns per hour since the last resume, so
the run ends on 2026-12-23: after about 17 h without a pause, about 29 h at the slowest rate so far. Then two jobs start
without anybody: `ecbc` (option A's T_com run, on the GPU after `a50c`, about 10 min, and C0 arm L `eb2b`, 2 × 20 ns,
several hours, which were queued before it) and `07cf` (`analyze.sh`, CPU). By 2026-12-27, option A will have run and
`result/tcom.json` will exist. B no longer saves the remaining hours: it is a second 100 ns run (43–71 h of GPU) on a
build that writes velocities, with its own machine profile or after `gpu-hip-mixed` has moved. B before `81c0` ends:
cancel `81c0`. A cancelled job releases nothing, so `ecbc` and `07cf` would then wait for good: cancel them and submit
them again after the new run.

## Result (2026-12-31; written by Claude, for the author to check)

The run is complete: 100 ns, exit 0, 10,001 evenly spaced frames. `analyze.sh` ran on 2026-12-23 (job
`j20261222-083301-07cf`), the T_com run the same day (`j20261222-010311-ecbc`). Their outputs are in `result/`.

**1. The criterion: upper limits, not values** (`result/msd_beta.json`). It asks for β ≥ 0.95 for both ions over a
factor 3 in lag, up to 30 ns.

| lag / ns | 1.1 | 3.7 | 7.4 | 9.4 | 11.9 | 15.1 | 19.1 | 24.1 |
|---|---|---|---|---|---|---|---|---|
| β Li⁺ | 0.68 | 0.79 | 0.82 | 0.85 | 0.85 | 0.87 | 0.91 | 0.97 |
| β PF₆⁻ | 0.72 | 0.84 | 0.91 | 0.97 | 0.99 | 1.01 | 1.03 | 1.04 |

- **Li⁺** reaches 0.95 only at the last lag below 30 ns. Over the last factor-3 window of the grid (7.4–24.1 ns) its β
  between the end points is 0.87.
- **PF₆⁻** is at or above 0.95 from 9.4 ns on. That is a factor 2.6 up to 24.1 ns, so it would not pass alone either.
- No window passes, in the whole run or in either half.
- **Answer to the question:** at −20 °C the model is not shown to reach normal diffusion within 100 ns. Li⁺ comes close
  at lags above 20 ns, where the statistics are poor (β of the two halves at 24.5 ns: 0.93 and 1.02).

**2. The limits.** D is the slope of the MSD over 10–30 ns, at T₀ = 253.15 K, as fixed in `analyze_msd.py`.

| | 100 ns run | its two halves | 20 ns run of 12-13 | tighter? |
|---|---|---|---|---|
| D(Li⁺) / 10⁻¹² m²/s | ≤ 3.4 | 2.9, 3.6 | 4.0 | yes |
| D(PF₆⁻) / 10⁻¹² m²/s | ≤ 6.6 | 5.8, 7.1 | 6.2 | **no** |
| κ_NE, formal charges / mS/cm | ≤ 0.477 | 0.41, 0.51 | 0.483 ± 0.023 | by 1 %, inside the error |

- The README's rule reports "the lower D" as a tighter limit. That holds for Li⁺ only. For PF₆⁻ the new number is not
  lower, so this run gives no tighter limit.
- The 20 ns numbers come from another estimator (`ucmd-analyze transport`: five blocks, lags of 0.4–2 ns). The same
  estimator on this run (lags of 2–10 ns) gives D(Li⁺) = 3.70 ± 0.20, D(PF₆⁻) = 6.22 ± 0.55 and κ_NE = 0.470 ± 0.034 mS/cm,
  against 4.01 ± 0.10, 6.18 ± 0.46 and 0.483 ± 0.023. PF₆⁻ is unchanged within the errors.
- **An assumption of the script does not hold for PF₆⁻.** `analyze_msd.py` says that the last window has the lowest D. For
  PF₆⁻ a check of 2026-12-31 gives 5.9 over 3.3–10 ns, below the 6.6 over 10–30 ns. For Li⁺ the lowest window tried
  (5–15 ns) gives the same 3.4. The reported limits stay those of the fixed window. The difference has the size of the
  scatter between the halves.

**3. T_com fails its check** (`result/tcom.json`, ADR 0020: within 2 SE or 0.5 K of T₀).

- T_com = 252.33 ± 0.32 K. That is 0.82 K below T₀; 0.65 K (2 SE) is allowed. **By ADR 0020 the run is flagged.**
- The thermostat did its job: the on-step temperature is 250.12 K for a target of 250.13 K, and 250.14 K in the second half
  of the 100 ns run.
- The same check on the 20 ns run, at the same T_set, passed with 253.29 ± 0.24 K. The two differ by 0.95 ± 0.40 K (2.4 SE).
  Each is one separate run of 1 ns. Which of them is off is not known, and nothing here averages them.
- **What it does to the limits (estimate, not applied):** a liquid 0.82 K too cold diffuses too slowly. With an apparent
  activation energy of 31–36 kJ/mol for D(Li⁺) (`docs/research/summary_261212/novelty.md`, N3) D at T₀ would be 5–6 % higher:
  about 3.6 for Li⁺, still below the old 4.0, and about 7.0 for PF₆⁻. So the numbers in the table are limits at the
  temperature the liquid had, not strictly at −20 °C.

**4. The transport set counts as limits too, by the rule under "Running the analysis".** Its fit window (2–10 ns) lies where β
of Li⁺ is about 0.8.

- **Collective transport** (`result/transport_*.txt`, five blocks): κ = 0.21 ± 0.08 mS/cm with formal charges (0.12 ± 0.05
  scaled), ionicity 0.41 ± 0.16, t₊ = 0.18 ± 0.15 against the solvent and 0.28 ± 0.13 in the centre-of-mass frame. The errors
  alone rule out a use as values.
- **Stefan–Maxwell: not valid as values, and no coefficient should be quoted.** An upper limit on D is not a limit on a
  friction coefficient, so the files do not give limits either.
  - Solvent as one species (`stefan_maxwell_Tm20_long.json`), 1/Đ in 10¹² s/m²: Li–PF₆ 6.7 ± 3.8, Li–solvent 0.68 ± 0.40,
    PF₆–solvent 0.00 ± 0.12. None is 2 SE from zero.
  - Six species (`stefan_maxwell6_Tm20_long.json`): Li–PF₆ comes out as −19.0 ± 6.5, with the opposite sign of the merged fit.
    The inversion obeys its constraint to 10⁻¹³, so this is probably noise in the coefficients L_ij, not an algebra error.

**5. Structure** (`result/structure_Tm20_long.json`, 996 frames). By the letter the same sentence covers this file, so it is not a
validated result either. A diffusion criterion says little about structure, though, so here is what the blocks show:

| per Li⁺ | 100 ns run | 20 ns run | difference / SE |
|---|---|---|---|
| free Li⁺ (no PF₆⁻ contact) | 0.906 ± 0.007 | 0.922 ± 0.009 | −1.4 |
| Li⁺ in 1:1 pairs | 0.089 ± 0.007 | 0.069 ± 0.008 | +1.9 |
| EC in the shell | 1.006 ± 0.012 | 1.099 ± 0.016 | **−4.6** |
| DMC | 2.096 ± 0.013 | 2.097 ± 0.016 | −0.1 |
| EMC | 1.533 ± 0.020 | 1.440 ± 0.025 | **+2.9** |

- Li⁺ stays mostly free; about 9 % sit in contact pairs. That agrees with the 20 ns run within 2 SE.
- **The shell had not settled in 20 ns.** EC lost 0.09 to EMC, far more than the block errors allow. So the block errors of the
  20 ns run are too small for the shell. Within the 100 ns run the blocks show no steady drift (EC 1.03, 0.98, 0.98, 1.00, 1.04).
- The cut-offs are found per run and differ a little (EC 0.3675 against 0.3475 nm). The larger cut-off would count more EC, not
  less, so it does not explain the loss.

**6. Open, for the author:**
1. **T_com:** repeat the 1 ns check with other seeds (about 20 min of GPU each) before anything is changed? ADR 0020 says that a
   failed check means calibrating T_set on the measured T_com; two checks that differ by 0.95 K do not give a number for that yet.
   *(2026-12-31: three repeats are queued, [study](../2026-12-31_m1-Tm20-tcom-repeat/README.md).)*
2. **A longer run?** For Li⁺ the criterion needs β ≥ 0.95 from 10 ns on, and the MSD of this run does not show that. More
   length would lower the noise. It is not known whether it would move the lag at which Li⁺ becomes diffusive.

Not checked here: the raw trajectories beyond the frame count and the MSD windows named above.
