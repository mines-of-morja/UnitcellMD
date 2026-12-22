# 2026-12-16 Gruber electrolyte, long run at −20 °C (M1, NVT)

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
