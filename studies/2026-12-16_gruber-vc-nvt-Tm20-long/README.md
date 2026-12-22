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
