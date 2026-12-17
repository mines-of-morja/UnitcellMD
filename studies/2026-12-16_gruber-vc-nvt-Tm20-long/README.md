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
