# 2026-12-16 Gruber electrolyte, repeat transport runs at 0 and 45 °C (M1, NVT)

**Question.** How large is the run-to-run scatter at 0 and 45 °C? So far each temperature has one 20 ns run with block
errors, which probably understate the uncertainty. With these runs there are three independent runs per temperature.

**System and protocol.** Packages from the NPT runs of `../2026-12-16_gruber-vc-npt-T0T45-b` (`make_packages.sh`). 20 ns
NVT, the protocol and T_set of `../2026-12-13_gruber-vc-nvt-Tscan-M1`, unchanged; new seeds. ΔT_half is not measured again.
Four runs, each package at its own temperature only (`temperatures.json`).

**Analysis.** As `analyze_nvt.sh` of the earlier study, with T₀ (273.15, 318.15 K), never T_set. Report mean ± SE over
three runs for D, κ, κ_NE and t₊, and the activation energies over 0 to 45 °C. Use all runs, whatever they show.
The production trajectories hold no velocities (the queue's `gpu-hip-mixed` bridge ignores `velocities = true`, #117;
`tools/queue/docs/agents.md`), so T_com is not checked for these runs.
