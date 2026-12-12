# C0 (POL-D4) arm L: neat EMC and DMC at OPLS&Pol's printed density, OPLS&Pol (R0) (planned 2026-12-12)

**Status: set up, not submitted; can run once ucmd-engine #5 is merged (no NPT needed).** The question, protocol,
analysis and pass criterion of all of C0 are in
[../2026-12-12_pol-c0-neat-r0/README.md](../2026-12-12_pol-c0-neat-r0/README.md) (§3.2, §4, §5), fixed before the
first run.

- 20 ns NVT of the stage-1 packages (built at OPLS&Pol's densities, SI Table 12) at 298.15 K; D from the last 10 ns
  against SI Table 13. The first check of C0: a failure here is reported before stages 1 and 2 run.
- Submit with `--runs emc_200/T25C dmc_200/T25C` (§7 of the main README).
