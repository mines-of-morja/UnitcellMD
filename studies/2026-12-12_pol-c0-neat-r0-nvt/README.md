# C0 (POL-D4) stage 2: NVT production of neat EC, EMC and DMC with OPLS&Pol (R0) (planned 2026-12-12)

**Status: set up, not submitted; waits for stage 1.** The question, protocol, analysis and pass criterion of all of
C0 are in [../2026-12-12_pol-c0-neat-r0/README.md](../2026-12-12_pol-c0-neat-r0/README.md) (§3, §4, §5), fixed
before the first run.

- 20 ns NVT at the mean volume of the last 5 ns of each stage-1 run (OPLS&Pol: 20 ns NVT after 10 ns NPT); D from
  the last 10 ns. Its D of EMC and DMC are the gate values.
- Packages: `make_packages.sh`, once stage 1 is done. Submit with `--runs` (§7 of the main README).
