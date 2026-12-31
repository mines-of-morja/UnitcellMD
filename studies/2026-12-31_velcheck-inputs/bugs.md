# Part 2 in detail: the 22 fixed bugs, and suspicions of the same kind

Written by Claude, for the author to check. Summary: README.md, section 5.

## The bugs

**The A1 runs do not contain the fixes** (engine a91ed6b, 4 December; the fixes are from 27 and 28 December). They are clean because none meets the condition of a bug.
"Since" is the date of the lines that the fix changed (`git blame`), not a test of the old version. "Runs" counts what `scan_runs.py` found in 384 recorded runs.

| bug | since | what it changes | runs that meet it; reported result touched |
|---|---|---|---|
| engine 11 hard stop loses the trajectory | 12 Nov | tooling, CPU engine | lost data only |
| engine 12 minimizer's step back unlimited | 12 Nov | start structure | the three A1 minimizations converged; none |
| engine 13, 14 emergency checkpoint holds a wrong state | 12, 17 Nov | restart: thermostat, barostat, positions | 0 (no emergency file left by any run); none |
| engine 15 slabs computed as fully periodic | 12 Nov | energy, forces, pressure of slabs | 0; none |
| engine 16 α ≤ 0 or tolerance ≥ 0.5 accepted | 12 Nov | energy, forces | 0; none |
| engine 17 bridge keeps the drift of package velocities | 17 Nov | **velocities, logged temperature** | 3 (rigid water with NaCl, test runs); 58 Langevin runs without removal: a short transient at the start (inferred); none |
| engine 18 NaN passes the conformance check | 17 Nov | tooling | 0; none |
| engine 19, 20 two providers | 12 Nov | energy column; a check | 0; none |
| engine 21 projection of forces on constraints | 20 Nov | forces, rare rigid-water states | 9 runs with constraints, none of the electrolyte; none |
| engine 22 classic Ewald in skewed cells | 12 Nov | energy, forces | 0; none |
| engine 23, 24, 25 version label; inf/NaN settings; other columns on restart | 12 Nov | label; settings; log | 0 for 24; A1 has one restart (`gk/Tm20_s3b`), its table is intact; none |
| ff 1 exactly linear angle refused | 17 Nov | stops, no wrong number | PF6 is built with its 90° angles only; none |
| builder 10, 11 charge of XYZ/PDB ions; `#else` of restraint blocks | 12 Nov | system built | A1 uses neither; none |
| analysis 26 uneven log rows give a wrong η | 20 Nov | **viscosity** | 39 tables read (A1 and the study of 16 December): even and complete; none |
| 155, 156, 157 study driver, queue | 17, 24 Nov | tooling | lost or repeated jobs only |

## Suspicions of the same kind

| # | where | what | state |
|---|---|---|---|
| S1 | bridge `openmm_backend.py`, `MonteCarloBarostat(...)` | `[barostat] kind`, `tau_ps`, `compressibility_per_bar` are not used: "c-rescale" is asked, a Monte Carlo barostat runs; the log does not say so (README and ADR 0020 do). 143 runs | checked: same ensemble, A1's mean pressure at the NPT volume is −14 to +6 bar (± 2 to 16) against 1 |
| S2 | same file, `pressure_bar` | molecular pressure without `pressure_tensor`, atomic with it, same column name | checked: both right; the two must not be compared |
| S3 | same file, reading of `run.toml` | unknown keys are refused only in `[output]`, `[[providers]]`, `[drude]` (since 22 December) | `ucmd` refuses them first; open only if the bridge is older than `ucmd` |
| S4 | run log, first line | the commit logged is that of the `ucmd` program; the bridge runs from the working tree and its commit is not logged. 35 runs of 17 to 21 November log c9098de, which has no bridge in it | unchecked which bridge ran; early densities and the Li+ preference study, not A1 |
| S5 | A1 `engine_commits.txt` against the log | file a91ed6b, binary d4aefdc | checked: no difference in `bridge/` or `crates/` |
| S6 | `ucmd-io/src/package.rs`, `ProvenanceDoc` | unknown keys accepted | read: metadata only |
| S7 | κ command line | T₀ and charges ± 1 by hand | checked: with 0.75 κ would be 0.56 times as large, so this does not make σ low |
