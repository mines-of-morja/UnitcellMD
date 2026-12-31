# Velocity check, part "inputs": is the simulated model the printed one, and what did the 22 fixed bugs touch?

Written by Claude, for the author to check. Branch `claude/velcheck-inputs`. Model: M1, 1 M LiPF6 in EC:DMC:EMC + VC, the packages and runs of
`studies/2026-12-21_gruber-m1-control-A1` ("A1").

## 1. Question

(1) Do the numbers in the A1 packages, and the way the engine uses them, equal the printed force field, composition and constants?
The earlier test against plain OpenMM read the same package, so it cannot answer this. (2) Is the sentence "energies and forces of normal periodic
boxes with default settings were not affected" by the 22 bugs true, and what did the bugs do to velocities, thermostat, pressure and analysis?

## 2. Expectation, fixed before the comparison (2026-12-31)

| # | what | expected value and its source | a finding is |
|---|---|---|---|
| E1 | charges | solvents as printed (EC: Caleman 2012 topology; DMC, EMC, VC: LigParGen output), unscaled; Li+ and PF6- times 0.75; sum zero | any atom off by > 1e-6 e, or net charge > 1e-6 e |
| E2 | LJ | sigma(nm) = printed A / 10, epsilon(kJ/mol) = 4.184 x printed kcal/mol; sigma, not Rmin/2 | relative difference > 1e-4 |
| E3 | mixing | geometric for sigma and for epsilon (OPLS-AA, Jorgensen 1996), also in the engine that ran | any other rule for any pair |
| E4 | 1-2, 1-3, 1-4 | 1-2 and 1-3 excluded, 1-4 once at 0.5 for LJ and for Coulomb; pair list from the bond graph by my own code | a missing, double or extra pair |
| E5 | torsions | every torsion of the printed list once; energy from the Fourier form with V/2 equals the RB form | per-term energy off by > 1e-4 relative |
| E6 | one molecule, one pair | own OpenMM or numpy evaluation from the printed numbers against the package through `tools/oracle`, per term | > 1e-4 relative (terms below 1e-3 kJ/mol: > 1e-6 kJ/mol) |
| E7 | cutoffs | 1.4 nm, no switch, LJ tail in energy and pressure, PME 1e-5 (A1 README) in every run.toml that ran | another setting, or a tail that differs from my analytic one by > 1e-3 relative |
| E8 | composition | 30:35:35 vol %, 1.5 wt % VC of the whole, 1.00 mol/L at the measured 25 C density (Gruber SI1) | a count off by more than 1 molecule; molarity off by > 1 %; VC off by > 0.1 wt % |
| E9 | constants | CODATA 2018, also the values derived in builder, engine, bridge, analysis | relative difference > 1e-6 |
| E10 | measured values | the numbers in our comparison equal Gruber SI1 at 1 M and the same temperature, same unit | any difference beyond the printed digits |
| E11 | the claim about the bugs | true if no reported number changes | a reported number that changes by more than its own error |

A viscosity error of a factor 2.4 needs a large input error, not one in the fifth digit. These limits are far tighter than needed.
