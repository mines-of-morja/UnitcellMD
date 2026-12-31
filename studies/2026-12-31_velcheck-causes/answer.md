# Why is M1 too viscous? One table (2026-12-31, night)

Written by Claude, for the author to check. Sources and limits of every number: `verdicts.md` with its addition, `second-look.md`, `literature.md`.

**In two sentences.** M1's DMC and EMC molecules hold on to each other too strongly, and in the runs that exist the charges are the strongest lever: LigParGen's 1.14 factor and the charge it puts on
the methyl hydrogens. The program is not the cause; how much is LJ depth, density or polarization is not settled, and R0 shows that the LJ terms alone are not to blame.

**The chain.** *Is the number right?* The error is real, but we read it too low. Neat DMC in GROMACS is × 2.5 too viscous with the same parameters, neat EMC in LAMMPS has our D within 5 %. V-1's
estimator reads 10 to 60 % low (`velcheck-transport`); M1 is × 3.1 too viscous at 25 °C, neat EMC × 3.5. *Which motion is too slow?* The travel of whole molecules,
most of all DMC and EMC; their temperature is right within 0.5 K. *Which force?* The attraction between solvent molecules, by charges and LJ terms. *What would prove it?* Last column.

Shares are on a log scale, so that they add. The gap is ln 3.5 = 1.25 for neat EMC (viscosity 2.3 mPa s, range 1.8 to 3.0, against 0.65; the factor is at least 2.8) and ln 4.3 = 1.46 for neat DMC (D without
finite-size correction). The speed-ups are of D; that viscosity follows as 1/D is assumed. **They are not parts of one sum:**
each says how far this one change goes, and the changes overlap.

| term | supports it | speaks against it | share | what would settle it |
|---|---|---|---|---|
| **Charges: factor 1.14** | EMC × 1.81, DMC × 1.62, EC × 1.57 faster without it, nothing else changed | it is meant to stand for polarization; DMC's M1 charges / 1.14 leave ΔH_vap 7.7 kJ/mol too high | EMC 47 % (39 to 58), DMC 33 % | viscosity itself at one density: test 2, arm q114 |
| **Charges: where they sit** (+ 0.1 on each methyl H) | R1's charges on M1's LJ: EMC × 2.81 with the right density, DMC × 2.85 with 1.4 % too little. RESP: DMC × 1.7. On fixed frames the H charge makes 35 % of DMC's Coulomb energy | RESP makes EC 7 × slower; RESP helps EMC only × 1.3 (Wang & Wu); R1's charges are an open question | with the factor: EMC 82 % (68 to 100) with R1's, 22 % with RESP; DMC 72 % with R1's, 37 % with RESP | the ladder M1 → R0 for EMC (other session) |
| **LJ depth** | depth × 0.85 gives × 1.97, × 0.70 gives × 3.58; M1's DMC has 5 kJ/mol more LJ energy than TraPPE's on the same frames | R0 keeps M1's depth for EMC (× 0.976) and is × 2.3 faster; no independent reason to lower it by 25 % | *could* carry all; needed: unknown. × 0.75 gives 83 %. R0's 0.976: 8 % | pair energies of LJ alone against quantum chemistry; test 2, arm lj090 |
| **Polarization** | RESP → polarizable is a further × 1.6 for DMC, × 1.7 for EMC | two fixed-charge models get neat DMC right; in R0 it comes with scaled LJ terms | 29 % (DMC), with the LJ scaling | the ladder's step that adds only the Drude particles |
| **Density** (+ 2 to 3 %) | every faster arm is also thinner | B2 is denser than LJ × 0.85, with the same ΔH_vap, and 1.4 × faster; R0 is only 1 % thinner than M1 and × 2.3 faster | at most 38 % (EMC, from the slope of test T3) | test 2, arm rho098 |
| **Li⁺ shell** (electrolyte only) | half of M1's DMC sits at a Li⁺, measured a quarter; EC the other way round | neat solvents have no Li⁺ and are as wrong | 55 to 65 % of the wrong *order* EC / DMC; of the viscosity: unknown | M1's electrolyte with better solvent terms; not planned here |
| **Torsions** | cis-trans gap 28.6 instead of 12.9 kJ/mol | the heat of vaporization does not need it; no dynamic test | unknown | test 2, arm tors050 |
| **Program** (velocities, clock, thermostat, pressure, analysis) | the viscosity estimator was wrong, but in the other direction: it hid part of the error | outside codes, right temperature, growth on cooling, wrong order of species | an extra constant error of about 5 to 10 % could hide | test 1 (ready); test 3 for ions |
| **Rest** | the best charge and polarization step still leaves DMC × 1.65 too slow | — | 34 % (DMC) | open: typing of the LJ terms, charge penetration, nuclear quantum effects (about 10 %) |

**What I would do with it.** First test 1, because everything above trusts that our DMC equals the outside DMC (its ΔH_vap already does: 51.4 against 51.6). Then test 2. No parameter follows from this table.

**Not covered:** the electrolyte's own terms (Li⁺-solvent and PF₆⁻ pairs); VC; anything below 25 °C; the viscosity, as opposed to D, of every arm above.
