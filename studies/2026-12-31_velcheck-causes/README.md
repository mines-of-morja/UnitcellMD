# 2026-12-31 — What could one systematic error behind the results be?

Written by Claude, for the author to check. Reading, reasoning and small calculations with numbers that already exist; no simulation.
Part of the velocity check of 2026-12-31; four sister studies measure velocities, vibrations, the transport analysis and the input parameters.

## 1. Question
The summary of 2026-12-29 looks as if the program had one systematic error, "like underestimating velocities or something like that, that also leads to a lot
of error compensation". Which single cause could produce the whole pattern, and which cannot?

## 2. Expectation, written before the tests
`hypotheses.md` (commit 0f7aa49): 21 causes, 11 of them in the program, each with what it must change and what it must leave alone, and fixed rules for the
verdicts. **Not blind:** I knew the table of deviations and part of the literature.

## 3. Method

| step | file |
|---|---|
| 1. every known deviation, and which rows share runs | `pattern.md` |
| 2. causes and predictions | `hypotheses.md` |
| 3. tests and verdicts | `verdicts.md`, `tests.py` → `tests.json`, `test_tests.py` |
| 4. cancellations | `compensation.md` |
| 5. what other groups find | `literature.md` |
| 6. tests that would decide | `decisive-tests.md` |
| 7. the carrying claims checked again, and M1's DMC beside models that work | `second-look.md`, `claims.py`, `li_shell.py`, `dmc_models.py` |

`tests.py` needs scipy (ucmd-builder's environment has it) and runs in seconds.

## 4. Result

**No program error was found that could cause the main error** (viscosity × 2.4 at 25 °C, conductivity × 0.48, neat EMC × 2.8 too viscous).

1. **The author's impression has a real basis.** M1's 1 M electrolyte moves like the measured one at a temperature about 31 K lower. Viscosity and
   conductivity give the same shift, 27 to 39 K at all five temperatures. Velocities 5 to 6 % too low would look just like this in this one liquid.
2. **It is not the velocities.**
   - The temperature of the molecule centres is right within 0.5 K, which is 0.1 % in the velocity.
   - The density asks for + 1.4 K, not − 33 K.
   - The neat liquids disagree with each other: by density EC asks for + 2 K, DMC − 19 K, EMC − 23 K. A wrong temperature is the same for all.
   - **The order is wrong:** in M1 EC moves 1.36(2) times as fast as DMC; measured 0.74 to 0.76. No global error of clock, mass, velocity, pressure or
     prefactor can turn an order round. More than half of it comes from the Li⁺ shell, which holds too little EC and too much DMC (`second-look.md`).
3. **A wrong clock, mass or prefactor** gives a constant factor. The factor grows on cooling from 2.3 to 4.6; the conductivity shows the growth without the
   viscosity integral.
4. **Others see it too.** With the same parameters LAMMPS gives D(EMC) = 0.414 against our 0.395·10⁻⁹ m²/s, and GROMACS gives neat DMC × 2.5 too viscous with 51.6 kJ/mol
   of ΔH_vap (ours 50.2, measured 38.0). Other solvent parameters do better, two of them with fixed charges.
5. **What is left:** DMC and EMC attract each other too strongly (the only "supported" cause). Beside a fixed-charge model that gets DMC right (TraPPE-UA), M1's DMC
   has 7 kJ/mol too much Coulomb and 5 kJ/mol too much Lennard-Jones energy on the same structure; most of the first comes from charge on the methyl hydrogens.
   How much each does to the viscosity is not known.
6. **The cancellations are mostly between terms of the model**, not between program errors. 13 are listed; four are numerical (temperature, step, box), all known, at
   most 13 % in D. The large ones probably have one origin: LJ terms that carry what point charges miss. That is inference.

## 5. How small an error could hide
- One constant factor on all times: about 10 % would pass test 1 of `verdicts.md`. The outside D(EMC) narrows it to about 5 %, if the boxes are comparable (not checked).
- Viscosity prefactor: water agrees with the literature within 12(9) %, so about 25 % could hide there.
- An error only in ions or only in mixtures: D of the electrolyte has no outside twin. η and σ are 2 to 4 times off, so an extra 30 % would not be noticed.

## 6. Limits
- The evidence is not as wide as the table looks: rows 1 to 7 are one set of 65 runs.
- Points below 25 °C: σ is not reported by the M1 control (runs too short), the measured curves are extrapolated below −20 °C, and η at −20 °C is uncertain by a
  factor of about two. The verdicts do not need them alone, but "constant energy scale" does.
- The measured order of EC and DMC is from EC:DMC without EMC and VC, at 1 mol/kg.
- The literature was searched, not reviewed systematically. Everybody in table A took the parameters from the same generator, so an error *inside* it is invisible.
- One energy scale (1.12 to 1.14) fits the dynamics but not ΔH_vap (1.32 to 1.35). "Too cohesive" is not a complete explanation.

## 7. Questions for the author
1. May test 1 of `decisive-tests.md` be queued (M1's neat DMC, about 5.5 GPU h, no new parameter)?
2. May test 2 be run as a diagnostic arm (LJ depth of DMC lowered to the measured ΔH_vap, never a model)? It is the test that can refute the explanation above.
