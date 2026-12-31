# Which term makes M1's neat DMC slow? (test 2)

Written by Claude on 2026-12-31, for the author to check. **Prepared, not submitted. It needs the author's yes.**
**DIAGNOSTIC ARMS, NEVER A MODEL.** The factors are chosen small and round, not fitted. No arm may be used, or tuned further, as a force field (ADR 0027).

## 1. Question
M1's DMC is about 13 kJ/mol too cohesive and 3 to 4 times too slow. Does the first cause the second? And which term does it: charges, Lennard-Jones depth, torsions, or only the density?

Finished runs already gave part of the answer (`../2026-12-31_velcheck-causes/verdicts.md`, addition): in EMC, charges slow the molecules 1.6 times as much per kJ/mol as the LJ depth. In DMC, R1's charges make the
molecules 2.85 times faster. But every arm there had its own density, ran under a friction thermostat, and gave no viscosity. This study removes these three doubts, for DMC, where D and viscosity are measured. A separate study goes
from M1 to R0 step by step for EMC; this one does not repeat it.

## 2. Arms
One change each, made by `make_package.py` from test 1's package. Reference: test 1 (`../2026-12-31_m1-neat-dmc`).

| arm | change | density |
|---|---|---|
| `lj090` | LJ depth of all atoms × 0.9 | as M1 |
| `q114` | all charges / 1.14 (step 2's B1): LigParGen's factor taken out | as M1 |
| `tors050` | torsions about the C-O bonds × 0.5, methyl rotors unchanged | as M1 |
| `rho098` | none | 0.98 of M1 |

**Why this form and not "lower the LJ depth until ΔH_vap is right"** (the first plan):
1. It needs no measured value to make the arms, so nothing looks like a fit.
2. The first plan needs a depth of 0.6 to 0.75 (0.75 in SC-7's EMC), a very different liquid at a much lower density. It could not tell "less attraction" from "more room".
3. It would test the LJ term only, and the finished runs say that charges matter more.
4. The price: small steps must be extrapolated 3 to 4 times to the full error. Therefore section 4 uses thirds, not percent.

## 3. Expectation, written before the run
ln(D/D of M1): `lj090` 0.1 to 0.25; `q114` 0.2 to 0.45, more per kJ/mol than `lj090`, as in EMC; `rho098` 0.1 to 0.35; `tors050` less than 0.1 either way.

## 4. Readings, fixed before the run
Cohesion is the intermolecular energy per molecule on each arm's own frames (`cohesion.py`). D is compared in the same box. An effect counts as **resolved** above 2 combined standard errors;
otherwise its upper limit is reported. The gap is G = ln(2.48 / D of test 1).

1. **Slopes** of ln D per kJ/mol of `lj090` and `q114`. Equal within 2 combined SE: at one density, speed follows the cohesion whichever term makes it. Not equal: the terms act
   differently, and "too cohesive" is not the whole cause.
2. **Density:** the exponent from `rho098`, and what it makes of M1's own density error (1.0926 against 1.0633 g/cm³).
3. **Sum:** E = slope × (ΔH_vap of M1 − 38.02) + density part, once with each slope. Both at least ⅔ G: supported. **Both at most ⅓ G: "DMC is slow because it is too cohesive" is refuted.**
   Otherwise: undecided or a part.
4. **Torsions:** `tors050` at least ⅔ G, at most ⅓ G, or between.
5. **Viscosity**, in every arm from the same runs as D: ln(η of M1 / η of the arm) equals ln(D ratio) within 2 combined SE: viscosity goes as 1/D, and what D says holds for the viscosity.
   If not, the two are reported apart.
6. If test 1 gave reading B: D of M1 at the outside density, from the exponent of point 2.

An arm with a run that fails the temperature check of ADR 0020 is left out, not repaired.

**Change on 2026-12-31, 23:50, before any run:** the viscosity comes from the motion of the molecule centres instead of V-1's Green-Kubo analysis, which reads too low (test 1's README, section 2).
The NVT runs are 3 × 5 ns, there are no Green-Kubo runs, and point 5 now covers every arm. No other reading was changed. Expected error of a ratio of two viscosities: 7 to 10 %.

## 5. Commands and cost
After test 1, from the UnitcellMD root, tag `gpu-hip-mixed`. **D and viscosity of all four arms: 4 × 2.7 = about 11 GPU h** and 8 GB of disk. In order of use: `q114`, `lj090`, `rho098`, `tors050`.
```
for arm in q114 lj090 rho098 tors050; do
  python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as SESSION --after JOB_OF_TEST_1 \
    --title "DIAGNOSTIC, never a model: M1 neat DMC, $arm" -- bash CHECKOUT/studies/2026-12-31_m1-neat-dmc/run.sh 2 $arm all
done
```
Analysis, a few minutes per arm on 2 threads:
```
export HDF5_USE_FILE_LOCKING=FALSE
for d in ~/ucmd-runs/2026-12-31_m1-neat-dmc/m1 ~/ucmd-runs/2026-12-31_m1-dmc-sensitivity/*/; do ucmd-engine/bridge/.venv/bin/python CHECKOUT/studies/2026-12-31_m1-dmc-sensitivity/cohesion.py $d; done
ucmd-analysis/.venv/bin/python CHECKOUT/studies/2026-12-31_m1-dmc-sensitivity/analyze.py --step2 RESULT_OF_STEP_2.json
```

## 6. Checked before submission
- The four packages were made from the real start package: 500 molecules, neutral, 1.0926 g/cm³ (`rho098`: 1.0707). `test_sensitivity.py`: each arm changes one kind of term and nothing else, methyl
  rotors and molecule shapes stay, every reading of section 4 comes out on made-up numbers.
- All four arms ran through `start` and `nvt` for 6 steps per run on the CPU. The first attempt failed: the packages lacked a time stamp that the engine asks for. That is fixed and tested. **The smoke run
  shows that the stages fit together, nothing about physics or the GPU container.**
- `cohesion.py` on test 1's smoke frames gives M1 −32.6 (LJ) and −17.0 kJ/mol (Coulomb), close to the −32.4 and −16.6 of cohesion step 0's frames, which are a little less dense.

## 7. Not covered
How charges are *distributed* over the molecule (that is step 2's B2 and the EMC ladder), polarization, ions, EC. The arms are linear steps around M1; they say nothing about a liquid far from it.
