# Step 6: three tests that would separate what is left (2026-12-31)

Written by Claude, for the author to check. **Proposals; nothing was run or queued.** The readings are written down before any run and use rules that already
exist: 3 combined standard errors (`hypotheses.md`), the bands T7 (ΔH_vap ± 1 kJ/mol, η ± 20 %) and a third of the log error. GPU times: neat
solvents from `docs/design/forcefield-iteration.md` §4; electrolyte from the M1 control (about 490 ns in about 6 GPU days, so about 0.3 GPU h per ns; the logs say less, see the note at the end).

## Test 1. Program or model? M1's neat DMC through our whole chain, against numbers others have published

- **Run:** neat DMC of M1, 25 °C: density, ΔH_vap (liquid and gas at the corrected temperature), D with the finite-size correction, η by Green-Kubo. DMC, not EMC,
  because only DMC has all four outside values for the same parameters. No new parameter. **Cost: about 5.5 GPU h.**
- **Outside values** (Wei, Weldon & Wang 2026, GROMACS): density 1078 g/L, ΔH_vap 51.61 kJ/mol, D 7.5(3)·10⁻¹⁰ m²/s, η 1.37(30) mPa s.
- **Readings:** D *and* η within 3 combined SE: the program is confirmed for a liquid that carries the main error. D outside: our program or our package
  is suspect, whatever this study says. ΔH_vap outside ± 1 kJ/mol with D inside: the ΔH_vap protocol is suspect, not the dynamics.
- **Sees:** an error of about 13 % in D, but only about 70 % in η, because the outside η has an error of 22 %. Our own density for DMC (1.088) is already 0.9 %
  above theirs and equal to Wang & Wu's (1.087), so the outside codes differ among themselves there.

## Test 2. The test that can embarrass "too cohesive": the same DMC with the cohesion corrected

- **Run:** M1's DMC with one number changed, the LJ depth ε of all its atoms, lowered until ΔH_vap is 38.0 ± 1 kJ/mol; then η and D at the density this gives.
  A **diagnostic arm, never a parameter** (it uses a measured value, which ADR 0027 does not allow for a model). **It needs the author's yes.**
  **Cost: about 7 GPU h** (two or three density and ΔH_vap points, one viscosity), after test 1.
- **Prediction, fixed now:** test 1's η falls by exp(0.061(10) · 12.2) = × 2.1 (1.9 to 2.4), to about the measured 0.55 to 0.7 mPa s.
- **Readings** with F = η(test 1)/η(test 2) and the gap G = η(test 1)/0.55: ln F above ⅔ ln G: supported. Below ⅓ ln G: **"the force field is too cohesive" is
  refuted as the cause of the slowness**, although the cohesion error stays real; torsions, shape and charges are next. Between: a part of the cause.
- **Weak point:** the density will fall too, and a thinner liquid is faster for that reason alone. So one more η at test 1's density is worth its 5 GPU h if
  the reading is "supported".

## Test 3. Is there a program error that only the electrolyte shows?

- **Why:** all outside evidence is for neat solvents or other electrolytes. M1 as a whole has no twin.
- **Run:** the 1 M Gruber box at 25 °C, the same package, in a program that shares no force code with ours (GROMACS or LAMMPS), NVT at our volume, 3 × 5 ns. Read D of all
  species and D(EC)/D(DMC). **Cost: about 5 GPU h at our engine's speed;** neither program was found on this computer, so an installation and a converter with an
  energy check come first (not timed). Cheaper and weaker: plain OpenMM with `ref_run.py`, which shares the force kernels.
- **Readings:** D(EC), D(DMC), D(EMC), D(PF₆⁻) each within 3 combined SE of 1.79, 1.32, 1.19, 1.06·10⁻¹⁰ m²/s, and the ratio within 3 SE of 1.36: no such error. Any one outside:
  the program is suspect for electrolytes, first the ions' pair terms.
- **Sees:** about 10 % in D of the solvents, about 20 % for PF₆⁻ (estimate from the errors of the 3 × 30 ns runs).

## Order
1, then 2, then 3. Test 1 is cheap, needs no decision about parameters, and gives test 2 its starting value. If test 1 fails, 2 and 3 wait.
Not among the three, but close: the published OPLS-AA ester types for the LJ terms of DMC and EMC (`verdicts.md`, last section). It is useful only after test 2.

## Notes added later the same evening
- **Costs from the logs of the M1 control** (6485 atoms): 0.19 GPU h per ns for NVT, 1.18 with the pressure tensor every 3 fs. Test 3 is then about 3 GPU h, not 5.
- **Test 1** is ready to submit: `studies/2026-12-31_m1-neat-dmc`. Its density and ΔH_vap come from cohesion step 2, so it runs only D and viscosity. Both come from the
  same NVT runs, without the pressure tensor (about 2.7 GPU h), because V-1's Green-Kubo estimator reads too low.
- **Test 2** was changed to small steps of single terms at one density, with no measured value in it: `studies/2026-12-31_m1-dmc-sensitivity`. Its README says why. For EMC, finished runs
  already did what test 2 above asks for, in D: `verdicts.md`, addition.
