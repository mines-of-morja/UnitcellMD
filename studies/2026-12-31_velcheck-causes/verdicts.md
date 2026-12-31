# Step 3: every cause tested against the table (2026-12-31)

Written by Claude, for the author to check. Numbers without a source are in `tests.json` (made by `tests.py`). Rules of the verdicts: `hypotheses.md`,
fixed before these tests.
**Corrected the same evening by `second-look.md`:** test 4 is mostly an effect of the Li⁺ shell, and H19 must be read as "too attractive in charges *and* LJ terms".
 Row n = row of `pattern.md`. The three tests marked "added" were not planned.

## What the tests say

**1. The liquid moves like the measured liquid at a temperature about 31 K lower.** Viscosity and conductivity give the same shift:

| M1, 1 M Gruber | 45 °C | 25 °C | 10 °C | −5 °C | −20 °C |
|---|---|---|---|---|---|
| η, model / measured | 2.33(24) | 2.42(23) | 2.64(32) | 4.00(50) | 4.64(63) |
| shift from η (K) | −39(4) | −33(3) | −29(3) | −32(2) ᵃ | −27(2) ᵃ |
| shift from σ (K) | −29(12) | −32(6) | −31(2) ᵇ | −34(2) ᵇ | −31(1) ᵇ |
| shift from density (K) | −0.2 | +1.4 | +1.7 | +3.0 | +4.1 |
| energy scale λ = T/(T + shift), from η | 1.14(2) | 1.12(1) | 1.12(1) | 1.13(1) | 1.12(1) |

ᵃ reached only by extrapolating the measured VFT curve below −20 °C. ᵇ added; the M1 control does not report σ below 25 °C (runs too short), and
the curve is extrapolated too. χ² against a constant (4 degrees of freedom): factor 27.4, shift 10.3, **λ 2.6**.
Arrhenius energy of η: M1 25.1(1.6), measured 17.5 kJ/mol; warm half 18.0(3.4) against 15.5, cold half 31.0(3.6) against 19.7.

This is the author's impression in numbers: a velocity error of 5 to 6 % (√(1/1.12)) felt by the liquid would look like this **in this one liquid**.
It fails elsewhere, see H1.

**2. The growth on cooling does not hang on the viscosity integral.** At −20 °C that integral is weak: half the cut-off time gives 21, not 50 mPa s,
and with those check values the factor would be nearly constant (2.1, 2.2, 1.9, 3.1, 2.0). But the Nernst-Einstein conductivity falls from 0.80 to
0.59, 0.42, 0.30 and 0.18 of the measured value (errors 0.01 to 0.02), with an ionicity of 0.78 to 0.96 and no trend. (Added; below 25 °C not reported by the study.)

**3. The neat liquids do not agree on one temperature** (added). Their density asks for −23 K (EMC), −19 K (DMC) and +2 K (EC); their heat of
vaporization for −284, −244 and −68 K. A temperature or velocity error is the same for all molecules.

**4. The order of the solvents is wrong, not only the scale.** D(EC)/D(DMC) at 25 °C and 1 M: M1 1.36(2), or 1.31 with the finite-size correction.
Measured with 1 mol/kg salt: 0.74 to 0.76 at x_EC 0.25 to 0.36 (Uchida 2021), without salt 0.90. The measured liquid has no EMC and no VC.
A second measurement gives the same for EMC: D(EC)/D(EMC) = 0.83 in LiPF₆:EC:EMC 1:4:4 (Su 2019), M1 1.51.
A wrong clock, mass, prefactor, pressure or temperature multiplies both molecules and cannot turn the order round.
D·η says who is out of line (10⁻¹⁰ m²/s · mPa s): EC 13.8(1.2) in M1 and 13.8 measured; **DMC 10.5(9) in M1 and 18.7 measured**.

**5. Too much cohesion gives about the right viscosity error** (added). Four models of neat DMC run by one other group follow ln(η/η_exp) =
0.061(10) per kJ/mol of excess ΔH_vap (0.057(14) without OPLS-AA). M1's EMC, 14.2 kJ/mol too cohesive, is then predicted × 2.4 (2.0 to 2.7);
found × 2.8(2). Four points and one slope: a consistency check, not a proof.
The report of 2026-12-29 had already noted the relation; new is the slope with its error.

## Verdicts

| # | cause | verdict | the number that decides |
|---|---|---|---|
| H1 | velocities too low, felt by the liquid | **excluded** | needs −33 K; T_com is right within 0.5 K, density gives +1.4 K; EC neat right; order (test 4) |
| H1b | only stored velocities too low | **excluded** as the cause | T_com right; η, σ, density, ΔH_vap do not use stored velocities |
| H2 | time axis × 0.41 | **excluded** | constant factor missed by 3.9 SE at −20 °C (test 2 confirms); frequencies are 2.5 to 8 % low, not 59 % |
| H2b | 1 fs step | **excluded** | wrong sign: makes the slow modes warmer |
| H3 | masses × 5.9 | **excluded** | as H2 |
| H4 | slow modes colder | **excluded** | as H1; T_com is the temperature of the slow modes |
| H5 | thermostat friction | **excluded** | plain OpenMM: D ratio 1.018(14); the error grows on cooling, friction would let it shrink |
| H6 | pressure, virial | **excluded** at 1 M | density right there within 0.4 %. Neat EMC: +2.8 % density would slow D by at most × 1.6 (T3's slope), of × 2.8 |
| H7 | viscosity prefactor × 2.42 | **excluded** | water 0.661(67), not 1.8; σ and D low by the same shift |
| H8 | cut-off, PME, tail | **unlikely** | D 20 % is 21 % of ln 2.42; ΔH_vap 0.8 of 14 kJ/mol |
| H9 | combination rule, 1-4 | **excluded** | another group's code and packages: EMC D 0.414 against our 0.395·10⁻⁹ m²/s (`literature.md`) |
| H10 | unit error | **excluded** | as H9; far too large |
| H11 | analysis of D, σ | **excluded** | η, from the pressure tensor alone, asks for the same shift; outside analysis gives the same D |
| H12 | small box | **excluded** | η is wrong too and does not depend on it; D only −11 % (EC) to −24 % (Li⁺) at 25 °C |
| H13 | short runs | **excluded** as the cause | 25 and 45 °C are wrong with relaxation times of 14 to 16 ps in 300 ps segments. It blurs −20 °C: factor 2 to 4.6 |
| H14 | reference, composition | **excluded** | η fits a 1.75 M electrolyte (χ² 2.0/4), but density would be + 5.5 %; neat solvents are wrong too |
| H15 | ζ = 0.75 | **excluded** | neat EMC and DMC contain no ion |
| H16 | torsions, conformers | **excluded** as the cause | DMC has none that matters and is + 12.2 kJ/mol. The 15 kJ/mol conformer misses stay a separate error |
| H17 | 1.14 charge factor | **unlikely** alone | 3.4 of 14.2 (24 %, EMC), 3.9 of 12.2 kJ/mol (32 %, DMC): a contribution |
| H18 | missing polarization as such | **excluded** for the neat liquids | two fixed-charge models get neat DMC nearly right. Open for the Li⁺ shell (rows 13, 23, 24) |
| H19 | **DMC and EMC too attractive** | **supported** | constant λ, EC nearly right, slope of test 5; order (test 4) only in part. Compared with a model that is right, about 7 kJ/mol of the excess are Coulomb and 5 LJ (`second-look.md`) |
| H20 | one λ for everything | **excluded** | ΔH_vap + 35, + 32, + 5.6 %; contact pairs 1.15, 1.19, 0.80 |
| H21 | classical nuclei | **unlikely** | about 10 % of an error of 142 % |

**Ranking of what is left:** 1. H19. 2. H17 as a contribution of a quarter to a third in energy. 3. H8 (tail) and H21, small. H16 and H18 are real errors of
other quantities. No program error is left that could produce the main error; **program errors of some percent are not excluded by this**.

## What does not fit well, also for H19
- "LJ too attractive" names where the energy sits, not the faulty term. Study D3 says so itself: at contact the LJ terms must carry charge
  penetration, which point charges cannot. The pair studies found DMC and EC within their bands; only EMC overbinds.
- Charges have a share beyond the 1.14 factor: with the same LJ terms, RESP charges raise D of DMC from 0.60 to 1.03 (measured 2.6; Wang & Wu 2026),
  about a third of the gap on a log scale. LJ and charges are not separated here.
- In favour: in our 1 M scan of 2026-11-24, the Nernst-Einstein conductivity goes as ε(EMC)^(−4.0 ± 0.6), so a modest change of the LJ depth is enough.
- M0's EC has the same LJ types as DMC and EMC, and its ΔH_vap is only 1.7 % too high. The types are not wrong in every molecule.
- λ from the dynamics is 1.12 to 1.14, the pairs give 1.15 to 1.19, but ΔH_vap asks for 1.32 to 1.35. One scale of the energies does not describe all three.
  ΔH_vap may also be carried by many weak contacts beyond the first shell (inference, not tested).
- D·η of DMC and EMC is too low by almost a factor of 2 against measured DMC in the electrolyte, but only by 1.4 in the other group's neat DMC (10.3(2.3)
  against 14.1). The model's molecules drag more neighbours than viscosity explains. Cause not known.
- LigParGen gives DMC and EMC the C, O and H types 0.355, 0.290 and 0.250 nm; the published OPLS-AA ester types, used for M1's EC, are 0.375, 0.300 and
  0.242 nm. M1 therefore mixes two typings. The sum of the C₆ terms of DMC would be about 4 % *larger* with the ester types, so the direction of the effect
  is not known. This is a possible detailed form of H19, not a finding.
