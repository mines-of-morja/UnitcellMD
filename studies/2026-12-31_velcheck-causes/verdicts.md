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

## Addition, 2026-12-31, 23:45: R0, other charges, and a causal test that already existed
Written by Claude, for the author to check. The text above is unchanged. **It changes the ranking: charges move up from "a contribution" to an equal or larger cause.**

**The evidence H19 has to face.** R0's neat EMC is × 2.3 faster than M1's (D 0.99 against 0.395·10⁻⁹ m²/s, about 10 % taken off because R0's centres are 5.1 K too warm). R0 has the
*same* LJ types and bonded terms as M1; only its charges differ (RESP-type plus Drude), and its EMC-EMC depth is scaled by 0.976. By the scan's exponent (−4.2(5) for D) that
scaling gives × 1.10, 0.10 of the 0.82 on the log scale. So M1's LJ terms are *not* enough to make EMC slow.

**A causal test from finished runs** (`arms_diffusion.py`; expectation and reading committed before any D was computed, 8e08b0e). SC-7 step 1 changed only the LJ terms of
neat EMC, cohesion step 2 only the charges of EMC and DMC. The inputs are the same except for system and seed: 2 ns NPT, 25 °C, Langevin 1/ps. D has no finite-size
correction and is slowed by the thermostat, so only ratios count. Step 2's ΔH_vap and density are read with its own `md_point()`; its own `result.json` of 23:42 has the same numbers.

| neat liquid | change to M1 | density | ΔH_vap, kJ/mol | D / D(M1) | expected |
|---|---|---|---|---|---|
| EMC | none | 1.039 | 54.6 | 1 | |
| | LJ depth × 0.85 | 0.998 | 46.0 | **1.97** | 2.0 |
| | LJ depth × 0.70 | 0.941 | 37.7 | **3.58** | 3.9 |
| | LJ depth × 0.751, σ × 0.98 | 0.990 | 39.9 | **2.85** | 3 |
| | charges / 1.14 (B1) | 1.019 | 49.5 | **1.81** | 1.5 |
| | R1's charges on M1's LJ (B2) | 1.006 | 46.0 | **2.81** | 2.0 |
| DMC | none | 1.093 | 51.4 | 1 | |
| | charges / 1.14 (B1) | 1.066 | 45.7 | **1.62** | 1.6 |
| | R1's charges on M1's LJ (B2) | 1.049 | 41.5 | **2.85** | 2.2 |
| EC, 39 °C (M0) | none | 1.284 | 62.8 | 1 | |
| | charges / 1.14 (B1) | 1.260 | 55.1 | **1.57** | not predicted |

*(Rows B2 of DMC and EC added at 23:55, when those runs had finished; same script.)* Measured: EMC 1.007 g/cm³ and 40.35 kJ/mol, DMC 1.063 and 38.02. M1's EMC is × 3.5 (at least 2.8) too viscous:
corrected at 23:55, see the last section; V-1's estimator had given 2.77.

**Readings, by the letter:**
1. *Arms with about the right ΔH_vap less than 1.4 × faster: refuted.* They are 2.85 and 3.58 × faster. **"Too cohesive" survives the test that could have refuted it, for EMC,**
   if viscosity goes as 1/D. (The limit 1.4 was the cube root of 2.77; with 3.5 it is 1.5, and the reading is the same.)
2. *Equal slopes of LJ and charge arms.* **Not equal:** ln D rises 0.074(1) per kJ/mol for LJ, 0.120(3) for charges. So the terms act on the motion by themselves, and
   "too cohesive" is **not the whole cause**.
   The clearest pair: B2 and LJ × 0.85 have the same ΔH_vap (46.0), B2 is even denser, and still moves 1.42 × faster (1.50 and 1.39 in the two halves of the runs, added afterwards).

**The thermostat is not a small effect here.** M1's EMC has D 0.286 in these runs, against 0.395 in V-1's box without friction: 28 % less (perhaps 10 of it chance). A friction bath takes away the
flow around a molecule, more so in a thin liquid (general theory, not tested here), so the faster arms probably lose more and the true factors are, if anything, larger.
The pair B2 and LJ × 0.85 is less exposed, because their D differ less.

**How sure.** The errors above come from groups of molecules. M1's EMC differs by 21 % between the halves of its run, so its true error is nearer 10 %. In each half the charge slope
stays 1.4 to 1.8 times the LJ slope. DMC's two charge arms give 0.110(3) together (0.085 and 0.106 alone), EC's 0.058(2); neither has an LJ arm, so "charges act more strongly" is
shown for EMC only. The LJ line is not straight (χ² 11 for 2) and DMC's charge line is not either (39 for 1); EMC's charge arms are (0.5 for 1).

**Why the same kind of charges speeds up DMC and EMC but slows down EC** (`charge_swap.py`: M1's frames, LigParGen's charges against Wang & Wu's RESP charges)

| | Coulomb energy, kJ/mol per molecule | dipole, D | mean charge of H | D, 10⁻⁹ m²/s (their runs) |
|---|---|---|---|---|
| EMC | −14.7 → −10.4 | 0.96 → 1.17 | 0.108 → 0.044 | 0.41 → 0.55 |
| DMC | −16.6 → −10.9 | 0.88 → 0.79 | 0.106 → 0.066 | 0.60 → 1.03 |
| EC | −25.9 → **−35.3** | 5.99 → **7.13** | 0.134 → 0.056 | 0.44 → **0.06** |

The linear carbonates have almost no dipole. Their Coulomb cohesion comes from contacts of charged methyl hydrogens with oxygen, and RESP takes charge off the hydrogens.
EC's comes from its large dipole, and RESP raises that. In all three the liquid slows down when the Coulomb energy grows. "RESP is better" is therefore not a rule; for EC it is far worse.
The link charge → energy is calculated; that it is the contacts of H with O is inference from the methyl-charge test in `second-look.md`.

**The DMC gap in D, on a log scale** (Wang & Wu 2026, SI Table 13, one code, no finite-size correction): measured 2.60 against 0.602, ln 4.3 = 1.46.

| step | ln | share |
|---|---|---|
| charges CM1A × 1.14 → RESP, same LJ | 0.54 | 37 % (the factor 1.14 alone: 0.48 in our runs) |
| RESP → polarizable with scaled LJ (R0's kind) | 0.42 | 29 % |
| still missing | 0.50 | 34 % |

The steps are in one order; another order would share differently. For EMC the first two are 0.28 and 0.52, and nobody measured D.

**Does the cohesion slope explain R0?** ΔH_vap falls by 7.1 to 7.5 kJ/mol from M1 to R0 (fixed structure). The viscosity slope 0.061 gives 0.43 to 0.46 of the 0.82 seen, the LJ slope 0.53 to
0.56, the **charge slope 0.85 to 0.90**. R0 behaves like one more charge arm. That fits, but was looked at after the result.

**New verdicts**

| cause | before | now |
|---|---|---|
| H19 DMC and EMC too attractive | supported | **supported, but incomplete**: it holds for every arm, and its strength depends on which term holds the molecules |
| H17 charges (factor 1.14 and its distribution) | unlikely alone | **supported as a main cause for EMC and DMC**: / 1.14 alone gives 47 % (39 to 58) of EMC's log gap in viscosity and 33 % of DMC's in D; R1's charges 82 % (68 to 100) and 72 %, with ΔH_vap still 5.7 and 3.5 too high |
| LJ terms too deep | read into H19 | **open**: a depth × 0.75 would do it too, but nothing independent asks for so much, and R0 does without |
| H18 polarization | excluded as *necessary* | unchanged for neat DMC (TraPPE, AFM); 29 % of the way in the one ladder that exists |

**The energy sits in the LJ terms is not the same as the LJ terms are the cause.** I wrote the first and let it sound like the second. A term that *can* remove an error is also not
shown to be its cause: both LJ and charges can. For the charges there is a second, independent sign (quantum chemistry gives other charges); for the LJ depth there is not.

**Open:** how much is density alone (every fast arm is also thinner; B2 and LJ × 0.85 say it is not all); viscosity itself in these arms; why charges act more strongly per
kJ/mol; whether R1's charges, themselves an open question (#197, #199, #200), are right. **None of this proposes a parameter.**

## Correction, 2026-12-31, 23:55: the viscosities used above read too low
Written by Claude, for the author to check. `velcheck-transport` showed (its README, sections 4.3 and 4.4; a second code agrees) that V-1's estimator, which gave every M1 viscosity above, reads 10 % (45 °C)
to 60 % (−20 °C) too low. `corrected_eta.py` repeats test 1 with its best values:

| T / °C | 45 | 25 | 10 | −5 | −20 | constant? |
|---|---|---|---|---|---|---|
| η, model / measured | 2.5 | 3.1 | 4.2 | 5.6 | 11.5 | **no**: χ² 26 for 4 |
| shift from η, K | −42(5) | −40(3) | −40(3) | −37(2) | −38(4) | **yes**: −38.8(1.4), χ² 1.4 for 4 (before: 10.3) |
| shift from σ, K (unchanged) | −29(12) | −32(6) | −31(2) | −34(2) | −31(1) | yes: −31.8(8) |

- **Stands, and stronger:** no constant factor, so no wrong clock, mass or prefactor. One temperature shift, or one energy scale (1.160(7), χ² 0.8 for 4), now describes the viscosity very well.
- **Withdrawn: "viscosity and conductivity give the same shift".** They differ by 7 K, about 4 standard errors. The agreement at 31 K was partly made by the low viscosities.
- **What I missed:** H11 and H13 were "excluded" because η and σ agreed. As causes of the *main* error they stay excluded, since the correction makes the error larger. But the analysis did have a real error
  of up to a factor 2.5, and my tests did not see it. It hid a part of the model's error.
- Not recomputed: test 5 (EMC 2.77 → 3.5 against a prediction of 2.4: the cohesion slope then explains 70 % of the log gap, not 86 %), and the Stokes-Einstein numbers. The outside value for DMC, 1.37(30), is
  itself a published estimate whose method I did not check for the same weakness.
