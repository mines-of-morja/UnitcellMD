# Step 1: every known deviation in one table (2026-12-31)

Written by Claude, for the author to check. Numbers are copied from the named source, not recomputed. "+" = the model is too high.
Data groups: rows with the same letter share runs, so they are **not** independent evidence.
**A** the 65 runs of the M1 control; **B** older M1 EC:EMC boxes; **C** neat EMC liquids (SC-1, V-1); **D** neat DMC; **E** neat EC;
**Q** single points against quantum chemistry (no dynamics, no thermostat, no time axis); **R** polarizable R0/R1; **W** water and argon controls.

## M1, fixed charges

| # | group | quantity, state | model | reference | deviation | source |
|---|---|---|---|---|---|---|
| 1 | A | density, 1 M Gruber, 45/25/10/−5/−20 °C | 1.2064 … 1.2764 g/cm³ | Gruber 2026 | +0.01/−0.13/−0.16/−0.28/−0.37 % (± 0.01 to 0.05) | M1 control §6 |
| 2 | A | thermal expansion, same | 8.70(8)·10⁻⁴/K | 9.27 | −6 % | same |
| 3 | A | viscosity, same five T | 4.53(47), 6.85(65), 10.6(1.3), 24.8(3.1), 50.4(6.8) mPa s | 1.94, 2.83, 4.02, 6.21, 10.85 | × 2.33(24), 2.42(23), 2.64(32), 4.00(50), 4.6(6) | same |
| 4 | A | conductivity, 45/25 °C | 9.47(2.13), 5.35(1.00) mS/cm | 14.99, 11.09 | × 0.63(14), 0.48(9) | same |
| 5 | A | Walden ratio (σ at the model's own η), 45/25 °C | 1.36(33), 1.09(22) | 1 | not resolved | same |
| 6 | A | order of the solvents: D(EC)/D(DMC), 25 °C, 1 M | 1.36 | 0.74 to 0.76 (EC:DMC, Uchida 2021) | **order reversed**, see README | same; Uchida SI Table S IV |
| 7 | A | ion pairing K_a, 45 to −20 °C | 0.27 to 0.09 L/mol | 0.040(12) | × 2 to 7; the trend (fewer pairs in the cold) is right | same; diagnosis §4 |
| 8 | B | density over salt, EC:EMC 3:7, 20 °C, 0.1/1/2/3 M | — | Landesfeind 2019 | +2.81/+1.33/−0.38/−2.01 % | 2026-11-27_density-concentration-M1 |
| 9 | B | dρ/dT at 1 M | −1.081·10⁻³ | −1.09·10⁻³ | right | same |
| 10 | B | viscosity, 1 M EC:EMC, 20 °C | 12.8(1.7) | 3.05 | × 4.2(6) | V-1 §6 |
| 11 | B | conductivity, 1 M EC:EMC, 20 °C | 0.26 to 0.44 S/m | 0.84 | × 0.3 to 0.5 | publication/inventory.md §3 |
| 12 | B | t₊, solvent frame, 20 °C | 0.295(23) | 0.16(10) | not resolved | 2026-12-24_m1-tplus-v2 |
| 13 | B | EC in the Li⁺ shell (1 M, 20 °C) | 0.97(1) | ≤ 2.2(1) | too few by about 1.2 | ADR 0014 |
| 14 | C | neat EMC, 25 °C: density | — | 1.0069 | +2.8 % | solvent-densities |
| 15 | C | neat EMC: heat of vaporization | 54.56(5) kJ/mol | 40.35 (derived), 40 to 41 | **+14, +35 %** | emc-dhvap-baseline |
| 16 | C | neat EMC: viscosity | 1.80(13) | 0.65 | × 2.8(2) | V-1 §6 |
| 17 | C | neat EMC: diffusion (box value) | 3.95(2)·10⁻¹⁰ m²/s | none measured found | — | emc-openmm-crosscheck |
| 18 | D | neat DMC, 25 °C: density | — | 1.0633 | +2.3 % | solvent-densities |
| 19 | D | neat DMC: heat of vaporization | 50.23(3), a lower bound | 38.0(2) | **+12.2, +32 %** | dmc-dhvap-calibration |
| 20 | E | neat EC, 39 °C (M1's EC): density; ΔH_vap | 1319.2 g/L; 64.36(5) | 1321.4; 60.96 | −0.2 %; +5.6 % | ec-opls-test; ADR 0014 |
| 21 | Q | contact pairs, model/SAPT2+: EMC, DMC, EC | 1.154(52), 1.188(99), 0.803(120) | 1 (reference itself up to 8 % weak) | + 7 to 15 % for EMC, rest within the band | m1-emc-pairs-qm, m1-dmc-ec-pairs |
| 22 | Q | cis-trans gap of DMC; largest miss EMC | 28.6; — kJ/mol | 12.9 | +15.7; +15.5 | m1-conformers-qm |
| 23 | Q | Li⁺ prefers EC over EMC by | 1.24 kcal/mol | 6.24 | −5.0 | diagnosis §5.2 |
| 24 | Q | Li–O distance in the gas phase | 1.94 to 2.04 Å | 1.75 to 1.76 | + 0.2 to 0.3 Å | same |
| 25 | A′ | vibration bands (EC ring; PF₆⁻ ν₁; C=O) | 664, 871; 683; 1604 to 1612 cm⁻¹ | 715, 893; 741; > 1700 | −2.5 to −8 % | 2026-12-08_gruber-vc-spectra |
| 26 | — | dielectric constant | never computed | — | gap | ledger |

A′: the 60 ps dense run of the older Gruber box.

## Polarizable models (no electrolyte run exists)

| # | group | quantity | model | reference | deviation |
|---|---|---|---|---|---|
| 27 | R | R0, neat EMC, D at 25 °C | 9.86(33)·10⁻¹⁰, centres 5.1 K too warm | the paper's own model value 9.15 | +8 % (no experiment) |
| 28 | R | ΔH_vap at M1's structure: R0 EMC, DMC | 47.5, 42.1 | 40.35, 38.02 | +7.1, +4.1 (#186) |
| 29 | R | the same, R1 | 45.3, 40.3 | same | +5.0, +2.2 (#186) |
| 30 | Q | R1 pairs / SAPT2+: EMC, DMC, EC | 0.89(7), 0.87(6), 0.57(14) | 1 | weak (#197) |
| 31 | Q | R1's largest conformer miss | — | 0 | 11.6 kJ/mol (#197) |
| 32 | Q | R1's molecule: share of its QM potential | 0.69 to 0.87 | 1 | the self-induced dipoles (#197, #199) |
| 33 | Q | R1's Li⁺ pairs | — | bands L1 to L4 | missed (#200) |

## What is right (a cause must leave it right)

| # | group | quantity | agreement |
|---|---|---|---|
| 34 | W | argon; SPC/Fw water η 0.661(67) mPa s | Wu 2006: 0.75; our CPU value 0.768(15) |
| 35 | E | published EC liquid reproduced (Caleman 2012) | density −0.1 %, ΔH_vap −0.8 % |
| 36 | C | our engine against plain OpenMM, neat EMC | D ratio 1.018(14) |
| 37 | A, C | temperature of the molecule centres | within 0.5 K or 2 SE in all runs used |
| 38 | A | mean pressure at the NPT volume | −14 to +6 bar, errors 2 to 16 bar |

**Independent legs.** Rows 21 to 24 contain no simulation at all. ΔH_vap (15, 19) needs energies and a temperature, but no velocity, no time
axis and no pressure tensor. D uses positions and time; η uses the pressure tensor. A and B/C are different boxes, compositions and temperatures.
Rows 1 to 7 are one set of runs and count once.
