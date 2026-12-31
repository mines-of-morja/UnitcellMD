# Step 4: do the errors cancel, and why? (2026-12-31)

Written by Claude, for the author to check. Numbers from the named study; row n = `pattern.md`. "Inference" = my reading, not a result.

## Every documented cancellation

| # | what looks right | the two parts | kind |
|---|---|---|---|
| 1 | density at 1 M (−0.13 % Gruber 25 °C; +1.33 % EC:EMC) | solvent too dense (+2.81 % at 0.1 M; neat EMC +2.8, DMC +2.3 %); salt takes too much room (V_φ 68 to 72 against 55.7 cm³/mol; −2.01 % at 3 M) | two model errors |
| 2 | contact pairs near SAPT2+ (EMC 1.15, DMC 1.19, EC 0.80) | DMC: Coulomb 2.5 too weak, LJ 4.1 kJ/mol too strong; EC: 7.6 too weak, 6.0 too strong; EMC: Coulomb a third of the reference, LJ about 7 too strong | two model errors, one origin |
| 3 | ΔH_vap of M0's EC (+1.7 %) | weak Coulomb part against strong LJ part, with the same LJ types that make EMC +35 % | same origin as 2 (inference) |
| 4 | M1's EC liquid (density −0.2 %, ΔH_vap +5.6 %) | contact pairs too weak on average (0.80(12)), the liquid as a whole not | not explained; pairs do not add up to the liquid |
| 5 | conductivity with ζ = 0.75 in the model it comes from | ion charges lowered to stand for missing polarization; with M1's slower solvent it no longer suffices (σ × 0.48) | a deliberate patch, taken from another solvent model |
| 6 | dipoles in the liquid | 1.14 factor raises solvent charges, ζ lowers ion charges: two opposite patches for the same missing term | model, by design |
| 7 | ΔH_vap: polar conformers | cis-trans gap 28.6 instead of 12.9 kJ/mol makes polar conformers too rare, which *lowers* the cohesion | two model errors, hides part of the excess (inference of that study) |
| 8 | R1's DMC, "in" with +2.24 kJ/mol | rests on +2.09 from dipoles that each molecule induces in itself; the molecule has only 69 to 87 % of its QM potential (#197) | inconsistent charge fit; open question to the author |
| 9 | R0's D(EMC), +8 % against the paper's | centres 5.1 K too warm, at 2 %/K about +10 to 12 % (#180) | **error of the thermostat scheme**, known |
| 10 | temperature of the centres | 1 fs step warms the slow modes by 3.4 K, the target is lowered to match (ADR 0020) | **numerical error, corrected on purpose** |
| 11 | σ (Nernst-Einstein) in old EC:EMC boxes | small box (+6 to +17 % when corrected), 1 fs bias (D +8 to +13 % too high) | **two numerical errors**, both named |
| 12 | older ΔH_vap(EMC) 53.17 | liquid 4 K warmer than the gas: −1.39 kJ/mol | **numerical error**, corrected to 54.56 |
| 13 | η at −20 °C | the integral may end too early, which hides part of the growth | analysis limit |

## Reading

**Program or model?** The four entries on the program side (9 to 12) are all temperature or step-size effects. They change D by at most 13 % and
ΔH_vap by 1.4 kJ/mol, and all were found before. The main error is 142 % and 14 kJ/mol. The large cancellations (1 to 8) are between terms
of the model, and entries 2 and 7 were found with no simulated dynamics at all: a program that moved the molecules perfectly would show them too.

**One common origin?** For entries 2 and 3, the solvent half of 1, and probably 5 and 6: yes, this is my inference.
1. The model has point charges and no polarization. At contact it misses two thirds of the electrostatic and induction energy.
2. OPLS-AA fitted its LJ terms to liquid density and heat of vaporization *with* such charges in place (general knowledge, the original papers were
   not read for this). The LJ terms then have to carry what the charges miss.
3. LigParGen keeps these LJ terms and takes new charges (1.14·CM1A-LBCC) without fitting the LJ terms again. For molecules with a large
   surface and weak charges, DMC and EMC, the attraction is then too large; for EC, with strong charges, the two errors stay close to balance.
4. The size of the molecules is held by the repulsive wall, so the density shows only + 2 to 3 % where ΔH_vap shows + 35 %. The dynamics show it in full.

Step 1 is measured by D3 and Set B. Step 3 fits the order EC / DMC / EMC but is not tested. If it is right, one gets exactly what the author sees: many
numbers look right for the wrong reason, and the error appears where nothing was fitted, in η, D and σ.

**Not from this origin:** the salt half of entry 1 (size of PF₆⁻), entry 8 (R1's own fit), entries 9 to 13.

**What would speak against it:** a neat DMC or EMC with the right ΔH_vap that is still about twice too viscous (`decisive-tests.md`).
