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

## Addition, 2026-12-31, 23:45: the "common origin" is not the LJ terms alone
Written by Claude, for the author to check. The text above is unchanged. Numbers and sources: `verdicts.md`, addition of the same time.

- **Step 3 above puts the weight on the wrong half.** It says that LigParGen kept LJ terms that carry what charges miss, and so DMC and EMC attract too much. But R0 keeps the same LJ types for
  EMC, nearly unscaled (× 0.976), and is × 2.3 faster. And M1's LJ terms with R1's charges give EMC the measured density (1.006 against 1.007), D × 2.8 and 8.6 kJ/mol less ΔH_vap. The new charges are
  at least as much the origin as the old LJ terms.
- **What I now think happened** (inference): the 1.14·CM1A charges put about + 0.1 on every methyl hydrogen. In a molecule almost without a dipole this makes contacts that quantum
  chemistry charges do not make. The LJ terms, fitted with other charges, do not know about it. Both add up; nothing cancels, and the liquid is too cohesive.
- **EC is where they do cancel.** With M1's or LigParGen's charges its cohesion is about right; with RESP charges it is 9.4 kJ/mol more cohesive and 7 × slower. EC's good ΔH_vap therefore rests on charges
  that are small beside quantum chemistry's and LJ terms that are strong (inference). A new entry for the table: **EC's ΔH_vap: weak charges against strong LJ terms; model.**
- **R0 pays differently.** It scales EC-EC depth by 0.452 and EMC-EMC by 0.976. The first undoes for EC what its stronger charges would do. So R0's LJ factors are patches too, and
  "polarization" and "scaled LJ" cannot be told apart from R0 alone.
- **What still speaks for one origin:** all of it is the short-range balance of charges and LJ terms. **What speaks against a single number:** a kJ/mol from charges slows EMC 1.6 times as
  much (on a log scale) as one from LJ.
- **The sentence "What would speak against it" above was put to the test for EMC:** with ΔH_vap near the measured value the liquid is 2.9 to 3.6 × faster, against a gap of 3.5 (2.8 to 4.6) in viscosity, not still twice too slow. It
  holds. The same test for DMC's viscosity is `studies/2026-12-31_m1-dmc-sensitivity`.
- **A new entry, and the largest on the program side (23:55): the viscosity estimator against the model's error.** V-1's Green-Kubo fit reads 10 to 60 % too low (`velcheck-transport`), so M1 looked less viscous than
  it is, most of all in the cold, and η and σ seemed to ask for the same 31 K. With corrected values it is 39 and 32 K. "At most 13 %" for program errors, above, holds for D and not for η.
