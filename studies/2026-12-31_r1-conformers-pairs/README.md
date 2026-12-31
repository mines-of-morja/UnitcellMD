# 2026-12-31 — R1 and R0 against existing QM for neat EMC, DMC and EC: conformers and contact pairs

- **Label:** diagnostic at gate 1 of [forcefield-iteration.md](../../docs/design/forcefield-iteration.md) §4 and §8. No new QM, no liquid run,
  nothing is fitted and no parameter is chosen (ADR 0027).
- **Written by Claude, for the author to check.**
- **§1 to §6 were committed (e8047b1) before any R0 or R1 pair energy, conformer energy or monomer comparison was computed.** Results: §7.
  What was added to the code after that is listed in §9.

## 1. Question

On stored M1 liquid structures R1 gives a heat of vaporization of 40.26 kJ/mol for DMC (measured 38.02) and 45.34 for EMC (derived 40.35);
M1 gives 51.52 and 55.01 there (cohesion step 0, PR #186). So R1 is closer, but EMC stays 5 kJ/mol too cohesive. **Which part of R1 is
responsible?** Step 0 also found an intermolecular induction that is **positive** (DMC +2.09, EMC +1.70 kJ/mol per molecule). SAPT's
induction is negative by construction. Is R1's sign a matter of definition, or a defect?

**Known when this was written:** the numbers above; M1's conformer and pair results; that at least 86 % of the positive induction comes from
pairs (BW-3 plan, §6); R1's charges, which the author decided on 2026-12-31 to be its own gas-phase q′.

## 2. Models and inputs

| | EMC, DMC | EC |
|---|---|---|
| R0 | OPLS&Pol as published (`opls-pol`), recipes of cohesion step 0 | `recipes/ec_r0.toml` |
| R1 | our q′, α and K_LJ (`qm-pol`), recipes of cohesion step 0 | `recipes/ec_r1.toml` |
| M1 | LigParGen, 1.14·CM1A-LBCC; the control | Caleman 2012; only from set B's result |

- R0 and R1 take LJ, torsions and every other bonded term from `opls-aa-carbonates`. For EMC and DMC these are M1's; the LJ ε is scaled by
  K_LJ (0.96 to 0.98). For EC they are LigParGen's, not M1's, and K_LJ is 0.45 to 0.46.
- **QM, all in git:** `tools/qm/results/r1_minima_*.json`, `r1_snapshots_*.json`; SAPT2+/aug-cc-pVDZ of 12 pairs per solvent in the `result.json` of
  [D3](../2026-12-21_m1-emc-pairs-qm/README.md) (EMC) and [set B](../2026-12-22_m1-dmc-ec-pairs/README.md) (DMC, EC).
- **Not used:** the new pairs of BW-3. Their QM output is neither opened nor predicted from here, so that their reading stays blind.
- **Geometries:** the pairs as cut from the liquid, monomers rigid; the run folders of D3 and set B (outside git; the SHA-256 goes into the
  result).

## 3. Part 1, conformers: the rule of 2026-12-21, unchanged

[That study](../2026-12-21_m1-conformers-qm/README.md) says the check must be repeated when R1's parameters exist. Same 6 + 2 conformers, same
references (M06-2X/aug-cc-pVTZ; B3LYP-D3BJ/def2-SVP beside it), each QM geometry minimized in the model, Drude particles relaxed.

| reading | condition |
|---|---|
| A | every conformer is kept (no backbone torsion moves by more than 30°) and every gap is within 4.184 kJ/mol of M06-2X |
| B | a conformer is lost, or a gap is off by more |

Reported beside it: each gap split into torsion, permanent Coulomb (with 1-4), induction, and the rest. M1 runs through the same code and must
repeat its numbers.

**What a "B" would mean** was decided on 2026-12-21 (F2): R1-t is added if R1 fails this check. How R1-t is made (level, grid, weights, bands) is
[R1-t-torsions.md](../../docs/design/R1-t-torsions.md) §5, and stays the author's.

## 4. Part 2, pairs

**Totals: D3's rule, unchanged** (its README §4), for R0 and R1 on each solvent, by D3's own function:
- ρ = Σ E_FF / Σ E_SAPT over the 12 pairs; SE from the per-pair differences, relative to the mean SAPT energy.
- **Overbinds** if ρ − 1 > max(2 SE, 0.10); **underbinds** if 1 − ρ > max(2 SE, 0.10); otherwise **agrees within the band**.
- As in D3, an overbinding of up to about 8 % may be SAPT2+/aDZ's own error.

**Parts, reported without a band:** permanent Coulomb against elst; induction against ind; LJ against exch + disp.

**The sign of the induction.** Step 0's "induction" is E(Drude particles relaxed) − E(Drude particles on their cores), pair minus monomers. A
molecule alone already polarizes itself: its own permanent charges, at 1-4 distance (half weight) and beyond, act on its own Drude particles.
Let d⁰ be those displacements. Then, exactly,

    induction (step 0) = self-dipole term + response
    self-dipole term   = E_AB(d⁰_A, d⁰_B) − E_A(d⁰_A) − E_B(d⁰_B) − permanent Coulomb of A with B
    response           = E_AB(relaxed) − E_AB(d⁰_A, d⁰_B)

- The **self-dipole term** is the interaction of dipoles that exist before the molecules meet. It is first order and has either sign. In
  SAPT's language it belongs to elst.
- The **response** can never be positive, because the relaxed state is the minimum of the energy over all displacements. This is SAPT's ind.
- So both splits are reported: step 0's, and SAPT's (permanent + self-dipole against elst, response against ind).

| possible cause of the positive sign | test | it is the cause if |
|---|---|---|
| definition | the split above, per pair | the response is ≤ 0 everywhere and the self-dipole term carries the sign |
| wrong code or a wrong model | one atom in a uniform field (−½αE², exact) and next to a point charge (closed form); a molecule in fields of both directions; an independent NumPy model of spec §5.4 | a closed form is missed, or any response is above 10⁻⁶ kJ/mol |
| Thole-screened 1-2 and 1-3 dipole pairs | the same pairs with the molecule's own permanent field switched off, screening kept (`no_self_dipoles`) | the induction stays positive |
| LJ sites | by construction Drude particles carry no LJ; the LJ term is the same number with and without them | it is not |

**Reading, fixed now:** "definition" if every response, in all pairs and in all field cases, is ≤ 10⁻⁶ kJ/mol; else "defect", and the study
stops there.

**If it is the definition, is it harmless?** The q′ were fitted so that they alone reproduce the QM ESP of the molecule. That ESP already
contains everything the molecule does to itself. The model then adds the self-dipoles on top. Rule, by sign only, because no band exists:
- the self-dipoles are a **defect of the parametrization** for a solvent if they make **both** worse: the ESP error at the minima the charges
  were fitted to, and the RMS error of the dipole vector over the 10 liquid snapshots of `r1_snapshots_*.json`. The sizes are reported.
- **Diagnostic, no reading:** the pair energies with the molecules' own permanent field switched off. This is not a model of ours.

**One stored liquid frame per solvent** (step 0's first frame, its settings): the same split, to see how much of ΔH_vap the self-dipoles move.

## 5. Part 3, the backward table

For EMC and DMC, kJ/mol per molecule. A positive share means: this link makes the model too cohesive.

| row | how |
|---|---|
| gap | ΔH_vap at fixed structure minus target (step 0) |
| contact pairs | −(n/2) · mean(E_FF − E_SAPT), n = contact partners per molecule within D3's 0.40 nm in step 0's frames; error (n/2) · SE; the level's 8 % beside it |
| … electrostatics, induction, LJ | the same with SAPT's split; they add up to the row above |
| self-dipoles in the liquid | minus the self-dipole term of the liquid frame |
| conformers | not contained in a gap at fixed structure. Reported as a scale: Boltzmann mean of the gaps over the gas-phase minima, model minus QM |

## 6. Running

    UCMD_TOOLS=... UCMD_DATA=... UCMD_RUNS=... bash studies/2026-12-31_r1-conformers-pairs/run.sh      # variables: see its header
    tools/oracle/.venv/bin/python -m pytest studies/2026-12-31_r1-conformers-pairs

## 7. Results (2026-12-31)

Every number is in `result.json`. Mean over the pairs; ± is one SE.

### 7.1 In short

- **Conformers: R1 fails (reading B), and so does R0.** R1 is better than M1, but its largest miss is still 11.6 kJ/mol. The torsion term alone
  overshoots the QM gap, and all three charge sets add to it.
- **Contact pairs: R1 is not too strong.** It agrees with SAPT2+ for EMC and underbinds DMC and EC. **So the contact pairs do not explain why
  R1's EMC is too cohesive; they make the puzzle larger.**
- **The positive induction is a matter of definition, not of the code.** But it uncovers an inconsistency in R1's charges: the q′ alone
  already reproduce the QM potential of the molecule, and then the molecule polarizes its own Drude particles on top, which weakens it. The R1
  molecule therefore acts with only 69 to 87 % of its QM potential.
- **R1's good ΔH_vap for DMC rests on that inconsistency.** Without it, DMC would be about 4 kJ/mol or more higher (estimate, §7.4).

### 7.2 Part 1: conformers

ΔE in kJ/mol to the reference conformer; "miss" is model minus M06-2X/aug-cc-pVTZ. Every conformer is kept (largest torsion change 4.6°). M1
repeats its old numbers.

| | QM | M1 | R0 | R1 | M1 miss | R0 miss | R1 miss |
|---|---|---|---|---|---|---|---|
| DMC cis-trans | 12.9 | 28.6 | 25.8 | 24.2 | +15.7 | +12.9 | **+11.3** |
| EMC cc-t | 0.2 | −7.9 | −6.6 | −4.9 | −8.1 | −6.7 | **−5.1** |
| EMC ct-methyl-trans-g | 12.6 | 28.1 | 25.3 | 24.2 | +15.5 | +12.7 | **+11.6** |
| EMC tc-ethyl-trans-g | 14.1 | 27.8 | 26.4 | 24.4 | +13.6 | +12.2 | **+10.3** |
| EMC tc-ethyl-trans-t | 12.6 | 21.1 | 19.6 | 19.6 | +8.5 | +7.0 | **+7.0** |
| EMC ct-methyl-trans-t | 13.3 | 19.6 | 18.5 | 18.9 | +6.3 | +5.3 | **+5.7** |

**Reading B for R0 and R1:** every gap is off by more than 4.184 kJ/mol. Where R1's gaps come from:

| R1 | torsion | permanent Coulomb | induction | rest | sum | QM |
|---|---|---|---|---|---|---|
| DMC cis-trans | +19.5 | +4.7 | 0.0 | 0.0 | 24.2 | 12.9 |
| EMC ct-methyl-trans-g | +19.5 | +4.6 | +0.3 | −0.2 | 24.2 | 12.6 |
| EMC cc-t | +2.6 | −5.3 | −0.5 | −1.7 | −4.9 | 0.2 |

- **Cis-trans:** R1's charges halve M1's Coulomb part (9.2 → 4.7). But the torsion term alone is 6.6 kJ/mol above the whole QM gap. Charges could
  repair this only if the Coulomb part became −6.6; the three sets give +9.2, +6.3 and +4.7.
- **cc-t against cc-g:** the miss sits in the Coulomb term with its 1-4 pairs, as in M1.

**What it means for the question of new torsions** (nothing is decided here):
- F2 made R1-t conditional on this check. The condition is met.
- The QM scans do not depend on the force field. **The fit does:** it subtracts R1's own electrostatics, self-dipoles included. If the q′ change
  after §7.3, a fit made before has to be repeated.
- The six questions of [R1-t-torsions.md](../../docs/design/R1-t-torsions.md) §5 stay open.

### 7.3 Part 2: pairs

**Totals, by D3's rule** (kJ/mol per pair):

| | model | SAPT2+ | difference | ρ | band | reading |
|---|---|---|---|---|---|---|
| EMC, M1 (D3) | −10.51 | −9.11 | −1.40 ± 0.47 | 1.154 ± 0.052 | 0.103 | overbinds |
| EMC, R0 | −8.54 | −9.11 | +0.57 ± 0.64 | 0.938 ± 0.070 | 0.140 | agrees within the band |
| **EMC, R1** | −8.12 | −9.11 | +0.99 ± 0.60 | 0.891 ± 0.066 | 0.132 | **agrees within the band** |
| DMC, M1 (set B) | −9.82 | −8.27 | −1.55 ± 0.82 | 1.188 ± 0.099 | 0.197 | agrees within the band |
| DMC, R0 | −7.81 | −8.27 | +0.46 ± 0.45 | 0.944 ± 0.054 | 0.109 | agrees within the band |
| **DMC, R1** | −7.15 | −8.27 | +1.12 ± 0.51 | 0.865 ± 0.062 | 0.123 | **underbinds** (0.135 against 0.123, narrow) |
| EC, R0 | −7.18 | −8.54 | +1.36 ± 0.53 | 0.841 ± 0.063 | 0.125 | underbinds |
| **EC, R1** | −4.84 | −8.54 | +3.70 ± 1.16 | 0.567 ± 0.136 | 0.272 | **underbinds** |

SAPT2+/aDZ itself underbinds by up to about 8 % (D3 §4), so R1's true deficit is, if anything, larger.

**Parts** (means; reported without a band):

| | EMC R0 | EMC R1 | DMC R0 | DMC R1 | EC R0 | EC R1 |
|---|---|---|---|---|---|---|
| permanent Coulomb | −1.75 | −1.17 | −3.40 | −2.60 | −5.25 | −3.15 |
| self-dipole term | +1.26 | +0.95 | +1.30 | +1.05 | +1.15 | +0.76 |
| *SAPT elst* | *−6.43* | *−6.43* | *−5.46* | *−5.46* | *−7.56* | *−7.56* |
| response | −0.56 | −0.41 | −0.63 | −0.48 | −1.72 | −1.05 |
| *SAPT ind* | *−1.91* | *−1.91* | *−1.61* | *−1.61* | *−3.15* | *−3.15* |
| induction as in step 0 (sum of the two) | +0.70 | +0.54 | +0.67 | +0.57 | −0.57 | −0.30 |
| LJ | −7.49 | −7.48 | −5.08 | −5.12 | −1.36 | −1.39 |
| *SAPT exch + disp* | *−0.77* | *−0.77* | *−1.20* | *−1.20* | *+2.18* | *+2.18* |

- The pattern of D3 and set B stays: the LJ carries what the point charges miss at contact (charge penetration). It names no faulty term.
- **The response is 22 to 55 % of SAPT's ind.** Part of that is not polarization: SAPT's ind at contact also holds charge transfer and exchange
  terms (general knowledge about SAPT, not measured here).

**Why the induction comes out positive.** Reading by the rule of §4: **"definition".**

| cause | result |
|---|---|
| definition | **yes.** The response is negative in all 72 pairs (largest −0.058 kJ/mol). The self-dipole term is positive on average for every solvent and model |
| wrong code or model | no. The closed forms are met (field: 10⁻⁹ relative). The NumPy model gives the same induction on all 72 pairs within 2·10⁻¹⁰ kJ/mol. The response is negative in every field case |
| Thole-screened 1-2, 1-3 pairs | no. With the molecule's own permanent field off and the screening kept, the induction is negative in all 72 pairs (largest −0.083) |
| LJ sites | no, by construction |

- **The analytic case:** a molecule in a field E has, by step 0's definition, the induction −μ⁰·E − ½E·A·E, with μ⁰ the dipole it induced in itself. The
  first term changes sign with the field. R1's EMC at 1 V/nm gives between −0.94 and +0.43 kJ/mol for the six field directions; its response is
  −0.26 to −0.46 for all of them.
- **It fits BW-3's finding** that the positive induction is a pair effect: the energy between frozen dipoles and charges is exactly a sum over pairs.
- **Totals are not affected.** Step 0's energies and ΔH_vap are right for the model as it is written. Only the name of the term misleads.

**Is it harmless? No, by the rule of §4.** ESP: RMS error in 10⁻³ hartree/e and, in brackets, the factor of the model's ESP to QM's. Dipole: RMS
error of the vector over 10 liquid snapshots, D.

| | ESP, q′ alone | ESP, with self-dipoles | dipole, q′ alone | dipole, with self-dipoles | rule |
|---|---|---|---|---|---|
| EMC R1 (cc-g / cc-t) | 2.18 / 2.09 (0.97 / 0.95) | 4.49 / 5.21 (**0.74 / 0.70**) | 0.33 | 0.82 | **defect** |
| DMC R1 | 2.59 (0.92) | 5.44 (**0.69**) | 0.44 | 0.67 | **defect** |
| EC R1 | 2.40 (0.99) | 3.79 (**0.87**) | 0.42 | 1.07 | **defect** |
| EMC R0 (cc-g / cc-t) | 3.22 / 2.83 (1.13 / 1.12) | 4.13 / 4.24 (0.86 / 0.84) | 0.30 | 0.65 | defect |
| DMC R0 | 2.67 (1.05) | 4.65 (0.80) | 0.40 | 0.60 | defect |
| EC R0 | 7.54 (1.27) | 4.03 (1.13) | 1.23 | 0.45 | **no defect** |

- **What happens:** the RESP fit makes q′ alone reproduce the QM potential of the molecule. The model then lets q′ polarize the molecule's own Drude
  particles, and these dipoles oppose the field that made them. The molecule that the model simulates is weaker than the one that was fitted.
- **It comes from the published form.** OPLS&Pol fits RESP charges and keeps the 1-4 and longer pairs in the polarization (SI Note 2), so R0 has it
  too. Its EC is the exception: the printed charges are 1.27 times too strong (research/r1-misses), and the self-dipoles take much of that back.
- **Size in the pairs.** With the molecules' own field switched off (a diagnostic, not a model, no reading), ρ of R1 becomes 1.02 ± 0.05 (EMC),
  1.02 ± 0.04 (DMC) and 0.69 ± 0.08 (EC).
- **This bears on the [decision of 2026-12-31](../../docs/decisions/author-2026-12-31.md)** that R1 keeps its own q′. It does not reopen the choice between
  R1's and the printed charges; it asks how R1's own are fitted (§8). That record says the Li⁺ fit can run now. It would absorb this inconsistency
  (inference).

### 7.4 Part 3: backward section

kJ/mol per molecule. Positive: the link makes R1 too cohesive.

| R1 | EMC | DMC | what the error covers |
|---|---|---|---|
| **gap in ΔH_vap** at fixed M1 structure (step 0) | **+4.99** | **+2.24** | the target of EMC is derived, not measured |
| contact pairs, total | **−4.3 ± 2.6** | **−5.0 ± 2.3** | SE of 12 pairs; if SAPT2+ underbinds by its full 8 %, 3.2 and 3.0 more negative |
| … charges with self-dipoles against elst | −27.1 ± 4.2 | −17.6 ± 3.5 | not a share of its own: contact terms compensate |
| … induction (response) against ind | −6.5 ± 0.8 | −5.1 ± 0.9 | the same |
| … LJ against exch + disp | +29.3 ± 4.5 | +17.7 ± 3.0 | the same |
| self-dipoles, whole liquid | −3.3 | −3.7 | one frame |
| conformers | not in this gap; scale −4.0 | not in this gap; scale −0.1 | gas-phase minima only |
| **left for what was not tested** (gap minus contact pairs) | **+9.3 ± 2.6** | **+7.3 ± 2.3** | SE of the pairs only |

- **Answer to the question of §1:** none of the tested parts explains EMC's excess. R1's contact pairs are not too strong;
  their mean lies on the weak side. What is left is outside this study: pairs beyond contact, the many-body energy, and the structure of the liquid, which here is M1's.
- **The two errors hide each other.** The self-dipoles lower R1's ΔH_vap by 3.3 (EMC) and 3.7 (DMC). Taking them out at this structure gives about
  48.6 and 44.0 kJ/mol, and somewhat more, because the response grows without them (in all 36 R1 pairs). This is an estimate, not a run. DMC would
  then leave the 3 kJ/mol allowance that it passed in step 0.
- **R0** is in `result.json`: gaps +7.11 and +4.08, contact pairs −2.5 ± 2.8 and −2.1 ± 2.0.

**The one next test, for both solvents: fit R1's q′ again on the same stored QM potential, with the self-dipoles inside the fit,** then repeat this study
and step 0's R1 arm. No new QM; about 40 minutes of CPU, mostly step 0. It needs the author's yes, because it replaces decided charges.
- Both pair sets agree by D3's rule, and ΔH_vap rises by 3 kJ/mol or more: R1's contact pairs are right, and the excess lies beyond them.
- They overbind by D3's rule: the LJ of the linear carbonates is too strong at contact once the charges are right.

## 8. Questions for the author

1. **Shall R1's q′ be fitted with the self-dipoles included?** Recommended, before the Li⁺ fit, before R1-t and before any R1 liquid run, because all three
   depend on it. The form of the model and the spec stay as they are.
2. **Or keep q′ as they are,** as OPLS&Pol does, and accept a molecule with 69 to 87 % of its QM potential? Then R1's "in" for DMC should carry this note.
3. **R1-t:** F2's condition is met. Start the QM scans now, since they do not depend on question 1?

## 9. Checks, limits, and what changed after the plan

- **Checks:** M1's pair energies of EMC and DMC repeat D3's and set B's files to 10⁻¹⁴ kJ/mol; its conformer gaps repeat the old study; the liquid frame repeats step 0's terms;
  the contact partners (8.7 and 9.0) are BW-3's; bonded terms cancel to 3·10⁻¹⁴ kJ/mol in the pairs.
- **Changed after the plan, no rule touched:** the check of the atom order ignores H–H pairs (they come within 0.17 nm in a methyl group, and stopped the
  first run before any pair energy). Added: the NumPy induction on every pair; the last row of §7.4.
- **M1's structures:** all pairs and frames come from M1's liquid (EC: M0's). They suit M1 best, so another model looks weaker on them than in its own
  liquid.
- **12 pairs per solvent,** contact only, rigid. The pairs weight molecules with few partners more (BW-3, §2).
- **R0's ESP comparison** uses the minima of R1's fit; the paper does not say which conformers it used.
- **Not read:** any QM output of BW-3. **Not tested:** anything in an R1 liquid.
