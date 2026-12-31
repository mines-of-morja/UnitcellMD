# 2026-12-31 R1: the Li⁺ pair fit (POL-D6), result against L1–L7

- **Question:** does route R1 (Drude model from our own QM) describe the Li⁺ binding curves within the bands of
  [POL-R1-qm-inputs.md](../../docs/design/POL-R1-qm-inputs.md) §3.5, with one shared Li⁺–O(carbonyl) pair (S) or one per solvent (P)?
- **Status:** done, **provisional: made with q′ that may change** (§5). §1–§3 were written and committed before the fit, §4–§8 after it. Written
  by Claude, for the author to check. The fitted values are candidates for the author's review, not parameters.
- **Answer: no.** S and P both miss, and so does Li⁺–F. The repulsive wall is not the first cause: the model's electrostatics of the solvent are.
- **Not blind:** #184 ran the fitter once on R1 for review ("RMS 2.7–4.6; L4 passes", 12-6, EC, EMC, DMC). So a miss was expected when
  the readings of §2 were written.

## 1. What the documents already decide

| choice | decision | where |
|---|---|---|
| charges | R1's own gas-phase q′, not the printed ones | author, 2026-12-31 |
| fit target | E_int of the model at ±1 against E_QM. That is `--target i` at q = 1 | §3.4: "Σ_i [(E_FF,i − E_QM,i)/b_i]²"; §3.3: "The force-field side is the same E_int: complex minus fragments at the same geometry, the Drude particles relaxed in each (cores fixed)" |
| the other two targets of `fit_li_pairs.py` | no choice is left for R1. `ii` is the same fit at q = 1, by construction (computed as a check). `iii` needs a C4 term, which the tool refuses with Drude particles | module docstring; tests |
| QM level | `mp2cbs-cv` + δCCSD(T)/aDZ from the three design points, so `cbs-cv` there | §3.2 |
| variants | S (EC, EMC, DMC share one σ, ε) first; P (one per solvent) if S misses a band | §3.4; "Q7 S first, P as fallback … confirm", polarizability.md §4 |
| bands L1–L4 | as written in §3.5 | "the bands stay as written", polarizability.md §4, note on Q6 (Q6 covers "the Li⁺ bands of §3.5") |
| other Li⁺ pairs (O ether, C, H, P) | Dang's Li⁺ with the geometric rule, as R0 | §3.1; Q7 |
| Li⁺–F of PF₆⁻ | fitted too, on the face motif | Q4 and row 6 of "R1 choices of #76" |
| Li⁺ Drude particle | yes, α = 0.0290 Å³ | row 3 there |
| intramolecular Thole pairs | all Drude pairs screened (`screened`) | spec 0.2.0 §5.4, `all-drude-pairs` |

The README of `fit_li_pairs.py` says "the choice is the author's" about the target. That holds for the fixed-charge control (proposal D),
where the ions run at ζ. For R1 at ±1 the design has fixed it.

## 2. Readings fixed before the fit, where the design leaves a gap

1. **PC has no curve** (it is not in the target electrolyte, `tools/qm/README.md`), so "all five solvents" cannot be tested. S is judged on
   EC, EMC, DMC and the held-out VC. If S passed, it would be reported as "passes on four of five", with a question.
2. **A variant misses L1–L4** if any of L1, L2, L3 fails on any of its solvent curves (S: VC included) or if any of the L4 differences
   that can be formed (EC − DMC, EC − EMC, VC − EC) fails.
3. **Li⁺–F is one fit of its own**, the same in S and P. Its L1–L3 are reported and do not enter the choice between S and P, which the
   design words for the solvents.
4. **L5 and L6 are looked at only if §3.4 selects a variant that meets L1–L4.** If both miss, the off-axis files and the PF₆⁻ edge and vertex
   minima are not evaluated. They stay held out for the next model.
5. **Uncertainties** come from the Jacobian, scaled by the reduced χ² (`fit_li_pairs.py`). They measure how well this form fixes σ and ε, not the
   error of the model.
6. **Solver:** the design names Levenberg–Marquardt. The tool solves the same objective exactly (it is linear in A = 4εσ¹², B = 4εσ⁶), #184.

## 3. Reported, no band

- **L7:** relaxed E_bind against MP2/aug-cc-pVTZ, and the five Li⁺(EC)ₙ(EMC)₄₋ₙ clusters against ωB97M-V (without counterpoise), with the
  caveats of [T6, stage 1b](../../docs/research/trials/T6-li-carbonyl-correction.md): the geometries are ωB97X-D/def2-SVP, and n = 4 is probably not a
  minimum.
- **Sensitivity:** the same fit with the printed q′ (SI Table 7; CL&P for PF₆⁻), everything else R1's. Information only. It does not reopen
  the choice of charges.

## 4. Result

### 4.1 Bands L1–L4

σ and ε of the fitted Li⁺–O(carbonyl) pair; in brackets one standard error (§2.5). Energies in kcal/mol, distances in Å. **Bold: missed.**

| | σ (Å) | ε (kJ/mol) | L1: error at the minimum / band | L2: RMS (≤ 1), largest (≤ 2) | L3: shift of the minimum (±0.03) |
|---|---|---|---|---|---|
| **S** | 1.639(21) | 15.7(4.2) | | | |
| EC | | | **−2.16** / 1.05 | **3.49, 5.92** | **−0.085** |
| EMC | | | **−1.45** / 0.93 | **4.16, 6.87** | **−0.082** |
| DMC | | | −0.53 / 0.91 | **4.70, 7.83** | **−0.083** |
| VC (held out) | | | **−3.15** / 0.96 | **3.33, 5.13** | **−0.086** |
| **P** | | | | | |
| EC | 1.665(46) | 12.2(6.8) | **−1.12** / 1.05 | **3.39, 6.03** | **−0.080** |
| EMC | 1.641(39) | 15.2(7.5) | **−1.31** / 0.93 | **4.16, 6.89** | **−0.083** |
| DMC | 1.622(33) | 19.1(8.6) | **−1.45** / 0.91 | **4.64, 7.72** | **−0.085** |
| VC | 1.710(53) | 7.9(4.6) | −0.79 / 0.96 | **2.69, 4.65** | **−0.075** |
| **Li⁺–F** (PF₆⁻ face) | 1.871(28) | 6.4(2.3) | −2.40 / 2.91 | **1.24, 2.12** | **−0.042** |

| L4: error of the difference (≤ 0.5) | EC − DMC | EC − EMC | VC − EC | PC − EC |
|---|---|---|---|---|
| S | **−1.63** | **−0.70** | **−0.99** | no curve |
| P | +0.33 | +0.19 | +0.33 | no curve |

- **S misses L1 (EC, EMC, VC), L2, L3 and L4. P misses L1 (EC, EMC, DMC), L2 and L3; it meets L4.** §3.4 therefore selects none.
- **L5 and L6: not evaluated.** The rule selects no variant. The coordinating session also asked during the work to keep these points unseen for the final
  q′ (#197), so there is no code for them here. Read were only two QM energies of L6's motifs, which polarizability.md §4 (row 6) quotes; no model
  was compared with them.
- **Where the fit fails, in every solvent alike:** too repulsive at −0.25 Å (by 1.1 to 1.7 in P), too attractive from −0.15 Å to the minimum (by up to 3.1), too weak
  from +0.10 Å outward (by up to 4.2). The worst point is always +1.25 Å.
- **ε is 10 to 25 times the combined Dang–OPLS value** (0.78 kJ/mol, σ 2.11 Å). The r⁻⁶ term stands in for attraction that the model lacks at long range, and pays with a
  minimum that is too deep and too short.

### 4.2 L7 (no band)

| | QM | S | P |
|---|---|---|---|
| relaxed E_bind, EC / Li–O (Å) | −48.15 / 1.761 | −55.80 / 1.676 | −54.60 / 1.681 |
| EMC | −41.92 / 1.754 | −49.22 / 1.671 | −49.09 / 1.670 |
| DMC | −41.27 / 1.758 | −47.56 / 1.675 | −48.59 / 1.673 |
| VC | −44.08 / 1.770 | −52.36 / 1.684 | −49.65 / 1.694 |
| cluster, n = 0 EC, 4 EMC / mean Li–O | −125.0 / 1.947 | −159.1 / 1.721 | −158.5 / 1.721 |
| n = 1 | −126.3 / 1.956 | −162.9 / 1.713 | −161.4 / 1.715 |
| n = 2 | −128.9 / 1.959 | −165.0 / 1.708 | −162.4 / 1.711 |
| n = 3 | −129.6 / 1.953 | −166.7 / 1.705 | −163.1 / 1.710 |
| n = 4 (probably not a minimum) | −128.1 / 1.939 | −168.0 / 1.704 | −163.4 / 1.711 |

- One solvent binds 5.6 to 8.3 kcal/mol too strongly. Four bind 34 to 40 too strongly, with Li–O about 0.23 Å too short. (#184's fixed-charge fits: 41–124.)
- The gain from exchanging EMC for EC is close to QM in P: −2.9, −4.0, −4.6 for n = 1–3 against −1.3, −3.9, −4.6.

### 4.3 Sensitivity: the printed q′ (information only)

| printed q′ (SI Table 7; PF₆⁻ CL&P) | EC | EMC | DMC | L4 (EC − DMC, EC − EMC) |
|---|---|---|---|---|
| P: L1 error; L2 RMS, largest; L3 | −4.96; 3.79, 4.71; −0.026 | −0.71; 2.43, 3.99; −0.070 | −0.96; 3.20, 5.31; −0.076 | −4.00, −4.24 |
| S: the same | −6.43; 5.21, 7.59; −0.077 | +0.33; 2.62, 4.10; −0.063 | +2.23; 4.28, 5.96; −0.056 | −8.66, −6.76 |

- **The printed charges fail as well.** They lower the RMS of EMC and DMC and raise that of EC, and they miss L4 by 4 to 9 kcal/mol. In S and for EC in P the
  fit drives ε to zero. So the choice of q′ of 2026-12-31 does not decide between pass and miss.
- Li⁺–F with CL&P's charges: L2 1.15, 1.96, L3 −0.043; a miss as well.

## 5. What the self-induced dipoles do to the Li⁺ curves

#197 found that R1's q′ alone reproduce the QM potential, and that the dipoles they then induce in their own molecule weaken it to 69–87 %. This
section was asked for after the fit, as information. It chooses nothing.

| at the QM minimum (offset 0), kcal/mol | EC | EMC | DMC | VC |
|---|---|---|---|---|
| E_int of the self-induced dipoles with Li⁺ | +3.25 | +4.15 | +4.00 | +2.92 |
| residual of P: R1 → dipoles frozen out, refitted | −1.12 → −0.34 | −1.31 → −0.42 | −1.45 → −0.60 | −0.79 → −0.13 |
| residual of S: the same | −2.16 → −0.75 | −1.45 → −0.89 | −0.53 → +0.15 | −3.15 → −1.49 |
| L2 of P (RMS, largest): R1 | 3.39, 6.03 | 4.16, 6.89 | 4.64, 7.72 | 2.69, 4.65 |
| … dipoles frozen out | 1.30, **2.08** | 1.57, **2.43** | 2.14, **3.36** | 0.81, 1.27 |
| L3 of P, dipoles frozen out | **−0.066** | **−0.068** | **−0.072** | **−0.059** |

- **Yes, the refit can be expected to help, and it will probably not be enough.** With the dipoles frozen out, 59 to 83 % of P's residual at the minimum goes and the
  RMS falls by a factor of 2.2 to 3.3. P then meets L1 and L4 everywhere. It still misses L2 for EC, EMC and DMC, and L3 for all four. S still misses L4.
- **The effect at the minimum is indirect.** There the residual is overbinding, although the missing potential weakens the binding. The dipoles take
  1.4 to 1.8 kcal/mol from the tail, the r⁻⁶ term replaces it, and overshoots at contact.
- **The model's potential at the Li⁺ position against QM's** (free geometry, where q′ were fitted):

| model / QM | EC | EMC | DMC | VC |
|---|---|---|---|---|
| +2.00 Å: q′ alone | 1.04 | 1.00 | 0.92 | 1.05 |
| +2.00 Å: with self-induced dipoles | 0.92 | 0.76 | 0.70 | 0.93 |
| minimum: q′ alone | 1.16 | 1.11 | 1.07 | 1.18 |
| minimum: with self-induced dipoles | 1.07 | 0.98 | 0.95 | 1.09 |

  At the minimum Li⁺ sits inside the solvent's electron density, where point charges overshoot the QM potential (charge penetration). That hides the loss there.
- "Frozen out" is a stand-in for refitted charges, not the refit: refitted q′ have to reproduce the same potential together with their dipoles.
- **Added when #199 was in (2026-12-31):** "frozen out" is the same model as option C of the
  [q′ study](https://github.com/mines-of-morja/UnitcellMD/pull/199) §7: q′ stay, and a molecule's own charges do not act on its own Drude particles
  (`self_polarization=False`: weight 0 inside the partner, Thole dipole pairs kept). So the rows above show what C does to the Li⁺ curves, as a diagnostic
  without a reading. #199's candidate charges (option B) were not tried on the Li⁺ curves. Li⁺–F does not change under B or C: PF₆⁻ has no field on its own
  Drude particles.

## 6. What is still missing: the solvent's answer to its own deformation

Parts of the gap at +2.00 Å (QM minus model, no pair term; there is no repulsion there). QM: 7 minutes of new B3LYP5 single points (`tail_qm.py`).

| kcal/mol | EC | EMC | DMC | VC | PF₆⁻ face |
|---|---|---|---|---|---|
| **gap** | **−2.62** | **−2.73** | **−3.10** | **−2.06** | **−3.64** |
| self-induced dipoles | −1.63 | −1.84 | −1.73 | −1.42 | 0 |
| QM potential grows in the geometry of the complex, fixed q′ follow only in part | −1.68 | −0.89 | −0.82 | −1.46 | −3.08 |
| fit of q′ | +0.58 | +0.01 | −0.65 | +0.63 | −0.05 |
| response to Li⁺ | −0.06 | −0.23 | −0.12 | −0.02 | −0.50 |
| rest (exchange, dispersion, level) | +0.16 | +0.23 | +0.23 | +0.21 | −0.01 |

- **Two terms make the gap.** The first is the inconsistency of #197. The second: in the complex C=O is longer (1.22–1.24 against 1.19–1.21 Å; the three P–F bonds next to
  Li⁺ 1.68 against 1.64 Å), the molecule's dipole grows, and charges that do not depend on the geometry cannot follow. A refit at the free geometry alone does
  not repair that. For Li⁺–F it is nearly the whole gap. Part of it may come from the two optimization levels (complex MP2/aug-cc-pVTZ, free
  B3LYP-D3/def2-SVP); this is not separated here.
- **The response to Li⁺ itself is right at long range** (within 0.25; PF₆⁻ 0.5). At contact Tang–Toennies damping cuts it to 9.4–10.4 (EC, EMC, DMC), against 21–23 of SAPT induction,
  which also holds charge transfer and exchange terms. The pair term can absorb this, see the last line of the next table.

**Is it the r⁻¹² wall?** Weighted RMS and largest deviation of separate fits per solvent. The exponential (A e^(−Br) − C/r⁶, three constants) is a diagnosis; nothing of it is implemented.

| E_rest | wall | EC | EMC | DMC | VC |
|---|---|---|---|---|---|
| R1 | r⁻¹² | 3.39, 6.03 | 4.16, 6.89 | 4.64, 7.72 | 2.69, 4.65 |
| R1 | exp | 1.77, 4.03 | 1.94, 4.18 | 2.20, 4.74 | 1.43, 3.28 |
| self-induced dipoles frozen out | r⁻¹² | 1.30, 2.08 | 1.57, 2.43 | 2.14, 3.36 | 0.81, 1.27 |
| self-induced dipoles frozen out | exp | 0.68, 1.64 | 0.64, 1.40 | 0.99, 2.17 | 0.44, 1.14 |
| … and the QM potential of the complex geometry instead of q′ | r⁻¹² | 0.32, 0.54 | 0.45, 0.77 | 0.35, 0.61 | 0.35, 0.65 |

- **Not first.** With R1 as it is, an exponential still misses L2 for every solvent. With the right electrostatics the plain 12-6 meets L1 and L2 for every
  solvent. L3 it still misses by the letter (−0.050 to −0.055), and so does the exponential there (−0.032 to −0.041); see the reference of L3 below.
- An exponential can cover the second term, but not the first. Whether it is worth a new pair form can be judged only after the refit.

**L3's reference.** The bands count from r₀, the MP2/aug-cc-pVTZ minimum. The `cbs-cv` curves that are fitted have their own minimum 0.028 Å further in (PF₆⁻ 0.038;
spline). A perfect fit would use up almost all of the ±0.03 Å, and for PF₆⁻ exceed it. The verdicts above keep r₀, by the letter. Measured from the
curves' own minima, P would still miss (−0.047 to −0.057), and Li⁺–F would pass (−0.004).

## 7. Options and questions for the author

| option | what it does | cost |
|---|---|---|
| **A. Refit q′ with the self-induced dipoles inside the fit** (#197, its question 1), then repeat this study | removes the first term; expected RMS 1–2, L2 and L3 probably still missed (§5) | no QM; the Li⁺ part is `run.sh`, about 7 minutes. #197 gives about 40 minutes for its part |
| **B. A, and q′ fitted jointly to the free and the complex geometry** | part of the second term | one SCF per species (11 to 47 s here). The charges move away from the free molecule, which every neat liquid feels |
| **C. A, and new Li⁺ curves at the free solvent's geometry** | takes the second term out of the target. The real complex is then underbound by it | new QM: the old curves took 2.2 (EC), 3.3 (DMC), 7.8 (EMC), 1.7 (VC) and 3 h (PF₆⁻), estimates of tools/qm/README.md; changes §3.3 |
| **D. A, and an exponential Li⁺ repulsion** | may cover the rest (§6: L2 met for EC, EMC, VC, DMC just missed) | a new pair form: spec, builder, engine, bridge, oracle. Its GPU cost is not measured |
| **E. Take P as it is, with the miss stated** | nothing | R1's Li⁺ would bind its shell 34–35 kcal/mol too strongly |

1. **A first?** *Recommended: yes.* The next choice between B, C and D should wait for its numbers.
2. **L3:** should it count from the minimum of the fitted `cbs-cv` curve instead of r₀? *Recommended: yes, decided before the refit is seen.* Not changed here.
3. **PC:** drop "all five solvents" from §3.4, or compute PC's curve? *Recommended: drop it; PC is not in the target electrolyte.*

## 8. Checks, limits, files

- **Parameters:** `pol_r1_params.py`, all six species. Every charge sum is exact in decimal arithmetic. The file is not committed. SHA-256 of the file used:
  `bade308cd9965a5021926f26b87aa89c2baac6e05bd5dc98cd0a1f4d236a6bf9`; of its q′ and α alone, which does not change with date and commit: `d64590525214acf7dccada09880a28e866a1437e8caf0b856772cb2a34a61eb8`.
- **Two codes:** E_int of the fitter's Drude model equals that of the `qm-pol` package read by `tools/oracle` (own SCF) on all 40 carbonate points, to 2·10⁻¹² kcal/mol.
- **Target ii** at q = 1 gives the same residuals as target i, as it must. The held-out δCCSD(T) points pass their check (EC 0.083, DMC 0.071; limit 0.1).
- **Closure of §6:** QM potential plus response at +2.00 Å gives the `cbs-cv` energy within 0.27 kcal/mol for all five partners.
- **Limits:** §5 and §6 were designed after the miss was known. The QM of §6 is B3LYP5 (def2-TZVP, response aug-cc-pVDZ), the curves are `cbs-cv`. L7's relaxed minima are the
  ones next to the QM geometry. K_LJ and the r_CoM runs do not enter here.
- **Files:** `run.sh` (everything but the QM), `r1_li.py`, `tail_qm.py`, `test_r1_li.py`; `result/r1_li_fit.json`, `result/tail_qm.json`.

```sh
UCMD_TOOLS=<checkout with the venvs> bash studies/2026-12-31_r1-li-fit/run.sh
UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh studies/2026-12-31_r1-li-fit/tail_qm.py --threads 4
tools/oracle/.venv/bin/python -m pytest studies/2026-12-31_r1-li-fit tools/abinitio
```
