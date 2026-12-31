# 2026-12-31 R1: the Li⁺ pair fit (POL-D6), result against L1–L7

- **Question:** does route R1 (Drude model from our own QM) describe the Li⁺ binding curves within the bands of
  [POL-R1-qm-inputs.md](../../docs/design/POL-R1-qm-inputs.md) §3.5, with one shared Li⁺–O(carbonyl) pair (S) or one per solvent (P)?
- **Status:** §1–§3 written and committed before the fit. Written by Claude, for the author to check. No value here is a parameter.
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
