# 2026-12-31 — R1's q′ fitted again with the self-induced dipoles inside the fit: a candidate

- **Status: CANDIDATE.** The author has not approved a change of q′. Nothing here is adopted, and no value goes into a template or into
  ucmd-builder. The study prepares the decision asked for in [the study before it](../2026-12-31_r1-conformers-pairs/README.md) §8 (PR #197).
- **Written by Claude, for the author to check.**
- **§1 to §5 were committed before any refitted charge was computed.** Results: §6. The question to the author: §7.

## 1. Question

R1's q′ are RESP charges: alone, they reproduce the QM potential of the molecule. In the model the molecule then also polarizes its own Drude
particles, and these dipoles weaken it. #197 found that R1's molecules act with only 69 to 87 % of their QM potential, and called this a defect of
the parametrization by its rule. **Do charges that are fitted together with these self-dipoles repair it, without other damage?**

**Judged by quantum chemistry only:** ESP, dipoles, conformers, SAPT2+ pairs. Under ADR 0027 the experiment is held-out validation, so the author should
choose the way of fitting without seeing which one comes closer to experiment.
- This study does not compute or estimate, from the new charges, step 0's heat of vaporization or any other quantity that is compared with experiment. The
  step 0 arm runs after the decision.
- **One leak, already there:** #197 §7.4 estimates how ΔH_vap at fixed structure moves if the self-dipoles are taken out of R1. That is a related
  model, not this candidate, but it hints at the direction. It is not used here, neither in the readings nor in the recommendation.
- **Correction to the line above, added after the results:** that estimate is not only a "related model". It describes option C of §7, which was added after the
  plan. So C is not chosen blind: a reader of #197 §7.4 has already seen an estimate for it at fixed structure. For the candidate and for B2 no such number exists.

**Known when this was written:** #197's results, among them its diagnostic with the molecules' own field switched off (ρ of R1: 1.02 EMC, 1.02 DMC,
0.69 EC). The candidate should land near these pair values. So the pair reading is not a blind prediction; the ESP and dipole reading is.

## 2. Method: one change to POL-R1 §2.2

Everything stays as in [POL-R1 §2.2](../../docs/design/POL-R1-qm-inputs.md) and `tools/qm/pol_r1_params.py`: the stored ESP points and shells, the restraints
(stage 1 a = 0.0005 on heavy atoms; stage 2 a = 0.001 on CH₂/CH₃ carbons; b = 0.1), the equivalence classes, the conformers (EMC jointly over cc-g and cc-t, the
others their lowest minimum), the stages, PF₆⁻ without restraint. **The one change is the potential of the model:**

    RESP now:   V(p) = Σ_i q′_i / |p − r_i|
    candidate:  V(p) = Σ_i q′_i / |p − r_i| + Σ_k μ_k · (p − r_k) / |p − r_k|³      (atomic units; k: the heavy atoms)
                μ_k  = α_k [ Σ_i w_ik q′_i (r_k − r_i)/|r_k − r_i|³ + Σ_l T_kl μ_l ]

- **Rules as the engine applies them** (`system-package.md` §5.4): a permanent charge acts on a Drude particle of its own molecule with w = 0 for 1-2 and 1-3,
  0.5 for 1-4 and 1 beyond. T is the dipole tensor of S(r)/r, with Thole's S(r), a = 2.6, for all pairs of Drude particles, bonded ones too. α, a, w and the
  spring come from the built package.
- **Linear in q′:** μ = M q′, so V = (D + Y M) q′. RESP keeps its algorithm and gets another design matrix. No iteration between dipoles and charges is needed.
- **Approximation in the fit only:** point dipoles. The engine has a charge on a spring, displaced by a finite length. Every judgement in §3 uses the engine's
  own relaxed Drude particles. The difference is reported: the ESP difference on the fit points, and the shift of the charges if the fit is corrected for it once.
- Σ q′ is exact, by `round_charges`. α, K_LJ, LJ and torsions are R1's: K_LJ (SI Eq. 14) uses the QM dipole and α, not q′.
- **Species:** EC, DMC, EMC, VC, PF₆⁻. In PF₆⁻ every pair is 1-2 or 1-3, so its self-field is zero and its charges must not move.

**Tests before the fit is used:** with M = 0 the stored q′ of R1 come back; known charges come back from a synthetic potential made with their self-dipoles
(restraint off); μ = M q′ agrees with the engine's relaxed Drude particles in the limit of small charges.

## 3. What counts as success, and the readings

**Fit: the rule of #197 §4, unchanged, by sign only.** A model of the molecule has a **defect** if **both** its ESP error (at every minimum the charges were
fitted to) and its RMS dipole error over the 10 liquid snapshots are larger than those of R1's q′ alone.
- "R1's q′ alone" is the reference, as in #197. It is what a RESP fit without Drude particles achieves on these points. Comparing the candidate with *its own*
  charges alone would mean nothing: those are not supposed to reproduce the potential.
- **The refit succeeds** for a solvent if charges plus self-dipoles show no defect; **in full** if neither error is larger, **in part** if one is.
- The snapshots are not in the fit. The ESP at the fitted minima is.
- VC is judged like the solvents. PF₆⁻ is judged by "unchanged within 10⁻⁶ e".

**Is the fit well determined?** No band exists, so the numbers stand beside R1's, and the one reading compares the fit with itself:
- reported: q″ against q′ per class, largest |q|, Σ|q|; condition number of the normal matrix on the free directions with Σq fixed; the shift when the restraint
  is off; the shift between the two halves of the points (every second one); for EMC and DMC the ESP error at minima that were not in the fit; for EMC the
  difference between fits to cc-g and to cc-t alone.
- **"Ill-determined"** if the two halves of the points differ in any charge by more than the refit itself moves any charge (both as the largest |Δq|).

**Conformers: rule and limit unchanged** (2026-12-21; #197 §3): A if every conformer of EMC and DMC is kept and every gap is within 4.184 kJ/mol of M06-2X; else B. A "B"
is likely: #197 found the torsion term alone too large. So the largest miss is compared with R1's 11.6 and 11.3 kJ/mol, without a reading.

**Pairs: D3's rule unchanged** (its README §4), on the same 12 pairs each of EMC, DMC and EC, against SAPT2+/aug-cc-pVDZ. R1 runs again through this code and must
repeat #197's numbers. The LJ stays R1's, so an overbinding would not tell whether the charges or the LJ are at fault.

**What the evidence says, as a whole:**

| | condition |
|---|---|
| **for the candidate** | the refit succeeds for EC, DMC, EMC and VC, no fit is ill-determined, and no solvent reads "overbinds" |
| **against it** | the refit fails for a solvent, or a fit is ill-determined |
| **mixed** | anything else; then the parts are listed and nothing is weighed |

New pairs of BW-3 are neither read nor predicted from here.

## 4. What others do

Read for this study; what was not read is marked.
- **OPLS&Pol** (Wang & Wu 2026, npj Comput. Mater. 12, 248): takes the charges of the fixed-charge model over. SI Note 2, p. S6: "a given atomic partial charge in the CFF
  (q) is denoted as q' in the PFF". SI Table 7, p. S21: these are "RESP-derived", "computed using the Multiwfn 3.7". Main text: "RESP-derived q' values were adopted
  for molecular species". Neither text mentions the dipoles that q′ induce in their own molecule. So it does not say "we leave them out"; that is our conclusion from the
  form (w = 0.5 at 1-4, SI Eq. 7) and the origin of the charges.
- **AMBER's induced-dipole models** fit them inside. Zhao, Wei, Cieplak, Duan, Luo, J. Chem. Theory Comput. 18, 3654 (2022),
  [doi](https://doi.org/10.1021/acs.jctc.2c00230), read through PubMed Central, on the RESP of Cieplak, Caldwell and Kollman for ff02: "atomic charges are iteratively fitted to
  the effective ESP, which is the difference between the QM-derived ESPs and the ESPs generated by induced dipoles". Their own PyRESP solves it directly with
  (X + Y A⁻¹C) q = V, the same matrix form as in §2. The original paper (J. Comput. Chem. 22, 1048 (2001)) was **not** read.
- ff02 also leaves out 1-2 and 1-3 pairs (Cieplak, Dupradeau, Duan, Wang, J. Phys. Condens. Matter 21, 333102 (2009),
  [doi](https://doi.org/10.1088/0953-8984/21/33/333102)). Its form is thus close to R1's, except for the Thole-screened dipole pairs.
- **CHARMM's Drude model** fits charges and α together, to unperturbed and perturbed ESP maps, and treats 1-2 and 1-3 as we do: "interactions between induced dipoles (but
  not charge–dipole interactions) are explicitly included" (Lemkul, Huang, Roux, MacKerell, Chem. Rev. 116, 4983 (2016), [doi](https://doi.org/10.1021/acs.chemrev.5b00505)).
  That the Drude particles are relaxed in the unperturbed fit is in Anisimov et al. (J. Chem. Theory Comput. 1, 153 (2005)), which was **not** read.
- **CL&Pol** starts from the charges of its fixed-charge parent CL&P and scales the LJ (arXiv:2109.14007, read; the CL&Pol paper itself was not). OPLS&Pol
  takes its K_LJ scheme from CL&Pol (SI Note 2, p. S7).
- **A warning from PyRESP:** charges get larger, "due to the polarization effect among atoms". For adenine they reach −2.6 e, and the fit is worse than plain RESP. So growth and
  conditioning need a look here (§3).

## 5. Running

    UCMD_TOOLS=... UCMD_RUNS=... bash studies/2026-12-31_r1-qprime-selfdipoles/run.sh      # minutes on 4 threads; variables: see its header
    tools/oracle/.venv/bin/python -m pytest studies/2026-12-31_r1-qprime-selfdipoles

## 6. Results (2026-12-31)

Every number is in `result.json`; the run takes half a minute.

### 6.1 In short

- **By the rule of §3 the evidence is against the candidate as a repair.** For DMC and EMC the molecule still has both errors larger than R1's q′ alone:
  the defect became smaller, but it is still there. For EC and VC the repair works (in part: the dipole error is 0.01 D above the reference).
- **Against R1 as it is simulated today, the candidate is better in every ESP and dipole error and in all three pair sets.** It is worse in the conformers of
  DMC and EMC, except cc-t.
- **The charges do not blow up.** The largest change is 0.12 e; the condition numbers are like R1's.
- **What limits it** (§6.4): the methyl and CH₂ carbons next to an ether O. The charges of their own molecule induce up to 0.58 D in them, and equal charges
  on equivalent atoms balance that only in part.

| reading (§3) | EC | DMC | EMC | VC | PF₆⁻ |
|---|---|---|---|---|---|
| fit | succeeds in part | **fails (defect)** | **fails (defect)** | succeeds in part | unchanged, as it must be |
| well determined? | **ill-determined** | no sign of it | no sign of it | no sign of it | does not apply |
| pairs | underbinds | agrees within the band | agrees within the band | – | – |
| conformers | – | B | B | – | – |

**EC's "ill-determined" is about EC's RESP fit, not about the self-dipoles.** The two halves of the points differ by 0.083 e, the refit moves 0.045 e. But for R1's
present q′ the halves differ by even more, 0.110 e. The softest direction moves the CH₂ carbons against their hydrogens. The reading stands as written; my rule compares with
how far the refit moves and so also catches a small step in a loose fit.

### 6.2 The charges

q in e, R1 → candidate:

| | C (C=O) | O (C=O) | O (ether) | C next to O | C (CH₃ of ethyl) | H |
|---|---|---|---|---|---|---|
| EC | 0.811 → 0.856 | −0.530 → −0.573 | −0.360 → −0.393 | 0.088 → 0.100 | – | 0.065 → 0.076 |
| DMC | 0.968 → 1.024 | −0.586 → −0.656 | −0.415 → −0.476 | 0.033 → 0.092 | – | 0.064 → 0.067 |
| EMC | 0.933 → 0.909 | −0.590 → −0.642 | −0.490 → −0.468 (ethyl), −0.379 → −0.436 (methyl) | 0.388 → 0.280 (CH₂), 0.005 → 0.123 (CH₃) | −0.200 → −0.121 | OCH₃ 0.056 → 0.057, CH₂ −0.023 → 0.004, CH₃ 0.070 → 0.059 |
| VC | 0.782 → 0.827 | −0.522 → −0.561 | −0.228 → −0.262 | −0.094 → −0.079 | – | 0.192 → 0.208 |

| R1 → candidate | EC | DMC | EMC | VC |
|---|---|---|---|---|
| Σ\|q\| | +9 % | +14 % | −2 % | +7 % |
| condition number (Σq fixed, equivalent atoms equal) | 584 → 476 | 346 → 357 | 7987 → 5922 | 293 → 269 |
| restraint off moves by (e) | 0.029 → 0.031 | 0.037 → 0.065 | 0.132 → 0.101 | 0.042 → 0.044 |
| the halves of the points differ by (e) | 0.110 → 0.083 | 0.024 → 0.021 | 0.049 → 0.075 | 0.021 → 0.016 |
| fits to cc-g and cc-t alone differ by (e) | – | – | 0.070 → 0.069 | – |

- The point dipoles of the fit against the engine's finite Drude particles: 0.01 to 0.13 · 10⁻³ hartree/e RMS on the points. Correcting for it once would move the charges by at
  most 0.005 e, and by 0.0003 e for EC and VC, whose dipole reading is close.

### 6.3 The molecule, the pairs, the conformers

ESP: RMS error in 10⁻³ hartree/e and, in brackets, the factor of the model's ESP to QM's. Dipole: RMS error of the vector over 10 liquid snapshots, D.

| | ESP: q′ alone (reference) | ESP: R1 as simulated | **ESP: candidate as simulated** | dipole: reference | R1 | **candidate** |
|---|---|---|---|---|---|---|
| EC | 2.40 (0.99) | 3.79 (0.87) | **2.02 (0.99)** | 0.42 | 1.07 | **0.43** |
| DMC | 2.59 (0.92) | 5.44 (0.69) | **4.03 (0.87)** | 0.44 | 0.67 | **0.65** |
| EMC cc-g | 2.18 (0.97) | 4.49 (0.74) | **3.15 (0.93)** | 0.33 | 0.82 | **0.47** |
| EMC cc-t | 2.09 (0.95) | 5.21 (0.70) | **2.69 (0.92)** | as above | as above | as above |
| VC | 2.91 (0.98) | 4.16 (0.85) | **2.73 (0.98)** | 0.38 | 0.99 | **0.39** |

- VC, which #197 did not test, has the defect in R1 too.
- **Minima that were not in the fit** (DMC cis-trans, four of EMC): R1 4.26 to 6.04, candidate 2.33 to 3.60, reference 1.99 to 2.59. So the gain carries over.

**Pairs, by D3's rule** (kJ/mol per pair). R1 repeats #197's numbers exactly.

| | SAPT2+ | R1 | ρ | candidate | ρ | band | reading |
|---|---|---|---|---|---|---|---|
| EMC | −9.11 | −8.12 | 0.891 ± 0.066 | −9.24 | **1.015 ± 0.054** | 0.108 | **agrees within the band** |
| DMC | −8.27 | −7.15 | 0.865 ± 0.062 | −8.31 | **1.004 ± 0.050** | 0.100 | **agrees within the band** (R1: underbinds) |
| EC | −8.54 | −4.84 | 0.567 ± 0.136 | −6.02 | **0.706 ± 0.075** | 0.151 | **underbinds** (as R1) |

- The response stays negative in every pair (largest −0.079 kJ/mol). The LJ is R1's in both columns.
- A mean that agrees is not proof of right parts: the LJ still carries what the point charges miss at contact, as in #197 §7.3.

**Conformers: B for both, as expected.** Every conformer is kept. Miss in kJ/mol, model minus M06-2X:

| | DMC cis-trans | EMC cc-t | ct-methyl-trans-g | tc-ethyl-trans-g | tc-ethyl-trans-t | ct-methyl-trans-t |
|---|---|---|---|---|---|---|
| R1 | +11.3 | −5.1 | +11.6 | +10.3 | +7.0 | +5.7 |
| candidate | +13.3 | −3.1 | **+14.8** | +13.0 | +10.8 | +11.6 |

The stronger charges raise the permanent Coulomb part of the cis-trans gaps by 2.2 to 6.0 kJ/mol. The torsion term alone already overshoots QM (#197 §7.2). An R1-t fit would
start from whichever charges are chosen.

### 6.4 Backward section: why the refit is not a full repair

Added after the results above; diagnostics, no readings. Point dipoles; ESP in 10⁻³ hartree/e on the fit points, dipole in D over the snapshots.

| | DMC ESP | DMC dipole | EMC ESP (cc-g / cc-t) | EMC dipole |
|---|---|---|---|---|
| reference: q′ alone | 2.59 | 0.44 | 2.18 / 2.09 | 0.33 |
| the refit | 4.10 | 0.66 | 3.17 / 2.73 | 0.47 |
| … its stage 1, equivalent CH₃ and CH₂ atoms not yet equal | 1.66 | not computed | 2.35 / 2.11 | not computed |
| … in one stage without restraint: the least ESP error that any charges reach | 2.80 | 0.37 | 2.84 / 2.54 | 0.39 |
| … if only 1-4 pairs acted | 4.28 | 0.70 | 3.97 / 3.32 | 0.54 |
| … if only 1-5 pairs and beyond acted | 2.58 | 0.44 | 3.17 / 2.18 | 0.34 |

- **DMC: mostly RESP's two stages.** Stage 1 balances the methyl carbon's self-dipole (0.58 D) by unequal hydrogens. Stage 2 makes them equal, but keeps all other charges frozen
  at values that relied on the inequality. In one stage the ESP error is 2.80, a little above the reference, and the dipole error is below it.
- **EMC: mostly the form of the model.** With equal charges on equivalent atoms, no charges bring the ESP error over the two minima down to that of q′ alone.
- **Which pairs:** in DMC the 1-4 pairs do all the damage; without them the error is that of the reference. In EMC both classes do; the dipole error comes from the
  1-4 pairs. By the topology these are the two other oxygens acting on the carbon three bonds away, at half weight and without Thole screening (inference).
- EC and VC do not have this problem: one stage or two makes no difference (2.02 and 2.01; 2.73 and 2.72).

A fit in one stage was **not** made a second candidate. Choosing the scheme after seeing the result would be fitting the method to the test; it needs its own plan.

## 7. Question for the author

**What shall R1's charges be, given that the molecule polarizes itself?** The Li⁺ fit made on 2026-12-31 stays provisional, and L5/L6 stay unopened, until this is decided.

| | A. keep q′ | B. the candidate | B2. refit in one stage | C. no field of a molecule's own charges on its own Drude particles |
|---|---|---|---|---|
| what changes | nothing | q′ of EC, DMC, EMC, VC | q′, by another RESP scheme | the form of the model; q′ stay |
| isolated molecule against QM | defect in all four solvents; 69 to 87 % of the QM potential | defect in DMC and EMC, smaller than in A; 87 to 99 % | diagnostic only: better than B; EMC would still have both errors larger than the reference | equal to the reference by construction: 92 to 99 % |
| pairs, ρ (EMC, DMC, EC) | 0.89, 0.87, 0.57 | 1.02, 1.00, 0.71 | not computed | 1.02, 1.02, 0.69 (#197's diagnostic, no reading) |
| conformers, largest miss | 11.6 | 14.8 | not computed | about R1's (#197: the induction part of its gaps is at most 0.5) |
| who does it like this | OPLS&Pol, by our reading (§4) | AMBER ff02, PyRESP | – | AMOEBA, for a molecule that is one polarization group¹ |
| needs | nothing | nothing beyond this study | a plan with its own readings | a spec change (§5.4), the engine and the oracle, its own study; R0 keeps the published form |
| repeated afterwards | nothing | Li⁺ fit, R1-t's fit (its QM scans stay valid), step 0's R1 arm | the same | the same: the q′ stay, but the energies change |

¹ Ren, Wu, Ponder, J. Chem. Theory Comput. 7, 3143 (2011), [doi](https://doi.org/10.1021/ct200304d), read through PubMed Central: "For a small molecule consisting of a single polarization
group, such as water or ammonia, permanent atomic multipoles do not polarize sites within the same molecule, while "mutual" induction occurs among all polarizable sites".

**Recommendation (Claude's):** do not adopt the candidate as a repair; it misses the criterion set before the run. **Plan C as the next study**, because it removes the cause instead of
compensating it: the isolated molecule is then, by construction, as good as point charges make it. Its price is a departure from the published form. If the form shall stay as published, B is better than A in
every ESP, dipole and pair number here, and the conformers are R1-t's task in any case; then B2 deserves a plan first, because of DMC.

This rests on quantum chemistry only. How each option moves ΔH_vap was not computed here and not used. For C an estimate exists in #197 §7.4 (§1, correction).

## 8. Checks and limits

- `test_refit.py`: known charges come back from a potential made by the engine's own model (small charges, relaxed finite Drude particles, two conformers at once), and to 10⁻⁸ e from
  the linear one; M agrees with OpenMM's relaxed Drude particles; without self-dipoles the changed RESP function gives the same bits as before. The fit stops if it does not
  give back R1's stored q′ of all five species; it did for all. The candidate's packages differ from R1's in the charges only.
- **Changed outside this folder:** `resp_stage` and `resp_two_stage` in `tools/qm/pol_r1_common.py` take an optional design matrix. Without it nothing changes.
- **After the plan:** §6.4 with `refit.py limits`; option C's row in §7 and its source. Method, readings and candidate are as planned in §2 and §3. A second run gave the same
  numbers.
- **Not checked:** clusters with Li⁺; PF₆⁻ with a neighbour; pairs of VC (no QM pairs in git); whether the minima move under other torsions; 12 pairs per solvent, cut from M1 liquids, are all
  there is.
- The candidate's charges are in `result.json` for review, marked "CANDIDATE". They are in no template and no parameter file in git.
