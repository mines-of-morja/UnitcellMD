# 2026-12-31 — R1's q′ fitted again with the self-induced dipoles inside the fit: a candidate

- **Status: CANDIDATE.** The author has not approved a change of q′. Nothing here is adopted, and no value goes into a template or into
  ucmd-builder. The study prepares the decision asked for in [the study before it](../2026-12-31_r1-conformers-pairs/README.md) §8 (PR #197).
- **Written by Claude, for the author to check.**
- **§1 to §5 were committed before any refitted charge was computed.** Results: §6.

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
