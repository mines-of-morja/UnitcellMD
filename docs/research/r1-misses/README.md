# Why R1 misses the bands for q′ and for the carbonyl polarizabilities

- **What:** diagnosis of the two recorded misses of route R1 (task POL-D6): the charges q′ of EC, DMC and EMC against SI Table 7 of
  OPLS&Pol (Wang & Wu 2026), and the atomic α against its SI Table 9. Bands: [POL-R1-qm-inputs.md](../../design/POL-R1-qm-inputs.md) §6;
  misses: [polarizability.md](../../design/polarizability.md) §4, "Note on Q6".
- **Status:** 2026-12-31, written by Claude, for the author to check. No band and no parameter is changed here.
- **Builds on #188** for the B3LYP variant, the field step and finite field against CPKS. These are not repeated.
- **Files:** [causes.md](causes.md) (possible causes and the test that would refute each, written before the computation; additions are
  marked), `diagnose.py` → `result.json` (every number below), `probe_qm.py` → `probe_qm.json` (10 min of new QM), tests.

## 1. Short answer

- **q′: EC's printed charges describe a more strongly polarized molecule than ours.** On the gas-phase ESP that the paper names, they do
  not fit: they give a potential 1.27 times ours. On an ESP computed in a continuum solvent (water) they fit as well as our own fit.
  The paper does not mention a solvent. That it used one is our inference.
- **For DMC and EMC this is not shown.** By the rule fixed before the runs, "the charges of a molecule in a medium" is supported for EC only.
  DMC and EMC are inconclusive. In water our charges come closer to the printed ones for all three, but only DMC enters the band. EMC's
  miss halves and stays (0.074 / 0.033 e), so a medium alone does not explain EMC.
- **α: the band asks for more than the data determine.** The molecular α agrees (≤ 0.4 %). How it is split between the carbonyl C and the
  O atoms is almost invisible in every observable we have. Both splits describe the QM about equally well, or equally badly.
- **For the Li⁺ fit, the charges matter and the split of α hardly does** (§5).

## 2. Causes and verdicts

| cause | test | verdict |
|---|---|---|
| **q′** | | |
| transcription, labels, core/Drude split | Table 7 read again; q′ is the charge before the split (SI Eq. 11) | refuted |
| B3LYP variant | #188: charges move by < 0.001 e | refuted |
| restraint, stages, equivalences, radii, single shells, conformer | 38 (EC), 42 (DMC), 52 (EMC) fits on the stored ESPs | refuted as the sole cause: none meets the band |
| point density | 6 instead of 1 point per Å², same wavefunction | contributes, not the sole cause (§3) |
| geometry without D3 | EC optimized again without D3 | refuted for EC: 0.005 Å RMSD, charges move by 0.0025 e. Not run for DMC, EMC |
| fit does not determine the charges | eigenvectors of the ESP matrix | EC: refuted. DMC: supported. EMC: in part |
| **another ESP: polarized by a medium** | dipoles; ESP in C-PCM water | **supported for EC; inconclusive for DMC and EMC** |
| basis or functional of the ESP beyond B3LYP | only dipoles compared: 5.35 D (B3LYP5/def2-TZVP), 5.44 D (M06-2X/aug-cc-pVTZ) | untested; would have to add 27 % |
| **α** | | |
| transcription, units, lumping of H | Table 9 read again; Σα = A | refuted |
| QM level, field step | A within 0.4 % of Table 9 while the split is off by 30 % | refuted |
| choice of geometries | ten snapshots each | refuted: the closest snapshot still has the carbonyl C at −27, −25, −29 % (EC, DMC, EMC) |
| free-atom α | the C:O ratio would have to be 4.2 instead of 2.37 (at most 2.6 over the field directions) | refuted |
| volume exponent; H fixed at the printed 0.134 Å³ | exponents 0, ½, 1, 4/3 | refuted: none meets the band |
| **not determined by observables** | molecular tensors; response of EC to fields and charges | **supported** |
| another partition scheme in the paper | the paper names none | untested, plausible (§4) |

## 3. Charges

| | EC | DMC | EMC |
|---|---|---|---|
| R1 against Table 7: max / RMS (e); band 0.05 / 0.03 | 0.116 / 0.073 | 0.103 / 0.044 | 0.149 / 0.064 |
| closest of all gas-phase fits | 0.107 / 0.054 | 0.056 / 0.028 | 0.135 / 0.054 |
| ESP error of the printed q′ / of our fit, gas phase | **3.14** | 1.03 | 1.35 (cc-g), 1.36 (cc-t) |
| printed ESP / our ESP, best factor, gas phase | **1.27** | 1.05 | 1.13, 1.12 |
| the same two in C-PCM water | 1.03; 1.01 | 1.03; 0.92 | 1.03; 0.97 (cc-g) |
| dipole: printed q′ / QM gas / QM water (D) | 6.93 / 5.35 / 6.81 | 0.24 / 0.48 / 0.67 | 0.56 / 0.46 / 0.64 (cc-g) |
| **rule of causes.md** | **supported** | **inconclusive** | **inconclusive** |
| *one conformer, our RESP against Table 7:* | *the only one* | *cis-cis* | *cc-g* |
| gas phase, 1 point per Å² | 0.116 / 0.073 | 0.103 / 0.044 | 0.239 / 0.103 |
| gas phase, 6 points per Å² | 0.106 / 0.060 | 0.063 / 0.031 | 0.152 / 0.061 |
| water, 1 point per Å² | 0.066 / 0.037 | 0.024 / 0.010 | 0.221 / 0.084 |
| water, 6 points per Å² | 0.053 / 0.028 | **0.016 / 0.007** (in band) | 0.074 / 0.033 |

**Conformers.** Every run in water used one conformer, the lowest minimum, so nothing was weighted: EC's only one, DMC cis-cis, EMC cc-g. R1's own
EMC charges (first row) come from one fit to cc-g and cc-t, 0.04 kcal/mol apart. There every ESP point counts the same (875 and 899 points), which
is nearly equal weight, not Boltzmann weight. cc-t was not run in water, so there is no water value for that joint fit.

- **The paper's own tables show the same for EC.** On our ten snapshots the printed q′ give 7.11 D. Table 9 prints 6.04 ± 0.18 D, and our
  QM gives 5.91 D. So Table 7 and Table 9 do not describe the same isolated molecule.
- **EC's miss is not a soft direction of the fit.** One direction, which 10 % more ESP error fixes to ±0.012 e, is off by 0.077 e.
- **DMC's miss is one.** It is mostly 0.18 e along "carbonyl C against its O atoms", which 10 % more ESP error leaves free by ±0.19 e.
  The gas-phase ESP cannot tell the two sets apart. EMC lies between.
- **The rule of causes.md, by the letter:** supported if the error ratio in water is ≤ 1.5 and the dipoles agree within 5 %. EC: 1.03 and 2 %.
  DMC and EMC meet the ratio (1.03 each) but not the dipole: DMC's printed q′ give 64 % less than the QM, EMC's 14 % less.
- **What this weakens.** "The printed charges look like those of a molecule in a medium" holds for EC. As a statement on all three it is not
  supported:
  - DMC and EMC met the ratio in the gas phase already (1.03 and 1.35), so for them this half of the rule does not tell the two cases apart.
  - Water moves DMC's QM dipole away from the printed one. EMC's printed dipole lies between gas and water. Both dipoles are small, which makes
    a 5 % test hard to meet; the rule was not changed for that.
  - In favour: EMC's error ratio falls from 1.35 to 1.03, and at 6 points its charges come closer than any of the 52 gas-phase fits. Its carbonyl C is
    still 0.074 e too low and the ethyl CH₂ carbon 0.063 e. At 1 point per Å² water hardly helps EMC, because of the
    restraint: made six times weaker, it gives 0.074 / 0.034 e there too. (EC at that setting: 0.044 / 0.023 e, in the band. Tried after the
    result was known; it settles nothing.)
- **Point density.** R1's restraint is not divided by the number of points. At 6 points per Å² it is six times weaker, and the charges
  move by up to 0.035 (EC), 0.039 (DMC) and 0.158 e (EMC, cc-g alone). R1's charges therefore depend on this choice.

## 4. Polarizabilities

Deviation of R1's lumped α from Table 9 (band ±10 % per atom, 5 % RMS). The ether O misses too; the record names only the carbonyl.

| | carbonyl C | carbonyl O | ether O | CH₂, CH₃ | RMS | Σα against printed |
|---|---|---|---|---|---|---|
| EC | −33 % | +18 % | +16, +15 % | +2, +3 % | 18 % | −0.4 % |
| DMC | −31 % | +24 % | +17, +18 % | 0, +1 % | 19 % | +0.1 % |
| EMC | −31 % | +22 % | +16, +15 % | −2, −5, +9 % | 17 % | 0.0 % |

- **Molecular tensors** (ten snapshots each, the model of spec §5.4). Moving α from C to the O atoms is close to the direction the tensors
  feel least: 34 to 54 times weaker than the total α (cosine 0.91, 0.97, 0.74 for EC, DMC, EMC).
  - The switch from one split to the other changes the model tensor by 0.09–0.19 Å³ RMS. The model's own error is 0.46–1.82 Å³.
  - RMS error, printed / ours: EC 0.49 / 0.46, DMC 1.03 / 0.91, EMC 1.82 / 1.67 Å³. Ours is slightly better, not decisively.
  - In a free fit, DMC and EMC accept any carbonyl C from 0.4 to 1.6 Å³ (RMS rises by 8 and 7 %). EC prefers a small C, but only with a
    carbonyl O near 3.4 Å³ and an ether O at zero. That is a defect of the model form, not a measurement of α.
- **Response of EC to three uniform fields and to ±0.5 e at three places** (induced ESP, B3LYP5/aug-cc-pVDZ): error of the printed split 15.9 %,
  of ours 15.4 %, of the best fit 14.6 %. Within 10 % of the best error, the carbonyl C may lie anywhere from 0.01 (the lower bound) to 1.69 Å³ and
  the carbonyl O from 0.34 to 1.37 Å³. By the rule in causes.md: not determined at the band, and neither set is picked.
- **What the paper may have done.** Its split needs a ratio V/V_free of C to O of 0.78–0.80. Our MBIS volumes give 0.44–0.45. A partition that gives
  the carbonyl C more volume would do it. This is an inference; the scheme is not named.
- **The model's molecular α is not Σα.** Thole coupling gives DMC 8.04 against 7.48 Å³ (QM) and EMC 10.31 against 9.35 with our split, and slightly
  more with the printed one. EC agrees (6.51 against 6.58). This is the check of design §2.3 that was reported as "not gating".

## 5. What it means for the Li⁺ fit

Energy of +1 e at the QM Li–O distance on the O=C axis, kcal/mol. No LJ, no damping, so this shows only the size of each choice.

| | printed | R1 | difference |
|---|---|---|---|
| permanent charges: EC / DMC / EMC | −55.0 / −39.6 / −42.1 | −43.4 / −34.8 / −36.3 | 11.6 / 4.8 / 5.8 |
| induction, EC | −26.0 | −26.7 | 0.7 |

- With the printed charges EC beats EMC by 12.9, with R1's by 7.1. The QM difference of the full interaction energy is 6.3 (design §3.5, L4). This
  fits M4-0, where OPLS&Pol bound Li⁺–EC 8.5 kcal/mol too strongly.
- If the printed q′ do carry a medium's polarization, adding Drude particles counts it twice. This is an inference.

## 6. Not tested, with cost and meaning

| calculation | cost | what each outcome means |
|---|---|---|
| EMC's second conformer cc-t in C-PCM water, then the joint fit; one more step in `probe_qm.py` | about 1 min, 4 threads | joint fit in the band: conformers were EMC's second cause. Not: the cause stays open |
| Hirshfeld instead of MBIS volumes | one SCF per molecule, minutes; a new script, Psi4 has no Hirshfeld output here | C:O volume ratio near 0.8: the α miss is the partition scheme. Not near: scheme stays unknown |
| α-P as designed (R1-M3, about 57 probes) | about 1.5 h at 16 threads (design §5); not written | it gives the α with which *this model* answers best. **Not needed to explain the miss:** §4 shows for EC that the split stays open. If it met the band, that would be the flat direction, not proof |
| geometry without D3, DMC and EMC | a few minutes each | not needed in our view: 0.0025 e for EC, 40 times too small |

## 7. Questions for the author

1. **q′:** R1's gas-phase charges, or the printed ones? *Recommendation: R1's.* They are what the design defines, and the Drude particles add the
   polarization. This does not rest on the medium. "Compared with charges of a polarized molecule" could be recorded for EC, not for DMC and EMC.
2. **α:** should a band on single atoms decide, when neither the tensor nor the response determines them to 10 %? An observable could take its
   place, for example A and the response near the carbonyl O. The band stays as it is until you decide.
3. **Point density:** keep 1 point per Å² for R1, now that it is known to move charges by 0.04 e (EC, DMC)?
4. **Equivalent atoms** get slightly different α in the parameter file (DMC's ether O 0.701 and 0.709 Å³), because the snapshot means are not
   averaged over them. Should they be? Not changed here.

## 8. Limits

- Water is the upper end of a solvent's effect; no other ε was run. DMC's PCM cavity gave a warning (surface charge 2 % off Gauss' law),
  EMC's did not.
- The medium was tested at one conformer per molecule (§3). The probes used EC only, a smaller basis than R1's α, and positions chosen for this note.
- "Not determined" holds for this model form (isotropic, Thole a = 2.6 on every pair). The errors are misfit, not noise.
- causes.md and the results are in one commit, so git does not prove the order. Multiwfn's defaults were not read (its site did not load).

## 9. The rounding fix (first commit of this branch)

DMC's stored q′ summed to −1·10⁻⁶ e. EC (−1), VC (+1) and PF₆⁻ (−3) had the same fault; EMC and Li⁺ did not. One atom per species moves by
1 (PF₆⁻: 3) · 10⁻⁶ e. Boxes of 20 DMC, EC or VC, refused before, now build. **Cohesion step 0** (#186): only DMC's arms B2 and R1 used changed charges
(EMC's are the same, EC ran as M0). On DMC's first frame the change is +2.9·10⁻⁵ (B2) and +1.8·10⁻⁵ kJ/mol per molecule (R1), against errors of
about 0.01 and a margin of 0.76 (R1's "in"). The rerun is formal. Nothing was rerun. Its `run.sh` keeps an existing `local/r1_params_neat.json`: delete that
file first, or the rerun uses the old charges.

**Does `ucmd-builder` need the same fix? No** (read only, `main` at e7a1be4).
- The `qm-pol` source holds no q′. Its `source.toml` names a `params.json` that is not there yet; the file is to be copied from `pol_r1_params.py`. One
  written after this fix is right. One written before it must not be copied.
- The only files with q′ for this source are test data, `tests/data/qm_pol_fixture.json` and `qm_pol_vc_smoke.json`. All their charge sums are exact.
- One gap, for the author: `forcefield/qm_pol.py` accepts a charge sum up to 10⁻⁴ e off (`CHARGE_TOL_E`), but `build.py` refuses a box beyond 10⁻⁶ e.
  So a badly rounded file loads and fails only at the build. A tighter `CHARGE_TOL_E` would name the file and the species at once. Not changed.

## 10. Commands

```sh
UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh docs/research/r1-misses/probe_qm.py --threads 4
tools/oracle/.venv/bin/python docs/research/r1-misses/diagnose.py          # result.json
tools/oracle/.venv/bin/python docs/research/r1-misses/rounding_energy.py LOCAL   # §9; LOCAL: local/ of the step-0 study
tools/oracle/.venv/bin/python -m pytest docs/research/r1-misses tools/qm
```
