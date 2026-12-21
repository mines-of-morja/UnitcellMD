# M1's conformer energies of EMC and DMC against QM

**Question.** M1's torsions have never been compared with QM. Does M1 rank the conformers of the two linear carbonates as
QM does, and are the energy gaps right? This diagnoses M1. No parameter is fitted or proposed.

**Why.** M1's EMC and DMC are over-cohesive by 31 and 32 % (ΔH_vap). The suspects so far are the LJ terms and the charges
(#105, D2). The torsions and 1-4 terms are the one class nobody has tested, and the QM reference already exists.

## Plan (written before the force-field energies were computed)

- **Reference:** the QM minima in `tools/qm/results/r1_minima_{EMC,DMC}.json`: 6 conformers of EMC, 2 of DMC.
  Geometries B3LYP-D3BJ/def2-SVP; energies M06-2X/aug-cc-pVTZ at those geometries. The B3LYP-D3BJ/def2-SVP energies are
  reported beside them, as a measure of how far two QM levels differ.
- **Model:** the library set `opls-aa-carbonates` (M1's EMC and DMC), one molecule in vacuum, no cutoff, built with
  `ucmd-build` and evaluated with `tools/oracle` (OpenMM Reference platform).
- **Computed:** each QM geometry is minimized in M1. The energy gap ΔE is taken to the QM-lowest conformer (EMC cc-g, DMC
  cis-cis), for the model and for QM.
- **Kept or lost:** a conformer is "lost" if one of its backbone torsions (heavy atoms) moves by more than 30° in the
  minimization.

**Readings, fixed in advance** (the 1 kcal/mol = 4.184 kJ/mol limit is the usual "chemical accuracy" convention; our choice):

| reading | condition | meaning |
|---|---|---|
| A | every conformer is kept and every gap is within 1 kcal/mol of M06-2X | the conformer minima are not a suspect |
| B | a conformer is lost, or a gap is off by more | the torsion and 1-4 terms join the suspects; the sign says which conformers M1 favours |

**What it cannot show:** torsion barriers (they need a QM scan, which does not exist), and what an error does to ΔH_vap or
to the viscosity.

## Run

```sh
ucmd-builder/.venv/bin/ucmd-build build studies/2026-12-21_m1-conformers-qm/EMC.toml -o OUT/EMC.ucsys   # and DMC
tools/oracle/.venv/bin/python studies/2026-12-21_m1-conformers-qm/conformers.py OUT/EMC.ucsys OUT/DMC.ucsys -o result.json
```

## Result (2026-12-21): reading B

Numbers: [result.json](result.json) (OpenMM 8.6.1, less than 1 s on one core). ΔE in kJ/mol.

| molecule | conformer | M1 | QM (M06-2X/aTZ) | QM (B3LYP-D3BJ/SVP) | M1 − M06-2X |
|---|---|---|---|---|---|
| EMC | cc-g (reference) | 0 | 0 | 0 | 0 |
| EMC | cc-t | −7.9 | +0.2 | +1.6 | **−8.1** |
| EMC | ct-methyl-trans-t | 19.6 | 13.3 | 12.2 | **+6.3** |
| EMC | ct-methyl-trans-g | 28.1 | 12.6 | 10.2 | **+15.5** |
| EMC | tc-ethyl-trans-t | 21.1 | 12.6 | 11.9 | **+8.5** |
| EMC | tc-ethyl-trans-g | 27.8 | 14.1 | 11.4 | **+13.6** |
| DMC | cis-cis (reference) | 0 | 0 | 0 | 0 |
| DMC | cis-trans | 28.6 | 12.9 | 10.8 | **+15.7** |

- **Every conformer is kept** (largest torsion change 4.6°). **Every gap is off by more than 4.184 kJ/mol.** The two QM levels
  differ by at most 2.8 kJ/mol, so the choice of QM level does not change the reading.
- **Two errors:**
  1. M1 puts the cis-trans forms 6 to 16 kJ/mol too high, in both molecules.
  2. M1 prefers the stretched ethyl group of EMC (cc-t) by 8 kJ/mol; in QM, cc-t and cc-g are equal.
- **Check of the arithmetic:** `ucmd singlepoint` (engine `d4aefdc`, direct Coulomb) reproduces all eight OpenMM energies to
  10⁻¹³ kJ/mol.
- **Where the gaps come from** (M1, difference to the reference conformer):

| | torsion terms | Coulomb (with 1-4) | everything else | sum |
|---|---|---|---|---|
| DMC cis-trans | +19.5 | +9.2 | −0.1 | 28.6 |
| EMC ct-methyl-trans-g | +19.6 | +8.9 | −0.3 | 28.1 |
| EMC cc-t | +2.0 | −8.5 | −1.5 | −7.9 |

  The first error is mostly the C–O–C–O torsion. The second is the Coulomb term.

**What follows, and what does not**
- The torsion and 1-4 terms of EMC and DMC join the suspects.
- **R1 is affected.** It keeps the bonded terms of the base set (ucmd-builder source `qm-pol`), so it inherits the 19.5 kJ/mol.
  Its Coulomb part changes with its charges, so the check has to be repeated when R1's `params.json` exists.
- **It does not explain the over-cohesion (inference).** The cis-trans forms are the polar ones (3.6–3.9 D against 0.4–0.6 D).
  Making them too rare should lower the cohesion of the liquid, not raise it.
- **Not tested:** the barriers, the conformer populations in the liquid, and the effect on viscosity.
