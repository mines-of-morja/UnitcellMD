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
tools/oracle/.venv/bin/python studies/2026-12-21_m1-conformers-qm/conformers.py OUT/EMC.ucsys OUT/DMC.ucsys
```
