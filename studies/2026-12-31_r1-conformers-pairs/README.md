# 2026-12-31 — R1 and R0 against existing QM for neat EMC, DMC and EC: conformers and contact pairs

- **Label:** diagnostic at gate 1 of [forcefield-iteration.md](../../docs/design/forcefield-iteration.md) §4 and §8. No new QM, no liquid run,
  nothing is fitted and no parameter is chosen (ADR 0027).
- **Written by Claude, for the author to check.**
- **§1 to §6 were committed before any R0 or R1 pair energy, conformer energy or monomer comparison was computed.** Results: §7.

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
