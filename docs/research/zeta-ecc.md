# zeta from the refractive index (ECC), for EC:EMC and EC:DMC:EMC

- **Task:** M3-zeta, GitHub issue #27 (`task`, `needs-design`, `literature`). Literature and design
  only. No protocol, run.toml, force-field library or simulation changes; the 1 M run (strategy S6)
  needs the author's approval.
- **Status:** draft, 2026-12-05, for the author's review.
- **Reproduce:** `python3 docs/research/zeta-ecc/zeta_ecc.py` (stdlib only; every input is read from
  [summary/literature.json](summary/literature.json) by key). Tests:
  `python3 -m unittest docs/research/zeta-ecc/test_zeta_ecc.py`.

## Question

Lehnert et al. 2025 fitted ζ = 0.75 to the conductivity (SI Table S3). ECC gives ζ = 1/√ε_el with
ε_el = n² of the solvent. Does n_D give a value close to 0.75 for our solvents, with an uncertainty
that makes the 0.75 choice testable?

## Result

| Solvent mix (25 °C) | ζ_ECC, linear n² mixing | ζ_ECC, Lorentz–Lorenz mixing |
|---|---|---|
| EC:EMC 3:7 w:w (Lehnert's mix; volume fractions 0.247 / 0.753) | 0.722 | 0.722 |
| EC:DMC:EMC 30:35:35 vol % (our Gruber-type mix, without VC) | 0.722 | 0.722 |

- Pure EMC: n_D 1.3754 gives ζ = 0.727. Pure DMC: n_D 1.3663 gives 0.732.
- Pure EC uses n_D 1.4172 at 45 °C, not 25 °C (see gap 1): ζ = 0.706 at that n.
- The EC value is a lower bound on n at 25 °C (liquid indices fall with temperature), so 0.722 is an upper bound on the mix ζ at 25 °C. Raising the EC index by 0.01 lowers the mix ζ by 0.0013 (0.7216 → 0.7203), so the EC uncertainty moves ζ by about 0.001 per 0.01 in n.
- The mixing rule changes ζ by less than 0.0001. Using the Lorentz–Lorenz rule instead of linear n² does not matter here.
- The EMC uncertainty (±0.0004 in n_D, stated expanded) moves ζ by ±0.0002.
- Kirby & Jungwirth quote ε = 1.78 and ζ = 0.75. That ε is a water-like index (n = 1.334), not a carbonate's. For carbonates, n² ≈ 1.9 and ζ ≈ 0.72.

**Reading:** ζ_ECC ≈ 0.72 for both mixes, from literature refractive indices alone. That is 0.03 (4 %) below
Lehnert's fitted 0.75. In ζ² terms the ion–ion electrostatics differ by about 8 %. Whether that
changes κ is not computed here; it is the S6 question, and it is not run.

## Sources

Only values in the ledger are used, with their keys:

- DMC n_D at 25 °C: `nD_oh2018_dmc_emc_ec` (1.3662), `nD_comelli2006_dmc_dec_pc` (1.3666),
  `nD_arbad2006_dmc_dec_pc` (1.366), `nD_kim2010_dmc` (1.36647), `nD_mali2017_dmc` (1.3664).
  The mean is 1.36633. All five are ledger entries with `checked_vor` false: the values come from
  the NIST ThermoML records, and the papers themselves are not read. The EMC value is checked
  against the version of record (`checked_vor` true).
- EMC n_D at 25 °C: `oh2018_table1_emc_density_nd` (1.3754), single source.
- EC n_D at 45 °C: `nD_oh2018_dmc_emc_ec` (1.4172), the only EC value in the ledger.
- Densities for the volume fractions: `density_dmc_emc_ec_fluid2018` (EMC and DMC at 25 °C; EC at
  45 °C only).
- Moosavi 2016 DMC (`nD_moosavi2016_dmc`) is excluded: its stated uncertainty (0.019) and
  irregular temperature dependence make it unusable, as its ledger note says.

## Gaps

1. **EC n_D at 25 °C.** No primary source found. Two web searches (ThermoML, catalogue entries)
   gave only supplier values (1.420 and 1.4199 with no temperature; 1.4148 at 50 °C; none
   traceable). They are not in the ledger and are not used. The ledger value at 45 °C is a bound
   (see Result), so the EC term is the weakest input. A ThermoML or J. Chem. Eng. Data record for
   pure EC at 298.15 K would close this; the task asks for that search with the primary source read.
2. **EC density at 25 °C.** The ledger has EC only at 45 °C (1315.7 kg/m³). It enters the
   volume fractions only (EC 0.247). A 2 % error in EC density changes ζ by about 0.0001.
3. **VC.** VC is 1.5 wt % in the Gruber electrolyte and is not an ion solvent in the ECC sense. A
   supplier value (n20/D 1.421, density 1.355 g/mL at 25 °C; Sigma-Aldrich listing, not a
   measurement) would move the mix index by about 0.0006 at 1.5 wt %, so ζ by about 0.0003. Not a
   ledger source; if VC is kept in any ζ-dependent result, its n_D needs a primary source.
4. **Salt.** 1 M LiPF₆ adds volume and changes the index. Not included; the ECC index is the
   solvent's (the ledger has no salt-dependent n_D for these mixes).

## What n_D does and does not give

- **Uses:** n_D is measured and does not depend on any force field. ζ comes out at 0.72 with an
  uncertainty of about 0.001 from the solvent values, so the result is a prediction, not a fit.
- **The frequency question.** ECC uses the electronic (high-frequency) permittivity. n_D is at
  589 nm, a finite frequency. Refractive index is dispersive, so the high-frequency limit of ε is
  not n_D² by definition. The direction of the difference depends on the dispersion of these
  solvents, which I have not measured. Moving ζ from 0.72 to 0.75 needs the mixture index to fall
  from 1.386 to 1.334, a change of about 0.05. A Sellmeier fit over the visible would show how
  much the index varies across the band ECC means. This is the open question for the author, not
  a result.
- **Dielectric permittivity is not n².** The DRS ε∞ = 3.6 of `forcefield-strategy.md` contains
  atomic (far-IR) polarization and would give ζ ≈ 0.53. Using it is wrong for ECC, as the
  strategy note already says.
- **Where ECC fails** (Kirby & Jungwirth 2019, read in `ion-model/README.md` §4.2): near the first
  Li⁺ shell and in low-ε media. That is the M3 step 3 question (ECC-R), not this note.

## Proposed next step (not run)

1. Close gap 1: read a primary pure-EC n_D source at 25 °C, add it to the ledger with its read
   status. Until then the result is "ζ_ECC ≈ 0.72 at 25 °C, at most 0.722" (the EC index at 25 °C
   is at least 1.4172).
2. Sensitivity: κ at ζ = 0.72 and 0.75 for 1 M EC:EMC, as in strategy S6 (pass criteria already
   fixed there: κ within ±15 % of 0.84 S/m; κ maximum within ±0.2 M). This is about 40 h GPU. It
   goes through the queue and needs the author's approval.

## Decisions for the author

- Accept n_D (589 nm) as the ECC index for this test, or ask for a dispersion-based index first?
- Accept the Lorentz–Lorenz and linear mixing as equivalent here (they are, to 0.0001), or ask
  for a volume-fraction density source at 25 °C?
- Approve gap 1 as a literature search (no run), and gap 3 (VC) as out of scope for the ζ test?
