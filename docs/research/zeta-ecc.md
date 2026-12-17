# zeta from the refractive index (ECC), for EC:EMC and EC:DMC:EMC

- **Task:** M3-zeta, GitHub issue #27 (`task`, `needs-design`, `literature`). Literature and design
  only. No protocol, run.toml, force-field library or simulation changes; the 1 M run (strategy S6)
  needs the author's approval.
- **Status:** written 2026-12-05; merged into `main` on 2026-12-07 at the author's request ("push and
  merge into main"). The proposed sensitivity run (next steps, item 2) is not approved by this merge.
- **Reproduce:** `python3 docs/research/zeta-ecc/zeta_ecc.py` (stdlib only; every input is read from
  [summary/literature.json](summary/literature.json) by key). Tests:
  `python3 -m unittest docs/research/zeta-ecc/test_zeta_ecc.py` (12 tests, all pass; 9 until 2026-12-17).

## Question

Lehnert et al. 2025 fitted ζ = 0.75 to the conductivity (SI Table S3). ECC gives ζ = 1/√ε_el with
ε_el = n² of the solvent. Does n_D give a value close to 0.75 for our solvents, with an uncertainty
that makes the 0.75 choice testable?

## Result

| Solvent mix, 25 °C | ζ_ECC (Lorentz–Lorenz, primary) | ζ_ECC (linear n², check) |
|---|---|---|
| EC:EMC 3:7 w:w (Lehnert's mix; volume fractions EC 0.247, EMC 0.753) | **0.721** | 0.721 |
| EC:DMC:EMC 30:35:35 vol % (without VC) | **0.721** | 0.721 |

- Pure EMC (n_D 1.3754): ζ = 0.727. Pure DMC (n_D 1.3663): 0.732. Pure EC at 25 °C is supercooled
  (see decision 3): ζ = 0.701 with the estimated index.
- **Uncertainty:**
  - EC index ±0.01 moves the mix ζ by ∓0.0013 (0.7219 at −0.01, 0.7194 at +0.01).
  - The EC temperature slope is assumed from DMC (decision 3). A 50 % error in it moves the EC index
    by about 0.004, so ζ by about ±0.0006.
  - EMC n_D ±0.0004 (stated expanded uncertainty) moves ζ by about ±0.0002.
  - The mixing rule changes ζ by 0.0001 or less.
  - Together, the solvent-data uncertainty is about ±0.001 in ζ.
- Lehnert's fitted 0.75 is 0.029 higher than 0.721. In ζ² terms the ion–ion electrostatics differ by
  about 8 %. Whether that changes κ is not computed here; it is the S6 question, and it is not run.
- **Cross-check:** Leontyev & Stuchebrukhov 2011 (read, `leontyev2011_eps_el_organic_range`) write ε_el = n², n the
  refractive index, and give 1.7–2.2 as the typical range for organic materials. Our mixture ε_el = 1.92 lies inside it.
- Kirby & Jungwirth quote ε = 1.78 and ζ = 0.75. That ε is a water-like index (n = 1.334), not a
  carbonate's. For these mixes n² ≈ 1.92 and ζ ≈ 0.72.

### Gruber campaign temperatures (added 2026-12-17; an estimate, not a ledger value)

The script also prints ζ_ECC of EC:DMC:EMC 30:35:35 vol % at −20, −5, 10, 25 and 45 °C: 0.711, 0.714, 0.718, 0.721,
0.725. EMC and EC have no n_D(T) in the ledger, so every index is moved from its measured temperature with one assumed
slope, DMC's (the spread of the ledger carbonates, −4.9 to −3.3 × 10⁻⁴ K⁻¹, moves ζ by −0.0015 to +0.0026 at −20 °C).
Volume fractions are held at 30:35:35; salt and VC are left out. No run uses these values; see
[trials/T5](trials/T5-charge-scaling.md), addendum of 2026-12-17.

## Decisions taken (2026-12-05 and 2026-12-07, under the project's rules; the author may overrule)

1. **Index: n_D at 589 nm, not a dispersion-based index.** n_D is the only refractive index in the
   ledger for these solvents, and `forcefield-strategy.md` §8 step 1 specifies "ζ_ECC from n_D of
   the solvent mixture". A dispersion correction is a follow-up (see "frequency" below), not part of
   this test. Recorded as a caveat in the result.
2. **Mixing: Lorentz–Lorenz is primary; linear n² is the check.** Lorentz–Lorenz is the standard
   rule for refractive indices. The two differ by 0.0001 here, so the choice does not move the result.
3. **EC index at 25 °C is an estimate, not a measurement.** Pure EC melts near 36 °C, so at 25 °C it
   is supercooled and has no stable-liquid index. The mixtures are liquid at 25 °C, so the mixture
   index is well defined. I use the 45 °C ledger value (1.4172, Oh 2018, liquid above its melting
   point) plus 20 K × dn/dT, with dn/dT = −4.3 × 10⁻⁴ K⁻¹ from the ledger's DMC pair (Comelli 2006,
   298.15 and 308.15 K). Estimate: n_D(EC, 25 °C) = 1.4258. The slope assumption is flagged; it moves ζ
   by about ±0.0006 for a 50 % error.
4. **VC is outside the ζ calculation.** VC is neutral and at 1.5 wt %. A supplier value (n 1.421 at
   20 °C, density 1.355 g/mL at 25 °C; Sigma-Aldrich listing, not a measurement) would move the mix
   index by about 0.0006, so ζ by about 0.0003. Not a ledger source, so not used. If a result depends
   on VC's index, it needs a primary source first.
5. **No new ledger entries.** The only new evidence is the search for EC n_D at 25 °C (below). Nothing
   from web catalogues or supplier pages enters the ledger.
6. **`docs/tasks.toml`:** the `M3-zeta` entry (state `done`, issue UnitcellMD#27) is recorded on `main` by the
   docs follow-up, not left as an uncommitted change.
7. **Push and PR:** done at the author's request on 2026-12-07 (PR #34, merged; closes #27). The
   merge does not approve the S6 sensitivity run (next steps, item 2).
8. **Convention:** recorded as ADR 0024 (accepted 2026-12-07). It fixes how ζ is derived, not which ζ any run uses.

## Sources

All values come from the ledger ([summary/literature.json](summary/literature.json)), by key:

- ε_el range and ε_el = n²: `leontyev2011_eps_el_organic_range` (Leontyev & Stuchebrukhov 2011, read, VoR).

- DMC n_D at 25 °C: `nD_oh2018_dmc_emc_ec` (1.3662), `nD_comelli2006_dmc_dec_pc` (1.3666),
  `nD_arbad2006_dmc_dec_pc` (1.366), `nD_kim2010_dmc` (1.36647), `nD_mali2017_dmc` (1.3664). Mean
  1.36633. All five are `checked_vor` false: the values come from the NIST ThermoML records; the papers
  themselves are not read.
- EMC n_D at 25 °C: `oh2018_table1_emc_density_nd` (1.3754), `checked_vor` true, single source.
- EC n_D at 45 °C: `nD_oh2018_dmc_emc_ec` (1.4172), the only EC value in the ledger.
- EC dn/dT: from `nD_comelli2006_dmc_dec_pc` (DMC), assumed for EC.
- Densities for volume fractions: `density_dmc_emc_ec_fluid2018` (EMC and DMC at 25 °C; EC at 45 °C).
- Excluded: Moosavi 2016 DMC (`nD_moosavi2016_dmc`). Its stated uncertainty (0.019) and irregular
  temperature dependence make it unusable, as its ledger note says.

## Search for a primary EC n_D at 25 °C (not found)

Four web searches (ThermoML, J. Chem. Eng. Data, NIST Web Thermo Tables) found no pure-EC record at
298.15 K. What exists:

- NIST Web Thermo Tables (critically evaluated) has EC refractive index only at about 313–323 K, two
  points. It shows the 45 °C range, not 25 °C.
- Supplier and handbook pages give n 1.420 or 1.4199 with no stated temperature; ChemicalBook gives
  density 1.321 g/mL at 25 °C, which is for a supercooled liquid. None are traceable to a primary
  paper, so none are used.

**NIST page, read 2026-12-07 (static HTML, web-fetch):** the page lists the refractive-index entry for
liquid EC (313–323 K, 2 experimental points), but not the points, their values, or their sources. The
page is not a plain JavaScript app, and no data-export URL is visible. So the two points are **not
readable** this way. They would need the live page in a browser, or a NIST export. Until then decision 3's
slope assumption stands. Nothing has been added to the ledger.

## Other gaps

1. **EC density at 25 °C.** The ledger has EC only at 45 °C (1315.7 kg/m³). It enters the volume
   fractions only; a 2 % error changes ζ by about 0.0001.
2. **Salt.** 1 M LiPF₆ adds volume and changes the index. Not included, because the ledger has no
   salt-dependent n_D for these mixes.

## Frequency: what n_D does not give

- n_D is measured at 589 nm, a finite frequency. ECC means the electronic high-frequency permittivity.
  Refractive index is dispersive, so the high-frequency limit of ε is not n_D² by definition. The
  direction of the difference depends on the dispersion of these solvents, which I have not measured.
- Moving ζ from 0.721 to 0.75 needs the mixture index to fall from 1.386 to 1.334, a change of about
  0.05. A Sellmeier fit over the visible would show how much the index varies across the band ECC
  means. That is a follow-up, not part of this note.
- The DRS ε∞ = 3.6 of `forcefield-strategy.md` contains atomic (far-IR) polarization and would give
  ζ ≈ 0.53. Using it is wrong for ECC, as the strategy note already says.
- Where ECC fails (Kirby & Jungwirth 2019, `ion-model/README.md` §4.2): near the first Li⁺ shell and
  in low-ε media. That is the M3 step 3 question (ECC-R), not this note.

## Proposed next steps (not run)

1. Get the two NIST EC refractive-index points (313–323 K) from the live page in a browser, or a NIST export,
   and record them in the ledger with their read status. They give the EC slope directly and would replace
   decision 3's assumption. Not done: the static page does not contain them.
2. Sensitivity run: κ at ζ = 0.721 and 0.75 for 1 M EC:EMC, as in strategy S6 (pass criteria already
   fixed there: κ within ±15 % of 0.84 S/m; κ maximum within ±0.2 M). About 40 GPU-hours. It goes
   through the queue and needs the author's approval.
