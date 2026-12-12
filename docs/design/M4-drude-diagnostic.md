# M4-0 design — a Drude diagnostic: does explicit polarization close the Li⁺ binding gap?

- **State:** implemented and run 2026-12-04 (`tools/ffcheck/li_binding_drude.py`; result in section 8 and in `tools/ffcheck/README.md`); decided to go ahead under the author's delegation of 2026-12-04 ([delegated-2026-12-04.md](../decisions/delegated-2026-12-04.md)). Not the polarizable route itself (route C of the ion plan): this is the cheap test
  that tells whether C is worth a design.
- **Source model:** OPLS&Pol, Wang & Wu, npj Comput. Mater. 12, 248 (2026), SI Tables 7–10, Eq. 9–18 (CC BY 4.0 article; the SI states no licence).
- **Rule kept:** a diagnostic, not a model choice. No parameter enters `main`, a package or a study; nothing is fitted; no κ, D or η is used.

## 1. Question and why this test

Fixed-charge models under-bind Li⁺ in the gas phase by 12–18 kcal/mol because they lack induction (strategy layer 0, route-plan §1). OPLS&Pol adds Drude
polarization to the same OPLS-AA topology. **Question:** do the transcribed OPLS&Pol parameters bring the gas-phase Li⁺–EC, Li⁺–EMC and Li⁺–DMC binding energies
and Li–O distances close to our own QM (MP2/aug-cc-pVTZ, `tools/qm/results/li_binding_mp2_aug-cc-pvtz.json`)?

Why this first: CPU only, minutes, no GPU, no condensed-phase statistics; it uses numbers we already hold (QM, minimized starts of `tools/ffcheck`); a pass or a
fail changes what the route-plan's Q7 means in cost.

## 2. What is compared

| Quantity | QM target (ours, MP2/aug-cc-pVTZ, kcal/mol) | Fixed-charge M1 (ours) | OPLS&Pol (to be computed) |
|---|---|---|---|
| E_bind Li⁺–EC | −48.15 | from `tools/ffcheck` results | ? |
| E_bind Li⁺–EMC | −41.92 | same | ? |
| E_bind Li⁺–DMC (cc) | −41.27 | same | ? |
| EC − EMC difference | −6.24 | −1.24 (route-plan §1) | ? |
| Li–O distance (EC / EMC) | 1.762 / 1.754 Å | 1.94–2.04 Å (force fields, route-plan §1) | ? |

E_bind = E(complex) − E(Li⁺) − E(solvent), each relaxed (all coordinates including the Drude particles), so that the solvent's own polarization is in E(solvent).
Counterpoise and basis-set differences stay on the QM side as in `tools/qm`.

## 3. Construction (all from the transcribed tables, plus our own topology)

- **Topology, bonded and LJ:** from our packages for EC (Caleman OPLS-AA types), EMC and DMC (LigParGen OPLS-AA). The paper uses OPLS-AA for LJ and bonded terms; whether its
  EC types are the same as Caleman's is not stated numerically (SI Figs. 1–2 are images), which is a stated limit of this test.
- **Charges:** q' of Table 7/8, replacing ours. Ions at ±1 (no ζ).
- **Drude particles:** one per non-hydrogen atom; α_heavy = α(atom) + Σ α(H) of its bonded hydrogens (SI Note 2), q_D = √(α·2K_D) in the SI's units with K_D = 500 kcal mol⁻¹ Å⁻²
  (converted to kJ mol⁻¹ nm⁻²), q_DC = q' + q_D, q_DP = −q_D. Li⁺: α = 0.019 Å³.
- **Thole** on **all** Drude pairs (DC–DC, DP–DP, DC–DP), a = 2.6, s_ks from Eq. 16, cutoff 1.2 nm; in a gas-phase complex of ≤ 30 heavy atoms this is a list of at most a few
  hundred pairs, so OpenMM's `DrudeForce.addScreenedPair` (explicit pairs) is enough. A condensed-phase run would need a custom nonbonded force; that is not part of this test.
- **Tang–Toennies** (b = 4.5, c = 1.0, N = 4) for the Li⁺ core with the other Drude particles and cores: a `CustomBondForce` over the explicit Li⁺ pairs.
- **LJ scaling:** K_LJ on ε for each pair of DC/H atoms by species (Table 10, Eq. 14; Li⁺ pairs 1), as `pair_overrides` (spec 0.1.2) or directly in the OpenMM model.
- **Minimization:** OpenMM `LocalEnergyMinimizer` over all particles (Drude positions relax with the nuclei), then a check that |q_D r| equilibrates (the induced dipole is the energy minimum
  at fixed nuclei, `DrudeSCFIntegrator` as the cross-check on one case).

## 4. Validation before the question (publication.md rule 4)

1. **Finite-difference forces** of the assembled model (all terms, Drude and Thole and TT): central difference at 1e-4 nm against the analytic forces, tolerance 1e-4 relative.
2. **Eq. 14 and the transcription:** done (`docs/research/opls-pol/check.py`, all pass).
3. **A published number:** reproduce one published OPLS&Pol gas-phase or neat number at the paper's level before using the model's own: the neat densities of SI Table 12 need
   condensed-phase runs, so the first reproduction is the paper's gas-phase E_bind of Li⁺–EC against DFT (SI Figs. 5–6, a figure: read from the plot, to ±1 kcal/mol). If the figure
   cannot be read to that accuracy, the reproduction waits for the neat-density runs and the diagnostic's result is flagged "not reproduced".
4. **OpenMM platform:** Reference platform first; the same case on OpenCL and HIP is the GPU check of `polarizable-sources.md` §4.

## 5. Where it lives

- `tools/ffcheck/li_binding_drude.py` (validation tool, uses `tools/oracle/.venv`), reading `docs/research/opls-pol/parameters.json`; tests next to it
  (`tools/ffcheck/test_li_binding_drude.py`: the finite-difference test, the neutrality of the assembled charges, a two-atom Thole case against its closed form).
- No change to `spec/`, the engine, the bridge or the builder. The polarizable route proper (a spec extension for Drude sites, the bridge, a thermostat) is **not** designed here.
- Results go to `tools/ffcheck/results/` and a short REPORT; the claim is a table of the five quantities above and the reproduction status.

## 6. Acceptance and what each outcome means (stated before the run)

- **Pass for the diagnostic:** OPLS&Pol E_bind within 5 kcal/mol of the QM values (the fixed-charge models are 12–18 low) and the EC − EMC difference within 2 kcal/mol of −6.24.
  Then explicit polarization closes the induction gap in the gas phase; the cost of route C (Q7) is the open question, not the physics.
- **Partial:** the gap shrinks by more than half but misses the bounds: reported with the numbers, no verdict.
- **Fail:** the gap stays above 10 kcal/mol: the transcription, the Drude setup or the Thole/TT treatment is the suspect before the model is (finite-difference test, the closed-form cases, the Li⁺ TT term
  on and off), and nothing is concluded about polarization.
- The gas phase overstates the condensed-phase preference (Olguin 2016, route-plan §3A), so a pass says nothing yet about κ, density or the shell composition.

## 7. Open questions (decided under delegation, to be overruled by the author)

1. **Go ahead with the diagnostic?** Yes: it is a validation tool, CPU only, and fits the Q7 decision.
2. **Which topology for EC?** Our Caleman EC (M1), noting the paper's own types are not stated numerically.
3. **EMC–DMC K_LJ, PF₆⁻–PF₆⁻:** not needed for the gas-phase test; needed later (derive K_LJ from Eq. 14 with an r_CoM from a fixed-charge RDF).
4. **VC:** not covered; no work until the diagnostic and a neat-density reproduction have passed.

## 8. Result (2026-12-04), against section 6

Full table, tests and limits in [tools/ffcheck/README.md](../../tools/ffcheck/README.md). In short (kcal/mol, EC / EMC / DMC):

- **Reproduction:** the paper's own fixed-charge RESP model, rebuilt on our assembly, gives −53.13 / −40.56 / −37.80 against the paper's −53.17 / −41.74 / −39.21 (SI Figs. 5, 6b): within 1.4. The paper has no gas-phase number for OPLS&Pol itself.
- **OPLS&Pol:** −56.7 / −44.4 / −41.7 (literal Eq. 19–24), −59.5 / −46.6 / −43.9 (Thole on excluded pairs too); our MP2: −48.15 / −41.92 / −41.27.
- **Outcome:** EMC and DMC within 5 of QM, EC 8.5 too strong, EC − EMC = −12.3 against −6.24: **partial, not a pass** (section 6).
- **What it says:** the Drude oscillators add 3.5–3.9 (or 6) kcal/mol for all three solvents alike. The solvent discrimination comes with the RESP charges (EC − EMC −0.2 with our charges and the paper's LJ, −12.6 with RESP q', no Drude). About 6 kcal/mol of the old 12–18 gap is the Li⁺ LJ (σ 1.506 Å against our package's). So the gas-phase gap of the fixed-charge M0/M1 is mostly not missing induction. It is a question of Li⁺ LJ and carbonate charges, which route A (pair terms) can address.
- **Not concluded:** anything about density, κ or the liquid shell composition (gas phase, section 6 last bullet). Q7 is unchanged; the evidence for explicit polarization remains the condensed-phase literature (Maiti 2023), not this test.
- **Correction (2026-12-06, second reading, issue #23, [second-reading.md](../research/opls-pol/second-reading.md)):** SI Fig. 1 labels EMC's O-CH₃ hydrogens H43 and the ethyl CH₃ hydrogens H42; the diagnostic had them swapped (q' 0.0772 against 0.0711 e). The EMC numbers above become: reproduction −40.36 (1.4 from the paper's −41.74); OPLS&Pol −44.2 (literal) and −46.5 (screened); EC − EMC −12.4 (literal) and −12.8 (RESP q', no Drude). EC, DMC and every other number are unchanged. The outcome (**partial, not a pass**) and what it says are unchanged. The text above is kept as it was written.
