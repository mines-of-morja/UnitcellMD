# IM-A0 — ion model, route A: what M4-0 changes, and the first steps (design)

- **State:** draft of 2026-12-05, written under the author's "yes, continue" to the proposal after M4-0. **Nothing is implemented, no parameter is chosen, no run is submitted.**
  The author's approval is needed before section 4 starts (CLAUDE.md: design first; parameters are the author's).
- **Where it sits:** [route-plan.md](../research/ion-model/route-plan.md) §3A (pair terms) and trial [T6](../research/trials/T6-li-carbonyl-correction.md) (Li⁺–O(carbonyl) terms). This
  document adds one finding (M4-0) to them and proposes the cheapest next steps. It replaces neither.
- **Order is unchanged:** SC-7 (EMC refit) and V-1 on the refit solvent come first (route-plan §2, Q7 reading of 2026-12-04). Everything below that touches a liquid waits for them.

- **2026-12-21, after [ADR 0027](../decisions/0027-ab-initio-first.md) (accepted as amended 2026-12-19):**
  - SC-7 is stopped (Q27.5), so the order above no longer holds. A0.3 is parked
    ([delegated-2026-12-19.md](../decisions/delegated-2026-12-19.md) B6).
  - A0.4 no longer sends the charge question to SC-7: the solvent charges come from our QM ([POL-R1](POL-R1-qm-inputs.md) §2.2).
  - The Li⁺ LJ of Wang & Wu is the Li⁺ LJ of R0 and R1; Li⁺–O(carbonyl) and Li⁺–F in R1 come from our QM curves. M1 keeps JJ06.
  - The route-plan bands used in §3 and §4 are validation bands.

## 1. What M4-0 found, as it bears on route A

Gas-phase Li⁺ binding, Li on the carbonyl O, relaxed complexes (kcal/mol; full table, tests and limits in `tools/ffcheck/README.md`):

| | EC | EMC | DMC | EC − EMC | Li–O (Å) |
|---|---|---|---|---|---|
| our MP2/aug-cc-pVTZ (`tools/qm`) | −48.15 | −41.92 | −41.27 | **−6.24** | **1.76** |
| M0/M1, package charges and LJ (Li JJ06) | −31.84 | −30.60 | −29.86 | −1.24 | 1.94–1.97 |
| same, **Li⁺ LJ of Wang & Wu (σ 1.506 Å, ε 0.165)** only changed | −38.07 | −37.86 | −37.03 | −0.21 | 1.75–1.77 |
| same pair at **q_Li = 0.75 (ζ)**: JJ06 → Wang & Wu Li LJ | −22.97 → −27.70 | −21.78 → −27.27 | −21.24 → −26.66 | −1.19 → −0.43 | 2.02 → 1.81 (EC), 1.99 → 1.79 (EMC) |
| RESP charges q' of Wang & Wu, their LJ, no Drude | −53.13 | −40.56 | −37.80 | −12.57 | 1.73–1.74 |
| + Drude oscillators (OPLS&Pol, literal) | −56.67 | −44.40 | −41.73 | −12.27 | 1.73–1.74 |

Three consequences, each of which is a reading of a gas-phase calculation, not a liquid result:

1. **The Li–O distance is a Li⁺-LJ choice, not an induction effect.** The force fields' 0.194–0.204 nm against QM 0.176 nm is closed (to 0.175–0.181 nm) by swapping the package's Li⁺ LJ for the one
   Wang & Wu use (their SI Fig. 2, taken from Dang). Our 25 November Li⁺ σ scan found no effect on κ_NE and the density scan none on ρ, because JJ06's ε is tiny; at ε = 0.165 kcal/mol the Li–O
   repulsion is hard, and the scan that gave "σ does nothing" did not test that regime.
2. **The EC/EMC discrimination is carried by the carbonyl charges.** With the package charges it is −0.2 to −1.2 whatever the Li LJ; with the RESP charges of the polarizable paper it is −12.6, with or without Drude particles. QM is −6.24.
   So between M1 and RESP there is a charge set that meets the QM difference, and it is a property of the **solvent** charge distribution. That makes it a solvent decision first (strategy M1/M2 and SC-7), not an ion pair term.
3. **The Drude layer is not the first lever.** It adds 3.5–3.9 kcal/mol to every solvent alike (M4-0). Route C stays behind Q7.

**What this does not say.** Nothing about ρ, V_φ, κ or the liquid shell. In the liquid, Li⁺ carries about four carbonyl O that compete, and the gas phase overstates the EC preference (Olguin 2016; route-plan §3A). The T6 cluster calculations
(Li⁺(EC)ₙ(EMC)₄₋ₙ) are the better QM target for any fit; the single-solvent numbers above bound the potential, they do not set it.

## 2. What is a cited value and what is not

- **Li⁺ LJ (σ 1.506 Å, ε 0.165 kcal/mol):** printed in SI Fig. 2 of Wang & Wu, npj Comput. Mater. 12, 248 (2026) (ledger entry `wang2026_gas_phase_li_binding`; read by eye from an image).
  - **Who cites Dang for it (A0.2):** Wang & Wu attribute the Li⁺ parameters to Dang in the main text, not the SI: "Parameters for Li⁺ were taken from Dang" (Methods, p. 14, ref. 61), and Li⁺ LJ is unscaled (K_LJ = 1) "due to its negligible polarizability" (p. 3). The SI cites Dang (SI ref. 52) only at the ion charge table (Supplementary Table 8), and the caption of its LJ table (Supplementary Fig. 2) credits OPLS-AA. Ledger `wang2026_li_model_citation`.
  - **Dang's original (L. X. Dang, J. Chem. Phys. 96, 6970 (1992), doi 10.1063/1.462555, checked in Crossref) is not accessible:** closed access, no repository copy, not in `../Lit`. Its erratum (J. Chem. Phys. 97, 1614 (1992)) was not read either. The paper is cited correctly.
  - **Read from the original's abstract only** (ledger `dang1992_li_model_basis`): nonadditive (polarizable) potentials for ion–H₂O and ion–(H₂O)₂ complexes. They were examined against successive H₂O binding energies of Li⁺(H₂O)ₙ clusters (n = 3–6) and in aqueous solution, and are said to reproduce observed solvation enthalpies and structure. The abstract gives no σ, ε, water model or ion charge.
  - **Secondary, Joung & Cheatham 2008** (ledger `joung2008_dang_li_secondary`):
    - Their Table 1 classifies Dang's Li⁺ as polarizable, fitted to E_ion–water and the water RDF, Lorentz–Berthelot, PBC/Ewald, POL1 water.
    - In their own tests at full charge in non-polarizable water (TIP3P, TIP4PEW, SPC/E), −ΔG_hyd is 109.0–114.7 kcal/mol (Schmid 113.8) and the first shell 1.97–2.00 Å (Marcus 2.08).
    - They do not print σ and ε in the main text, so it is not confirmed that their set is 1.506/0.165.
  - **Consequences:**
    - σ 1.506 Å, ε 0.165 kcal/mol carry Wang & Wu's attribution to Dang, but they are **not verified against the original or its erratum**.
    - Nothing read says the Li⁺ was meant for other water models, other charges, or organic solvents.
    - The Li⁺ was fitted to water clusters with polarizable water, as JJ06 was developed for TIP4P water with full charges (ion-model README §1). Neither was fitted at ζ = 0.75 in an organic solvent, so using either at ζ = 0.75 is a transfer.
    - Q-A0.2's "original read before any production use" is **still open**: it needs a library copy of the paper and the erratum.
  - **Open verification item, 2026-12-22** (Claude Opus 5.5, `claude-opus-5-5`, under PyProgMo's delegation of
    2026-12-21; open to overrule):
    - **Still not read.** `../Lit` of the main checkout was checked on 2026-12-22. Neither Dang 1992 nor its erratum is
      there; the unnamed files in it are other papers. Joung & Cheatham 2008, which is there, prints no Dang σ or ε
      (its Table 5 lists only its own sets).
    - **The conflict:** Q-A0.2 was decided on 2026-12-05 as "the printed Wang & Wu table is enough for a gas-phase
      diagnostic; the original is read before any other use" ([delegated-2026-12-05.md](../decisions/delegated-2026-12-05.md)).
      #76 (2026-12-19) then chose this Li⁺ LJ for R1 ([delegated-2026-12-19.md](../decisions/delegated-2026-12-19.md)),
      and the condition is not met.
    - **What it blocks:** the source of R1's Li⁺ LJ for the pairs not overridden: O ether, C, H and P
      ([POL-R1](POL-R1-qm-inputs.md) §3.1). Until the original is read, R1 cites Wang & Wu's SI Fig. 2, read by eye,
      with the attribution to Dang unverified. Close the item before the review of R1 (POL-D6) and before any R1
      production run of set A, unless the author accepts the printed table as R1's source.
    - **What it does not block:**
      - C0 / R0, a reproduction of Wang & Wu's model as printed. A reproduction gate is a check, outside ADR 0027 a).
      - R1's Li⁺–O(carbonyl) and Li⁺–F terms, which come from our QM curves.
      - M1, which keeps JJ06.
    - **To close it:** a library copy of J. Chem. Phys. 96, 6970 (1992) and of the erratum 97, 1614 (1992), placed in
      `../Lit` (not committed). Read σ, ε, the water model, the Li⁺ charge and polarizability, and the fit targets into
      ledger entry `dang1992_li_model_basis`. If the values differ from 1.506 Å and 0.165 kcal/mol, the author chooses
      R1's value.
- **The package's Li⁺ (JJ06):** the choice of Lehnert 2025, the target benchmark. Changing it means leaving the benchmark's ion model, which is a statement the author should make (Q-A0.1).
- **RESP charges of the carbonates (SI Table 7):** transcribed and checked (`docs/research/opls-pol/`). They belong to a model whose LJ was rescaled (K_LJ) to compensate for the polarization; used in a fixed-charge liquid
  they are the paper's CFF scheme, which the paper itself rejects in the liquid for ionic systems (their Fig. 6 only tests the gas phase). No solvent charge changes here.

## 3. What route A would test that route B and T6 do not

Route-plan Q1/Q2 asks which pair terms. M4-0 adds an option that costs no new parameter number from us: **the cited Li⁺ LJ as a replacement of JJ06's** (one substitution, two numbers, both with a source), tested before
any pair term is fitted. If it meets the Li–O band (route-plan §5: first peak ±0.05 Å of the neutron value, with the caveat that the neutron value is for PC) in the liquid, one of A's three terms is unnecessary. If it does
not, or if it moves ρ or V_φ outside their bands, that is a measured result that justifies the pair terms. It is T6's option A in a different parametrization (a literature pair instead of a fitted σ), and it needs no spec change.

## 4. Steps (all gated on approval; the first two are CPU)

**A0.1 — the Li⁺ LJ sensitivity map, gas phase (CPU, minutes).** `tools/ffcheck/li_binding_drude.py` already takes the Li LJ of either source. Extend to a grid of (σ_Li, ε_Li) around both sets at q_Li = 1 and 0.75:
E_bind, Li–O and EC − EMC per point, for EC, EMC, DMC. It answers: which part of the (σ, ε) plane puts Li–O at 1.76 ± 0.02 Å in the gas phase, and whether any point there also moves EC − EMC. **No parameter is chosen**; it is a map, like the PF₆⁻ size map.
*Done criterion:* a table and a plot in `tools/ffcheck/results/`, a paragraph in its README.

**A0.2 — read Dang's original (literature, no compute).** What the Li⁺ parameters were fitted to (hydration free energy? Li–O distance in water?), with which water model and charge, and whether they are meant for use with another model's charges. Ledger entry with the numbers actually read.
*Done criterion:* ledger entries; the §2 "not read" is replaced by what was read.
*State (2026-12-05, issue #26):* done as far as accessible. The original is closed access: abstract, erratum citation and secondary sources recorded (§2); σ and ε remain unverified against the original.

**A0.3 — one liquid diagnostic with the cited Li⁺ LJ (GPU, 1.6 GPU h, after SC-7 and the author's yes).** 1 M EC:EMC 3:7, 20 °C, ζ = 0.75, M1 + the refit EMC, 3 ns NPT as the density points of SC-4, with the package Li⁺ replaced by the cited one through `pair_overrides`
or an atom-type change (spec 0.1.2; no spec change). Reported: ρ and V_φ against the route-plan bands, the Li–O RDF first peak, EC per Li⁺, and D(Li⁺) and the ion-pair fraction **as observations only** (strategy principle 2: no κ, D or t₊ target).
*Done criterion, fixed now:* the run is a **diagnostic** of whether the Li⁺ term moves the shell, with these outcomes:
- Li–O first peak and EC per Li⁺ move toward their targets and ρ, V_φ stay inside ±0.5 % / ±3 cm³/mol → the Li⁺ LJ substitution goes to the author as a candidate for route A, and route A's Li–O terms shrink to one or none.
- ρ or V_φ leave their bands → report the size of the shift; the substitution is not a free change. Route B (PF₆⁻ size) and A's other terms are then judged on top of it.
- Neither moves → "the Li⁺ LJ is not the lever in the liquid", route A proceeds as in the route plan.

**A0.4 — the carbonyl charge question goes to SC-7/M1, not here.** The finding that EC − EMC is a charge property is recorded in SC-7's design as an input for its author questions. This design takes no step on it.

## 5. What would show that this reading is wrong

- The T6 clusters (n = 1…4, `tools/qm`) put the shell Li–O at a distance the cited LJ misses by more than 0.03 Å: the gas-phase single-solvent match was incidental.
- In the liquid the Li⁺–O repulsion with ε = 0.165 over-orders the shell, or A0.3's ρ shifts by more than the band: the substitution is not transferable to ζ = 0.75.
- Dang's Li⁺ was fitted with an assumption that fixed-charge, ζ-scaled organic solvents violate (A0.2).

## 6. Questions for the author (each with the default I would take; none is taken without a yes)

- **Q-A0.1, leave JJ06?** The target benchmark (Lehnert 2025) uses JJ06; changing Li⁺ means changing the model we compare with. Default: allowed **as a diagnostic (A0.3)**, not as the production ion model until the author decides after its result.
- **Q-A0.2, source:** is the printed table of Wang & Wu (with Dang cited, original read in A0.2) a sufficient source for a diagnostic, given "every parameter cites a source"? Default: yes for A0.3, the original read before any production use.
- **Q-A0.3, order:** A0.3 waits for SC-7's EMC and the GPU queue (p0 reruns first). Default: yes; A0.1 and A0.2 do not wait.
- **Q-A0.4, scope:** do A0.1 and A0.2 start now? Default: yes, they are CPU and literature only and choose nothing.
