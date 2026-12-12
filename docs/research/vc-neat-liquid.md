# Vinylene carbonate (VC): measured density and ΔH_vap, literature state (SC-9, issue #22)

VC (1,3-dioxol-2-one, CAS 872-36-6, M = 86.05 g/mol) is 1.5 wt % of the Gruber electrolyte, modelled with LigParGen and
never checked as a neat liquid. The rule of 2026-12-04: no VC value counts as validated until its density and heat of
vaporization are compared with measurement. This note records what was found and read on 2026-12-06. Nothing here is
a parameter, and no run was made.

## Result against the acceptance of issue #22

| quantity | found | status |
|---|---|---|
| ΔH_vap | 41.3 ± 2.1 kJ/mol from vapor pressures at 308–400 K (Choi and Joncich 1971), via the NIST WebBook; 46.9 kJ/mol at 323 K (Stephenson and Malanowski 1987), via the WebBook | **in the ledger, secondary** (`nist_webbook_vc_dhvap`). No value at 298 K exists; the original paper was not read. |
| density at 20 and 25 °C | no peer-reviewed or evaluated measurement found | **none exists that we could find or read.** Not in the ledger. The closest sources are below. |

## ΔH_vap

- **Read:** the NIST Chemistry WebBook pages for C872366 (phase change, condensed and gas phase), 2026-12-06. Its two
  ΔvapH tables:
  - **table A (standard conditions):** 41.3 ± 2.1 kJ/mol (method V, Choi and Joncich 1971, compiled ALS); 41.4 (DRB, same
    source);
  - **table B (by temperature):** 41.3 kJ/mol over 308–400 K (method MM, mercury manometer, Choi and Joncich 1971, compiled
    AC); 46.9 kJ/mol at 323 K (method A, least squares on vapor pressures 308–350 K, Stephenson and Malanowski 1987).
- **Consistency of the WebBook's own numbers:** ΔfH(gas) − ΔfH(liquid) = −418.61 − (−460) = 41.4 kJ/mol, the 41.4 row.
  All three values come from the same 1971 paper, so this check is internal, not independent.
- **What is not known:**
  - The 41.3 is a mean over 308–400 K, not a value at 298.15 K. A value at 298.15 K would be higher. The size of the
    correction needs ΔC_p of vaporization, which the WebBook does not give for VC, so it is not estimated here.
  - The two sources differ by 5.6 kJ/mol at about 323 K, beyond the quoted ± 2.1. The 1987 value has no uncertainty.
- **The original:** J. K. Choi, M. J. Joncich, J. Chem. Eng. Data 16, 87–90 (1971), doi 10.1021/je60048a026 (checked in
  Crossref 2026-12-06). It was not read: ACS refuses automated access, and the paper is not in `../Lit`. For a ledger
  entry with `checked_vor: true`, the author would have to add the PDF to `../Lit`.
- **Usable for SC-9 as:** a band, about 41–47 kJ/mol near 310–350 K. It is not a 298 K target. A model ΔH_vap computed
  at 298 K should be compared with that statement.

## Density

**Searched, 2026-12-04 and 2026-12-06:**
- general and journal-restricted web searches: J. Chem. Eng. Data, J. Chem. Thermodyn., densities and excess volumes of
  VC + carbonate binaries;
- the NIST WebBook (it has no density for VC);
- NIST ThermoML, by web search only: no record for 1,3-dioxol-2-one turned up;
- the ECHA REACH registration dossier of VC: refuses automated access (HTTP 403), not read;
- the DECHEMA DETHERM tables: subscription, not opened.

**No measured density of neat VC against temperature was found in a peer-reviewed or evaluated source.**

**Closest sources (not ledger sources; for orientation only; seen as web-search snippets, not read in full):**
- Supplier and safety data sheets, all without method or temperature control stated: 1.355 g/mL at 25 °C ("lit.",
  Sigma-Aldrich listing) and 1.36 g/cm³ at 20 °C (Chemos SDS). The aggregator stenutz.eu repeats 1.355 g/mL without a
  temperature or citation.
- These sheets disagree on the melting point: about 15 °C, 19–22 °C and 22 °C in different sheets. So at 20 °C VC may be
  supercooled or solid, and a 20 °C liquid density may not be a plain measurement.
- A supplier kinematic viscosity of 1306 mm²/s (PCC brochure) is several hundred times that of the other cyclic carbonates
  (×1.36 g/cm³ it would be about 1.8 Pa s) and contradicts the SDS; it is not used.
- **Not searched to the end, and the most promising leads:**
  - the ECHA dossier: density endpoints there are often measured to OECD 109 and say so;
  - DETHERM;
  - the experimental sections of battery papers that report densities of VC-containing solvent mixtures.

  All three need a person with a browser or a subscription.

## Consequence for SC-9 (stated, not decided here)

- The acceptance "density within 2 % of the measured value at the run temperature" cannot be applied: there is no
  measured value to apply it to.
- If the author accepts the supplier value as a band (1.355–1.36 g/cm³ at 20–25 °C, no stated uncertainty), the check
  would be "within 2 % of a vendor value". That would have to be labelled as such and not counted as validation under
  the rule of 2026-12-04.
- ΔH_vap can be compared only as a band, with the temperature mismatch stated.
