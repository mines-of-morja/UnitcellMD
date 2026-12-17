# What is new, and what is known: Gruber electrolyte, fixed-charge MD (M1)

Status 2026-12-15, preliminary. N2, N3, N4 and N6 were replaced on this date: the 12 December values came from
1.5 ns runs, and the viscosity had wrongly been listed as not computed. Numbers and figures:
`docs/research/summary_261215/build.py`.

## 1. Short answer

Simulating LiPF₆ in carbonate mixtures with OPLS-AA-type fixed charges is well trodden. The known
failure modes are also well documented: ions too slow, the ζ-scaled charges as a fix, and the
viscosity as the usual culprit. What appears new is the *specific* combination below: the
Gruber 2026 electrolyte (EC:DMC:EMC 30:35:35 + 1.5 wt % VC) run across −20 to 45 °C, and checked
against that paper's two fitted models (density-corrected Walden and mass action). I found no
MD study of this electrolyte, and no MD study that includes VC with LiPF₆ in a carbonate
mixture. Both claims rest on a small search (one local literature sweep and two web searches),
so treat them as provisional.

## 2. Candidate new results

| # | Result (our data) | Closest known work | Status |
|---|---|---|---|
| N1 | Fixed-charge M1 reproduces the density of the Gruber electrolyte within 0.1–0.3 % at −20…45 °C without fitting to it (`2026-12-12_gruber-vc-Tscan-M1`, NPT studies) | Lehnert 2025 (EC:EMC, density matched by construction via particle numbers); Gruber 2026 (experiment only) | New for this electrolyte. Caveat: EMC alone is 2.8 % too dense, so agreement may rest on compensating errors |
| N2 | Conductivity gap as a function of T: collective κ / σ_exp = 0.05, 0.20, 0.49, 0.45 at −20, 0, 25, 45 °C (formal charges); Nernst–Einstein 0.14, 0.33, 0.61, 0.83. 20 ns runs; −20 °C is not yet diffusive | Borodin 2009 cites earlier MD a factor of 6 too low at 1 M; Maiti 2023 finds unscaled OPLS nearly ten times too low at high salt content; Lehnert 2025 and others at one T (`docs/STATUS.md` 2026-11-27) | Partly known. The T-dependence of the gap is new here for this mixture |
| N3 | Apparent activation energy, 0 to 45 °C: κ_NE 28.2 ± 1.1 and D(Li⁺) 30.9 ± 1.2 kJ/mol, against 13.5 kJ/mol for the measured σ. About twice too steep. (−20 to 45 °C: 33.3 and 36.1 against 15.4, but the −20 °C run is not yet diffusive) | Not found for this mixture. Lehnert 2025 uses ζ = 0.75 at all T and says it omits T-dependent screening; Borodin 2009 and Maiti 2023 give no activation energy for this mixture | New as a number for this electrolyte. The attribution to fixed charges is our inference and is untested |
| N4 | MD free-Li⁺ fraction rises on cooling: 0.82, 0.85, 0.86 and about 0.93 at 45, 25, 0 and −20 °C. Implied K_a 0.27, 0.21, 0.18 and about 0.07 L/mol, against Gruber's T-independent fit of 0.04–0.094 | Lehnert 2025 (EC:EMC, ζ = 0.75) finds the same trend. Gruber 2026 states K_a is a fit, not a population. Krachkovskiy 2017 and Su 2018/2019 give NMR-based ion-pairing for EC:EMC | The trend is known. Testing a fitted K_a against a simulated population is new. Needs care: free-Li⁺ and mass-action α must be defined the same way |
| N5 | Stefan–Maxwell coefficients from MD of this mixture: not determined at six 20 ns segments; pseudo-ternary 1/Đ undetermined | Gruber 2026 reports no Stefan–Maxwell set, so there is nothing to test against | New as a negative result: the data are not sufficient yet |
| N6 | Walden test at 25 °C with the model's own η: 6.4 ± 1.4 mPa·s (3 segments meeting all criteria; 6.8 ± 1.4 with all 5 intact), 2.25 ± 0.48 times measured. Measured σ is 2.03 ± 0.27 times the model's, so the low κ is explained by the viscosity, with formal charges | Borodin 2009 and Maiti 2023 compute η by MD for EC/DMC and EC:EMC | Not new in method. First value for this mixture; weak support, because ratios from 0.9 to 3.1 would also pass |

## 3. Known, and not a result of ours

- Fixed-charge carbonate MD underestimates ionic mobility or overestimates viscosity. Documented in
  Borodin 2009 (APPLE&P), Maiti 2023 (OPLS-AA vs APPLE&P), Lehnert 2025 (ζ = 0.75).
- Scaled ion charges (ζ) as an empirical correction. Lehnert 2025 uses it.
- Yeh–Hummer finite-size correction of D with the model's own η. Borodin 2009 applies it (+10–16 % on D).
  We use it too, so it is not new.
- Polarizable OPLS&Pol for carbonates, with explicit polarization. Wang 2026 (npj Comput. Mater.
  12, 248) covers carbonates; its published set does not include VC (per our notes).
- Neural-network potentials for carbonate electrolytes. Dajnowicz 2022 (J. Phys. Chem. B 126, 6271).
- Parameterization of LiPF₆ in carbonate blends against experiment (EC:EMC, EC:DMC:PC, EC:EMC:MP),
  arXiv:2512.13225. Closest in spirit to N1–N4; it is a fit to experiment, not a test.
- Low-temperature transport of EC/EMC/FEC electrolytes by MD and machine learning, arXiv:2609.02824.
  Relevant to N2 and N3 for a different mixture.
- The mass-action and density-corrected Walden models themselves: Gruber 2026 (J. Electrochem. Soc.
  173, 120518). Our work tests them; it does not propose them.

## 4. Gaps in our own evidence, which weaken the novelty claims

- **Viscosity** of M1 is known only at 25 °C and with a 20 % error, from the readable parts of damaged files. Whether
  viscosity explains the T-dependence in N2 and N3 is open.
- **Transport at −20, 0, 45 °C** rests on one 20 ns run each, so the errors probably understate the uncertainty. At
  −20 °C the ions are not yet diffusive (β = 0.65 in the fit window): D and κ_NE there are upper limits.
- **VC parameters** are LigParGen-derived (CM1A-LBCC); they have not been validated against any
  VC property, so every VC-containing result inherits that uncertainty.
- **Density agreement** may hide compensating errors (EMC over-cohesive, see N1).

## 5. Suggested priorities, for novelty

1. Viscosity of M1 repeated at 25 °C with complete files, and added at 0 and 45 °C. Tests whether viscosity explains
   N2 and N3.
2. Two more 20 ns runs each at 0 and 45 °C, for errors from independent runs. −20 °C needs a much longer run.
3. A check of VC parameters against a VC property (density or ΔH_vap of pure VC), before any claim
   about VC.

## 6. Sources

Local literature (`../Lit`, text read with `pdftotext`):
Gruber 2026 (`Gruber_2026_J._Electrochem._Soc._173_120518.pdf`, `..._SI1.csv`);
Lehnert 2025; Borodin 2009; Maiti 2023; Dajnowicz 2022; Wang 2026 (`Wang_2026_npj_Comput._Mater._12_248`);
Krachkovskiy 2017; Su 2018/2019; and the curated ledger `docs/research/summary/literature.json`.

Web search (2026-12-12):
- [Combining Molecular Dynamics and Experimental Methods for the Parametrization of Binary Carbonate-Based Electrolytes (arXiv:2512.13225)](https://arxiv.org/pdf/2512.13225)
- [Low-Temperature Transport in Li-Ion Battery EC/EMC/FEC Electrolytes: Molecular Dynamics and Machine-Learning Modeling (arXiv:2609.02824)](https://arxiv.org/pdf/2609.02824)
- [Gruber et al., J. Electrochem. Soc. 173, 120518 (KIT repository)](https://publikationen.bibliothek.kit.edu/1000194849/184334138)
- [Extension of the TraPPE Force Field for Battery Electrolyte Solvents](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10026065/)

The search found no MD study of VC with LiPF₆ in a carbonate mixture. A follow-up search ("vinylene
carbonate molecular dynamics force field") is worth running before any novelty claim about VC.
