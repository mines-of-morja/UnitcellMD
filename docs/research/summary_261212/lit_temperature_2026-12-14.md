# Literature: temperature dependence of transport and density, LiPF6 in carbonates

Date: 2026-12-14. Scope: published conductivity, viscosity and density vs temperature for LiPF6 in
carbonate electrolytes comparable to the Gruber 2026 electrolyte (EC:DMC:EMC 30:35:35 vol % + 1.5 wt %
VC), and what published MD reports on these quantities vs T.

Sources: ledger `docs/research/summary/literature.json` (ids in brackets) and the local texts in
`../Lit` (pdftotext). Numbers marked "derived" are our arithmetic on values read from the local files.
"not checked" means the number is not in the local texts or could not be read reliably.

Caveats found while reading:
- The Logan file in `../Lit` is J. Electrochem. Soc. 165, A3350 (2018), the advanced electrolyte model
  paper. Its EC:EMC data are shown only as figures. The ledger numbers for Logan
  (`logan2018a21_eta_ec_emc_3_7`) come from a different paper (A21), which is not in `../Lit`, and they
  are marked `checked_vor: false`. The ledger note says the two readings differ by about 8 %. Do not
  quote the Logan viscosities as checked.
- Landesfeind Eq. 15 is printed in the PDF, but the pdftotext extraction of the formula is garbled, so
  I did not evaluate it. Only the fit parameters are quoted.
- The Gruber SI1 CSV covers the Gruber mixture itself. Its conductivity is from EIS. Its viscosity and
  density are from a Stabinger SVM 3001.

## 1. Table

| Source (ledger id) | System | T range | Quantity | Result |
|---|---|---|---|---|
| Gruber 2026, SI1 CSV (`gruber2026_si1_eta_rho_ec_dmc_emc_vc`) | LiPF6 in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, measured | σ: −20 to 45 °C; η, ρ: −20 to 60 °C; c 0.25–3.0 M | σ, η, ρ (exp.) | At 1.0 M: σ = 3.33, 6.51, 11.09, 14.99 mS/cm at −20, 0, 25, 45 °C. η = 10.85, 5.31, 2.83, 1.94 mPa s at −20, 0, 25, 45 °C. ρ = 1.281, 1.258, 1.229, 1.206 g/cm³ at −20, 0, 25, 45 °C. |
| Gruber 2026, derived from SI1 CSV | same, 1.0 M | −20 to 45 °C | apparent Ea | Arrhenius slope of σ: 15.0 kJ/mol (derived, 11 points). Of η: 16.9 kJ/mol over −20 to 60 °C (derived). Of η at 15–25 °C: 16.1 kJ/mol, matching the ledger note (derived). |
| Gruber 2026, Table I (`gruber2026_table1_dcw_mass_action`) | same mixture, 110 points | −20 to 45 °C; 0.25–3.0 M | DCW and mass-action fits | DCW: A = 1.285, α = 0.922, γ = 2 (fixed). Mass action: Ka = 0.04 ± 0.012 L/mol, Λ∞ = 27.64 mS cm⁻¹ M⁻¹ (mPa s)^α_W, α_W = 0.834. Three-point fit (text of PDF p. 7, not Table I): Ka = 0.094 ± 0.014 L/mol. Ka is a fit, not a measured ion-pair population (ledger note). |
| Landesfeind & Gasteiger 2019, Table II (`landesfeind2019_kappa_eq15_ec_emc`) | LiPF6 in EC:EMC 3:7 w:w, measured | −10 to 50 °C; 0.1–3.0 M | κ(c,T) fit, Eq. 15 | p1…p6 = 0.521, 228.0, −1.06, 0.353, −0.00359, 0.00148; R² = 0.997. Evaluation not checked (formula garbled in extraction). |
| Landesfeind & Gasteiger 2019, Eq. 20 (`landesfeind2019_tplus_1M_20C_ec_emc`) | same, 1 M | 20 °C | t₊ (galvanostatic) | 0.16 measured, 0.22 from the fit. |
| Landesfeind & Gasteiger 2019, SI density (`landesfeind2019_density_fit_ec_emc_3_7`) | same | 0–50 °C; 0.1–3 M | ρ fit | ρ = 1.41 + 0.0912 c − 0.00109 T (g/cm³, c in M, T in K); R² = 0.997. Rounding ±0.0065 g/cm³ at 1 M, 20 °C. |
| Nyman, Behm & Lindbergh 2008 (`nyman2008_kappa_eq22_ec_emc_25C`) | LiPF6 in EC:EMC 3:7, measured | 25 °C only; 0.2–2.0 M | κ(c) | Maximum 9.5 mS/cm at 1.0 M. Eq. 22 at 1 M gives 0.949 S/m (ledger note). No T dependence. |
| Hou et al. 2021 (`hou2021_table_s4_kappa_gen2`) | 1.2 M LiPF6 EC:EMC 3:7 | measured at two T, corrected to 25 °C | κ | 9.79 mS/cm at 25 °C after linear correction. |
| Logan et al. 2018, local file A3350 (`logan2018a21_eta_ec_emc_3_7`) | LiPF6 in EC:EMC 30:70 wt % (Table I), measured | conductivity bath 0–40 °C; viscosity 10–40 °C; 0–2.0 m | κ, η | Local file: data shown only as figures, not read. Ledger values from A21, not checked: η at 1.0 m = 3.88, 3.05, 2.47, 2.06 cP at 10, 20, 30, 40 °C. |
| Lehnert et al. 2025, SI Table S8 (`lehnert2025_table_s8_eta_fit_logan`) | LiPF6 in EC:EMC 3:7, fit to Logan data | 10–40 °C; c ≤ 2.0 m | η Arrhenius fit | Ea = 13.0, 16.1, 20.8, 24.0 kJ/mol at 0.5, 1.0, 1.5, 2.0 m. A fit, not data. |
| Lehnert et al. 2025, MD (`lehnert2025_table_s1_ec_emc`, Table I, Table S3) | LiPF6 in EC:EMC 3:7, OPLS-AA, ζ = 0.75 (tuned at 1 M against Ringsby 2021) | −20 to 20 °C; 0.1–3.0 M | κ, t₊ | MD matches experiment for c < 2.0 M and overestimates κ at 3.0 M (EC:EMC). The ζ is one value for all T and c (SI S1.1: "omits any temperature dependent solvent screening effects"). t₊VOL = 0.373 (MD) vs 0.343 (eNMR) at 20 °C (`lehnert2025_tplus_vol_ec_emc`). |
| Lehnert et al. 2025, SI (`lehnert2025_shell_fig_s10`) | same, 1 M, 20 °C | 20 °C | Li⁺ coordination within 0.516 nm | EC 2.3, EMC 2.6, PF6 0.7 (read from plot, ±0.1). Free-ion fraction highest at low T and intermediate c (main text, Fig. 7). |
| Borodin & Smith 2009 (`borodin2009_applep_conductivity`, Table 6) | EC/LiPF6 and DMC/LiPF6 at 1 M, APPLE&P (polarizable), MD | 298–363 K | σ = NE with R_d (not Onsager) | σ overestimated by up to 37 % for pure EC and DMC; mixed solvent in better agreement. Earlier non-polarizable MD cited as a factor 6 lower at 1 M. T dependence is in Fig. 12b, not read numerically. |
| Maiti et al. 2023 (`maiti2023_methods_nonpolarizable_vs_applep`, `maiti2023_esi_table2_eta_applep`) | LiPF6 in EC:EMC 24:76 wt %, APPLE&P vs OPLS-AA, MD | 333 K for σ; 50–80 °C for η (APPLE&P) | σ; η | Polarizable σ agrees with experiment. OPLS-AA is up to nearly one order of magnitude lower at high salt; charge scaling 0.8 raises it but it stays lower. APPLE&P η (cP) at 1.93 M: 3.64, 2.62, 2.25, 2.05 at 50, 60, 70, 80 °C (ESI Table 2). OPLS-AA η is only in Fig. 5a, not read. |
| Dajnowicz et al. 2022 (no ledger entry for the T data) | EC, PC, DEC + 1 M LiPF6, QRNN NN potential vs OPLS4 | 273–353 K | self-diffusivity | Text only: OPLS4 under-predicts ion and solvent diffusion over 273–353 K. QRNN agrees with experiment for DEC + 1 M. QRNN over-predicts at 333–353 K, linked to under-predicted DEC viscosity. Numbers: not checked (Fig. 5). Not a fixed-charge model. |
| Wang & Wu 2026, OPLS&Pol (`wang2026_oplspol_validation_scope`) | LiPF6 in EC/EMC/DMC, polarizable Drude | 333.15 K (3:13:20), 303.15 K (7:20:40), 298.15 K (1:3:7 EC:DMC) | NE conductivity only; density at 298 K | No Onsager κ and no viscosity of carbonate electrolytes. No T series. VC not covered. Neat densities (SI Table 12): EC 1.3158, EMC 1.0266, DMC 1.067 g/cm³ (model values, unlabelled T). |

## 2. Fixed-charge failure at low T: what the texts support

What the local texts support:
- Fixed-charge carbonate MD gives too little ionic mobility at high salt. Maiti 2023 finds OPLS-AA
  conductivity up to about one order of magnitude below the polarizable model and experiment at
  333 K. Charge scaling by 0.8 helps but does not close the gap. Borodin & Smith 2009 cite an earlier
  non-polarizable result a factor of 6 lower at 1 M.
- The standard fix is a global charge scaling. Lehnert 2025 uses ζ = 0.75, tuned at 1 M across
  −20 to 20 °C. They state that a single ζ "omits any temperature dependent solvent screening
  effects" (SI S1.1). Their ζ fixes the conductivity level at 1 M, not its temperature dependence.
- Lehnert 2025 warns that their low-T parameters "have to be treated with care", because
  supercooling and crystal nucleation are not captured (their main text; the SI concentration-cell section notes ice formation
  in experimental concentration cells at T ≤ −10 °C for dilute blends).
- Viscosity and ion mobility: Lehnert 2025 (SI S1.9) relates conductivity and self-diffusion to
  viscosity via Stokes–Einstein, with a radius fitted to experimental viscosity. Gruber's ledger
  η(T) at 1 M gives Ea ≈ 16 kJ/mol. Our own (not published) κ_NE / σ data for M1 are in
  `docs/research/summary_261212/novelty.md` (N2, N3); that note reports a steeper M1 activation energy.
  No local text reports a published fixed-charge activation energy for this electrolyte, so the claim
  that fixed charges give too large an Ea is not supported by a cited number in the local texts.
- Dajnowicz 2022 (not fixed charge) also finds OPLS4 under-predicts ion diffusion over 273–353 K,
  with the gap traced in part to the viscosity error. This is the closest published statement that
  the viscosity error and the mobility error are linked. Numbers: not checked.

Not found in the local texts: a published Ea for fixed-charge LiPF6 carbonate MD, a published
conductivity-vs-T series for EC:DMC:EMC + VC, and any MD of VC with LiPF6 (Wang & Wu 2026 omit VC).

## 3. Derived numbers (our arithmetic on read values)

- Gruber SI1, 1.0 M: Arrhenius Ea of σ over −20 to 45 °C = 15.0 kJ/mol (least squares on ln σ vs 1/T,
  11 points). `novelty.md` N3 quotes a measured σ Ea of 15.4 kJ/mol. The fit range or method may differ,
  and I did not find where 15.4 comes from. Reconcile before quoting either number.
- Gruber SI1, 1.0 M, η: Ea = 16.1 kJ/mol over 15–25 °C, matching the ledger note.

## 4. MD results

The 20 ns results and the comparison with this literature are in `docs/research/summary_261215`. On the measured
activation energy of σ: 15.0 kJ/mol uses all eleven 1 M points, 15.4 only the four model temperatures (−20, 0, 25,
45 °C). Both are right. Over 0, 25 and 45 °C it is 13.5.
