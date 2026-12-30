# The Gruber campaign: ρ, η, P, σ, t₊, TDF, D and Stefan–Maxwell of LiPF₆ in EC:DMC:EMC + VC over c and T (plan)

- **Status:** **Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19)**: Q1–Q10 answered in §10. The author adopted the
  proposed answers; Claude chose the cost scope under the author's delegation of 2026-12-19. Written as a proposal on
  2026-12-12. Design and reference data only: no campaign run, no parameter. The campaign is step D7 of [polarizability.md](polarizability.md) for the Gruber electrolyte (its Q8: "the
  Gruber electrolyte waits for R1").
- **The author, 2026-12-12 (in spirit):** run dynamics on the initial target and predict, as functions of temperature and
  concentration, density, viscosity, pressure, the electrochemical parameters (σ, t₊, thermodynamic factor, salt
  diffusion) and the Stefan–Maxwell coefficients of the electrolyte of Gruber et al. 2026: LiPF₆ in EC:DMC:EMC
  (30:35:35 vol %) with 1.5 wt % VC, 0.25–3.00 mol/L, −20 to 45 °C. Gruber's two models (the density-corrected Walden
  equation, DCW, and the mass-action model) are targets to compare with, not things to fit to. The aim stays ab initio
  prediction: parameters from QM, experiment as the test.
- **Reads with:** [polarizability.md](polarizability.md) (plan, T1–T8, D0–D8, answers §8),
  [POL-R1-qm-inputs.md](POL-R1-qm-inputs.md) (R1), [A1.7-tdf.md](A1.7-tdf.md) (TDF),
  [A8-spectra-and-stefan-maxwell.md](A8-spectra-and-stefan-maxwell.md) (Đ_ij), [V-1](V-1-viscosity-gpu.md) (Green–Kubo
  η), ADR 0013 (t₊ frames), ADR 0017 (1 fs), ADR 0020 (thermostat targets), the M1 studies
  `studies/2026-12-03_gruber-*`, `2026-12-04_gruber-*`, `2026-12-08_gruber-*` and the summary `summary_260412`.
- **Paper:** M. Gruber, D. Rutz, F. Hofmann, A. Weber, J. Electrochem. Soc. 173, 120518 (2026), doi
  10.1149/1945-7111/ae7d5b, and its SI1 (CSV, CC BY 4.0). Read 2026-12-12; every number used here is in the ledger
  (§2.3).
- **Numbers of §4 and §8** come from [`docs/research/gruber/plan_numbers.py`](../research/gruber/plan_numbers.py), which
  reads the ledger. Nothing in those tables is typed by hand.

## 1. Question

What does the polarizable model R1, built from our QM and nothing fitted to this electrolyte, predict for

| quantity | symbol | measured for this electrolyte? |
|---|---|---|
| density | ρ(c, T) | yes, 10 c × 17 T (Gruber SI1) |
| shear viscosity | η(c, T) | yes, 10 c × 17 T (Gruber SI1) |
| pressure (read as the equation of state, §6.1) | P(ρ, T), κ_T, α_P | ρ(T) at 1 atm only |
| ionic conductivity, Onsager, ions at ±1 | σ(c, T) | yes, 10 c × 11 T (Gruber SI1) |
| transference number | t₊ | **no** (gap; proxy only) |
| thermodynamic factor | TDF | **no** (gap; proxy only) |
| salt diffusion coefficient | D± | **no** (gap; proxy only) |
| self-diffusion coefficients | D_Li, D_PF₆, D_EC, D_DMC, D_EMC, D_VC | **no** (gap; proxy only) |
| Stefan–Maxwell diffusivities | Đ_ij | **no** (no measurement exists) |
| ion-pair fraction and its T dependence | α_MD(c, T), K_a^MD(T) | only as Gruber's fitted K_a, α_diss (§6.8) |
| DCW and mass-action parameters | A, α, γ; K_a, Λ∞, α_W | fitted by Gruber to their σ, η, ρ |

and how far is each from experiment, with the fixed-charge M1 model beside it as the control?

## 2. What exists

### 2.1 M1 control, 1 M, 25 °C (the only completed state point)

Model M1 + VC: OPLS-AA (EC Caleman 2012; DMC, EMC, VC LigParGen), Li⁺ Jensen–Jorgensen, PF₆⁻ CL&P, ion charges × 0.75.
Box 91 LiPF₆, 374 EC, 345 DMC, 281 EMC, 19 VC (12 975 atoms), built at a guessed density, so the simulated
concentration is 1.030 mol/L, not 1. Six 20 ns NVT segments from three NPT packings. Sources: the study result files
`studies/2026-12-03_gruber-vc-nvt-25C/result/`, `studies/2026-12-04_gruber-vc-nvt-25C-b/result/` (local, not in git)
and the summary `summary_260412` built from them (local).

| quantity | M1 | Gruber SI1, 1 M, 25 °C | reading |
|---|---|---|---|
| ρ (3 NPT replicas) | 1.2298 ± 0.0003 g/cm³ | 1.22916 | +0.05 % (at 1.03 M) |
| σ, Onsager, formal charges | 0.545 ± 0.071 S/m | 1.109 ± 0.004 S/m | −51 % |
| σ, Nernst–Einstein | 0.673 ± 0.015 S/m | | |
| t₊ (centre of mass) | 0.56 ± 0.19 | not measured | scatter 0.18–1.45 between segments |
| D_Li, D_PF₆ (10⁻¹⁰ m²/s, no finite-size correction) | 0.673 ± 0.017, 1.068 ± 0.024 | not measured | |
| Đ_ij (pooled L, bootstrap) | Li–PF₆ undetermined; Li–solvent 0.56, PF₆–solvent 0.93 (10⁻¹⁰ m²/s) | not measured | |
| free Li⁺ fraction (Li–P cutoff 0.46–0.47 nm) | 0.846 ± 0.003 | α_diss = 0.963 (Gruber K_a = 0.040) | K_a^MD ≈ 0.21 L/mol, computed here from `result/structure_*.json` with Eq. 4 |
| η (Green–Kubo, 3 × 1 ns) | **runs done, not analysed:** their `thermo.tsv` give `Input/output error` on kernel 7.3.4 (STATUS 2026-12-11) | 2.831 mPa s | missing |

- **Lessons for the plan:** density is the easy part; σ is off by a factor two with ζ = 0.75 (and would be further off
  at ζ = 1); six 20 ns segments give σ to ±13 % and t₊ to ±0.19 (summary_260412 §4), so the collective quantities set
  the run lengths; Đ_ij need the pooled-L bootstrap of delegated-2026-12-08-gruber G5.
- The M1 box is 3 % too concentrated because its ion count used a guessed density (1.20 g/cm³). The composition rule of
  §4 fixes that.

**First temperature data (running on 2026-12-12):** `studies/2026-12-12_gruber-vc-Tscan-M1` (data on the Linux disk;
its README states question, protocol and analysis). M1, the same 1.03 M box (seed s1), 2 ns NPT (ADR 0020 statics,
Langevin BAOAB) at −20, 0 and 45 °C, one seed each. Its `result/SUMMARY.md` reports ρ(T), the free-Li⁺ fraction, D and
Nernst–Einstein σ against SI1. It is the first data point of the campaign's temperature axis and is not repeated here:
it does not give η, Onsager σ or Đ_ij (the README defers them to ≥ 20 ns NVT), and its composition and short single-seed
runs differ from §4 and §6. Its ρ(T) and D(T) inform the M1 control arm of A1 (§5) and whether 2 ns of NPT
equilibrates the −20 °C point; the plan below does not depend on its outcome.

### 2.2 What Gruber et al. measured, and what not

| quantity | method | states | ledger |
|---|---|---|---|
| σ | EIS 1 kHz–7 MHz, TSC 1600 cell, KCl calibration; 3 spectra per point (8–9 at 25 °C) | 0.25, 0.5, 0.75, 1.0, 1.2, 1.5, 1.75, 2.0, 2.5, 3.0 M × −20, −15, −10, −5, 0, 5, 10, 15, 25, 35, 45 °C (110) | `gruber2026_si1_sigma_grid` |
| η, ρ | Stabinger SVM 3001 (ASTM D7042) with U-tube density | the 10 c × −20 to 60 °C in 5 K steps (170); −20…45 °C in the ledger | `gruber2026_si1_eta_rho_grid` (and the older `gruber2026_si1_eta_rho_ec_dmc_emc_vc`) |
| DCW: A, α, γ | OLS in log₁₀σ (Eq. 2) | all 110 σ; also the three-point fit 0.25, 1.2, 3.0 M | `gruber2026_table1_dcw_mass_action` |
| mass action: K_a, Λ∞, α_W | nonlinear LSQ (Eqs. 4, 5, 7), one global K_a | the same | the same |
| not measured | t₊, TDF, D±, self-diffusion, ion pairing (spectroscopic or NMR), vapour pressure, salt-free solvent | | `gruber2026_measurement_scope` |

- **Units of the DCW fit** are not printed (A "absorbs all unit-dependent … constants"). With σ in mS/cm, c in mol/L, η
  in mPa s and ρ in g/cm³ the printed Table I parameters reproduce Table I's RMSE from the CSV exactly (0.0200 log
  units, 0.236 and 0.233 mS/cm; ledger note). These are the units of the comparison.
- **c is nominal** (Theory, PDF p. 3) and the same at every T; the paper does not say at which temperature it was made up.
- **The paper's own caveats:** σ at 3.00 M and T ≤ −10 °C carries extra uncertainty (capacitive spectra, PDF p. 7); the
  full-data K_a (0.040 ± 0.012) and the three-point K_a (0.094 ± 0.014) differ by 2.9 combined SE; per-temperature K_a
  values are not printed, only "no systematic variation with T".

### 2.3 Ledger entries added for this campaign (2026-12-12)

| id | content | verbatim check |
|---|---|---|
| `gruber2026_si1_sigma_grid` | σ, its SD, n at all 110 (c, T) | written from SI1.csv by script; sha256 prefix 8c1318676a5252fd; header and main-text quotes in `location` |
| `gruber2026_si1_eta_rho_grid` | η, ρ, n at 10 c × 14 T (−20…45 °C) | the same; equal to the older entry where they overlap (asserted) |
| `gruber2026_table1_dcw_mass_action` | Eqs. 2, 4, 5, 7; Table I; free-γ, Walden-only, three-point fits; α_diss at 0.25 and 3 M | quotes of Table I and PDF pp. 6–7; equations and table against page images; RMSE reproduced |
| `gruber2026_measurement_scope` | what was measured and what not | quotes of PDF pp. 4, 10 |
| `lehnert2025_si_table_s2_component_densities` | pure-solvent densities used for vol % → mole ratio | quote of SI Table S2, p. 2 |

Already in the ledger and used here as **proxies only** (other solvent, never a band): Landesfeind 2019 EC:EMC 3:7 w:w
(t₊ Eq. 20/22 and the measured 0.16 at 1 M, 20 °C; TDF Eq. 19/21; D± Eq. 18), Nyman 2008 (EC:EMC 3:7, 25 °C), Uchida
2021 (LiPF₆ 1.0 mol/kg in EC:DMC at x_EC = 0.355, 298 K: D_Li, D_PF₆, D_EC, D_DMC, η, κ;
`uchida2021_si_lipf6_ec_dmc_1molal`), Krachkovskiy 2017 (ion pairing from NMR + conductivity, EC:EMC 3:7 and EC:DMC
1:1; `krachkovskiy2017_ion_pairing_ec_emc`).

### 2.4 Gaps

1. **t₊, TDF, D±:** no measurement for EC:DMC:EMC + VC. Nearest: Landesfeind 2019 (EC:EMC 3:7 w:w, no DMC, no VC), whose
   own fits disagree by the width of our T4 and T5 bands (targets README).
2. **Self-diffusion:** none for this electrolyte. Nearest: Uchida 2021 (EC:DMC, no EMC, no VC, 1 mol/kg, 298 K).
3. **Đ_ij:** no measurement for any carbonate electrolyte in the ledger.
4. **Ion pairing:** Gruber's α_diss is a parameter of a Walden-type fit. The only direct estimate in the ledger
   (Krachkovskiy 2017) gives 53–67 % ion pairs at 1 M in EC:EMC and EC:DMC, against 4–8 % from Gruber's K_a. The two
   "experimental" pictures disagree by an order of magnitude, so neither is a band.
5. **Isothermal compressibility, vapour pressure:** none for this electrolyte.
6. **The preparation temperature of the nominal c** and whether 1.5 wt % VC refers to the whole electrolyte: not in the
   paper (the author answered the second on 2026-12-03: whole electrolyte).

## 3. Models

| model | what | covers this electrolyte? | role |
|---|---|---|---|
| **M1** | fixed charges, ions × 0.75, OPLS-AA + LigParGen VC (ADR 0009, 0014) | yes (run at 1 M, 25 °C) | control arm, as in polarizability.md §4 |
| **R0** | OPLS&Pol as published (Wang & Wu 2026), builder source `opls-pol` | **no:** no VC parameters (q', α), and SI Table 10 has no K_LJ for EMC–DMC, for any VC pair or for PF₆⁻–PF₆⁻ (the 8 printed pairs in `docs/research/opls-pol/parameters.json`) | reproduction gate D4 only |
| **R1** | the same functional form, every new number from our QM ([POL-R1](POL-R1-qm-inputs.md)) | yes, once D6 has run | **the predicting model** |

**What R1 needs for this electrolyte** (a subset of POL-R1's job list; PC is not needed):

| input | species or pair | POL-R1 section | state |
|---|---|---|---|
| RESP charges q' | EC, DMC, EMC, VC, PF₆⁻ (Q3 of R1: our RESP or CL&P) | §2.2 | designed, not run |
| A, μ, lumped atomic α | EC, DMC, EMC, VC, PF₆⁻; Li⁺ α by finite field | §2.3–2.4 | designed, not run |
| K_LJ, neutral pairs, from A and μ only (no MD) | EC–EC, DMC–DMC, EMC–EMC, VC–VC, EC–DMC, EC–EMC, EC–VC, **DMC–EMC**, DMC–VC, EMC–VC (10) | §4 | designed |
| K_LJ, solvent–anion, need r_CoM | EC, DMC, EMC, VC with PF₆⁻ (4): r_CoM from a short fixed-charge R1 run of the Gruber mixture (option b, about 1 GPU h) | §4 | designed |
| K_LJ PF₆⁻–PF₆⁻ | 1.0 in R0 (author 2026-12-11); R1 Q5 open | §4 | **question** |
| Li⁺–O(carbonyl) overrides | EC, DMC, EMC fitted; **VC** needs its new MP2/aTZ minimum and `cbs-cv` curve (R1-Li1, R1-Li2) | §3 | designed |
| Li⁺–F override | only if R1 Q4 amends AI-2's rule | §3.1 | **question** |
| bonded terms and base LJ | OPLS-AA of our packages; VC from LigParGen (`opls-aa-carbonates/VC.toml`) | §1 | exists |

R1 is not fitted to any number of this electrolyte. It inherits OPLS-AA bonded and LJ terms, which were fitted to
liquid experiments (POL-R1 §1, "What R1 is not"), so no R1 result is called ab initio. A declared calibration (Q4 of
polarizability.md) may only use neat-solvent ρ and ΔH_vap, never σ, η or t₊ of the electrolyte.

## 4. Systems: composition from vol % and wt %

**Rule (Q2–Q4):** one composition per nominal c, used at every temperature, as for the samples:

1. EC:DMC:EMC 30:35:35 vol % of the pure solvents → mole ratio with the pure densities EC 1.321, DMC 1.069, EMC
   1.006 g/ml (Lehnert 2025 SI Table S2, Sigma-Aldrich, no temperature printed; the same numbers as the M1 study).
   Mole fractions EC 0.3739, DMC 0.3451, EMC 0.2810.
2. VC is 1.5 wt % of the whole electrolyte, salt included (the author, 2026-12-03). VC's density is not needed.
3. Salt: n_salt = c · V with V = m_total / ρ_exp(c, 25 °C) from Gruber SI1. The measured density defines the sample, it
   is not a fit target: if the model's density is right, the simulated molarity equals the nominal one; if not, the
   difference is the density error and is reported.
4. Molar masses from the IUPAC conventional atomic weights (ledger): EC 88.062, DMC 90.078, EMC 104.105, VC 86.046,
   LiPF₆ 151.904 g/mol.

**Sensitivity:** a 0.5 % change of any pure density moves a solvent count by at most 2 of 1000. ρ_exp at 20 instead of
25 °C changes the salt count by 0.5 % (less than one ion pair below 2 M).

**Boxes (Q5):** 1000 carbonate molecules for c ≤ 0.5 M (so that one ion pair is ≤ 5 % of c), 500 above. Drude particles
on every heavy atom and on Li⁺.

| c (M) | carbonates | LiPF₆ | EC | DMC | EMC | VC | atoms | particles with Drude | edge (nm) | c at ρ_exp | w_VC | molality (mol/kg) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.25 | 1000 | 21 | 374 | 345 | 281 | 17 | 12 399 | 18 950 | 5.19 | 0.249 | 0.0149 | 0.222 |
| 0.50 | 1000 | 43 | 374 | 345 | 281 | 18 | 12 583 | 19 316 | 5.22 | 0.503 | 0.0153 | 0.454 |
| 0.75 | 500 | 33 | 187 | 173 | 141 | 9 | 6 397 | 9 862 | 4.17 | 0.757 | 0.0147 | 0.695 |
| 1.00 | 500 | 44 | 187 | 173 | 141 | 9 | 6 485 | 10 038 | 4.18 | 0.998 | 0.0143 | 0.926 |
| 1.20 | 500 | 54 | 187 | 173 | 141 | 10 | 6 573 | 10 212 | 4.21 | 1.205 | 0.0154 | 1.135 |
| 1.50 | 500 | 68 | 187 | 173 | 141 | 10 | 6 685 | 10 436 | 4.23 | 1.495 | 0.0149 | 1.429 |
| 1.75 | 500 | 81 | 187 | 173 | 141 | 10 | 6 789 | 10 644 | 4.25 | 1.751 | 0.0144 | 1.702 |
| 2.00 | 500 | 94 | 187 | 173 | 141 | 11 | 6 901 | 10 866 | 4.27 | 2.001 | 0.0153 | 1.972 |
| 2.50 | 500 | 122 | 187 | 173 | 141 | 12 | 7 133 | 11 328 | 4.33 | 2.493 | 0.0156 | 2.554 |
| 3.00 | 500 | 153 | 187 | 173 | 141 | 12 | 7 381 | 11 824 | 4.39 | 3.004 | 0.0145 | 3.203 |

The 1000-carbonate box at 1 M (88 LiPF₆, 19 VC, 12 951 atoms) is the size check of §5 and the size of the M1 study;
`plan_numbers.py` prints both sizes for every c. The M1 control is rebuilt with these compositions, so that M1 and R1
are compared on identical boxes; the existing 1.03 M M1 results stay as they are.

## 5. State points

Gruber's σ isotherms are −20, −15, −10, −5, 0, 5, 10, 15, 25, 35, 45 °C; η and ρ also exist at 20, 30, 40 °C. The
campaign uses five temperatures that are all σ isotherms and span the range: **−20, −5, 10, 25, 45 °C**.

| set | points | why |
|---|---|---|
| **A1** (first) | 1 M at −20, −5, 10, 25, 45 °C | T dependence at the anchor composition; Arrhenius/VTF shape; K_a^MD(T) |
| **A2** | 25 °C at 0.25, 0.5, 1.2, 2.0, 3.0 M (+ 1 M from A1) | the σ maximum (near 0.75–1.2 M) and the c dependence; with A1 already a DCW fit over c and T |
| **B** | 0.25, 1.2, 3.0 M at the five T, minus A | Gruber's own three-point calibration design (their Stage 1): the DCW and mass-action parameters from MD compare like for like with their three-point fits |
| **C** (full, decided after A and B) | the other c (0.5, 0.75, 1.5, 1.75, 2.0, 2.5 M) at the five T | the full σ(c, T), η(c, T), ρ(c, T) surfaces |
| size check | 1 M, 25 °C in the 1000-carbonate box | finite-size effects on σ, t₊, TDF; VC statistics (19 instead of 9 molecules) |
| M1 control | A1 with M1 | the effect of polarization at five temperatures |

**Where transport is attempted.** At 3 M and −20 °C the measured η is 2859 mPa s. No equilibrium MD of a few tens of ns
gives a diffusive regime there. For planning, transport (NVT, σ, η, D, Đ, TDF) is attempted where η_exp ≤ 25 mPa s
(about nine times the anchor's 2.83 mPa s), plus 3 M at 25 °C (41 mPa s) as a stretch point, because Gruber's
three-point design needs 3 M. The proxy is replaced by a rule on the model itself (fixed now): **a transport value is
reported only where the MSD of every ionic species has a log–log slope ≥ 0.9 over the fit window and the Green–Kubo η
reaches its plateau (V-1 condition 3); otherwise the point is "not diffusive" and only ρ, P and the statics are given.**
Points beyond the proxy get NPT only (ρ, P, κ_T, α_P, ion pairs from statics with the caveat of slow exchange):
3 M at −20, −5, 10 °C (set B) and 1.5–2.5 M at the lowest temperatures (set C, 7 points; `plan_numbers.py`).

| set | points | with transport |
|---|---|---|
| A (A1 + A2) | 10 | 10 (3 M at 25 °C as stretch) |
| B | 12 | 9 |
| C | 28 | 21 |

## 6. Protocol per property

Common to all runs: R1 package from the builder (`qm-pol`), Drude particles start relaxed (ADR 0026, choice 8), dual
Nosé–Hoover (cores at T, Drude motion at 1 K; Q5 of polarizability.md), 1 fs (ADR 0017), PME 10⁻⁵, cutoff 1.4 nm with
the LJ tail, HIP mixed precision with the conformance check at start *(changed by #73, decided 2026-12-19: mixed
fails that check on the R0 box, so Drude runs use HIP double, `gpu-hip-double-pol`, until mixed is admitted; cost in §8.1)*. Wall events of the Drude separation are counted
(invariant 7). Every point gets a study README with question, protocol, analysis and criterion before its first run.
Three independent packings per c; the other temperatures of the same c start from the end of the neighbouring
temperature of the same packing (cooling and heating chains from 25 °C), so the three replicas stay independent.

### 6.1 ρ and P (NPT; the equation of state)

**How "pressure" is read:** as the equation of state. MD gives P(ρ, T) of the model; experiment gives ρ(T) at 1 atm.
So the pressure prediction is (i) the density at 1 atm, (ii) the pressure the model needs at the measured density, and
(iii) the pressure tensor that η needs. The alternative reading, **vapour pressure**, is Q1.

- **NPT:** 3 replicas × 3 ns at 1.01325 bar (5 ns where η_exp > 25 mPa s), Monte-Carlo barostat as in ADR 0020's
  statics, with the Drude integrator that POL-D3p validates. ρ from the last 2 ns; error over replicas.
- **Derived:** α_P = −∂ ln ρ/∂T at fixed c from the five temperatures; κ_T from the volume fluctuations
  ⟨δV²⟩/(k_B T ⟨V⟩) of the same runs (reported; no measurement).
- **⟨P⟩ in NVT** at the mean NPT volume: must be 1 bar within 2 SE (a consistency check of the volume handover and of
  the scalar pressure with Drude particles, not a physics test).
- **P at the measured density:** one extra NVT run of 1 ns per anchor point (1 M at the five T) at V = m/ρ_exp:
  P_model(ρ_exp, T) − 1 atm is the density miss in pressure units. Reported, no band (it is the same information as G1
  through the model's κ_T).
- **ADR 0020:** the transport runs use the lowered thermostat target T₀ − (2/3) ΔT_half. ΔT_half of the Drude integrator
  is measured at the anchor (1 M, 25 °C) before the other points, and the molecule-centre temperature of every run is
  checked against T₀ (within 2 SE or 0.5 K), as for M1.
  *(2026-12-22, [ADR 0020](../decisions/0020-thermostat-kinetic-energy.md) review: T₀ − (2/3) ΔT_half holds for a
  thermostat on the on-step kinetic energy. The bridge's Drude integrator is a subclass of OpenMM's
  `NoseHooverIntegrator`, which holds the half-step one, so for Drude runs the target is expected near
  T₀ + (1/3) ΔT_half (not measured). Set it from the anchor's T_com, not from the formula.)*

### 6.2 Transport runs (NVT)

- 3 replicas × 30 ns NVT per point at the replica's mean NPT volume, skip 0.5 ns. Positions every 2 ps (float32); the
  Einstein fits use lags of ns, so 2 ps loses nothing and halves the disk.
- **Precision rule, fixed now:** at the anchor (1 M, 25 °C) the run is extended in steps of 3 × 30 ns until SE(σ) ≤
  7.5 % (half of the σ band) or 360 ns in all, whichever comes first. Elsewhere 90 ns, and the result carries its SE.
  If M1's noise holds (±13 % from 120 ns), 90 ns gives about ±15 %, which is the band: many points will read
  "undecided at 2σ" until the noise of R1 is measured. A1's anchor measures it, and the author can then choose longer
  runs for A2–C (Q7).
- **Green–Kubo segment at the anchor only:** 1 ns with positions and velocities every 10 fs (SC-2/A1.5: 10 fs keeps
  L₊₊ within 2.8 %, 40 fs inflates it 7-fold), about 17 GB, for the Green–Kubo cross-check of L_ij (A1.5, A8.3).

### 6.3 η (Green–Kubo, pressure tensor)

- V-1's method unchanged (`ucmd-analysis` `viscosity`, the time-decomposition plateau rule of Zhang, Otani & Maginn
  2015, bootstrap over segments), with the Drude pressure tensor of POL-D3p.
- Tensor every 3 fs (V-1's sampling check: 0.68 % from 1 fs, inside its 1 % rule; used by the 2026-12-08 Gruber runs).
- 6 runs × 1 ns per point where η_exp ≤ 5 mPa s, 6 × 2 ns up to 25 mPa s; segments of 300 ps (600 ps above 5 mPa s).
  Validity: τ₂ < t_cut, else a lower bound (V-1 condition 3); molecule-centre temperature as in §6.1.
- The thermo table with the tensor is written on the Linux disk only (§9).

### 6.4 σ, t₊ (Onsager)

- L₊₊, L₋₋, L₊₋ from the collective displacements (Einstein, barycentric frame, `ucmd-analysis transport`), blocks per
  replica, error over replicas.
- σ = F²(L₊₊ − 2L₊₋ + L₋₋) with formal charges ±1 (Lehnert 2025 Eq. 4; R1's charges are ±1, so model and convention
  agree; M1 is reported in both conventions as before). Nernst–Einstein σ and the ionicity σ/σ_NE beside it.
- t₊ in the COM and SOL frames (ADR 0013); VOL with ν_e from the model's own ρ(c) at fixed T (slope of the mass–volume
  relation over A2's concentrations), both ion-volume conventions of `frames.py`.
- σ is compared with Gruber SI1 at the same nominal c and T. No finite-size correction: V-2 found no size dependence of
  κ (reading R5); the size check of §5 tests it for this box.

### 6.5 Self-diffusion

- D_i from the MSD of molecular centres (Li, PF₆, EC, DMC, EMC, VC), same window and blocks as §6.4.
- Yeh–Hummer: D∞ = D_PBC + k_B T ξ/(6π η L), ξ = 2.837297, with **the model's own η** from §6.3 at the same point. Both
  values reported. D_VC carries the noise of 9–12 molecules (19–25 in the large boxes).
- No band: there is no measurement (gap 2). Uchida 2021 (EC:DMC, 298 K) is named as the nearest system.

### 6.6 Stefan–Maxwell diffusivities

- `ucmd-analysis stefan-maxwell` (A8 items 1–3, A8.2/A8.3 merged in ucmd-analysis #11): the Onsager matrix of all
  species, projected on Σ M_i L_ij = 0, inverted exactly.
- Two reportings (A8 §2 item 3): (a) Li⁺, PF₆⁻, solvent (EC + DMC + EMC + VC as one species, mass-averaged), the form the
  literature uses; (b) six species resolved (15 Đ_ij), whose solvent–solvent entries will be noisy.
- Errors: the replicas' L matrices are pooled and mapped once, then bootstrapped over replicas through the map (median,
  16–84 %; delegated-2026-12-08-gruber G5). The friction 1/Đ_ij is reported always, Đ_ij only where 1/Đ_ij differs
  from 0 by more than 2 SE.
- Green–Kubo L_ij (A8.3) from the 10 fs segment as the cross-check at the anchor.
- No band (gap 3).

### 6.7 Thermodynamic factor and salt diffusion coefficient

- **TDF:** the S⁰ route of A1.7 (`ucmd-analysis tdf`, partial structure factors at k → 0, Newman's definition) on the
  positions of §6.2. EC, DMC, EMC and VC stay separate species (A1.7 §3: lumping biases the TDF). VC's 9–12 molecules
  make its rows noisy; lumping VC into EC is reported as a sensitivity, not used.
- **Precision:** A1.7 §6 estimates 8–13 % at the smallest k after 100 ns for the 4.4 nm box, and some 200–300 ns per
  concentration for ±5 %. 90 ns gives a TDF to about ±10–15 %. An extension to about 300 ns at 25 °C for 0.5, 1.0 and
  2.0 M is Q8.
  *Proposed, not approved (2026-12-27): the extension (GRU-7) is proposed only after A1.7 target 2 passes. Until then
  every TDF and D± here carries `electrolyte_target_passed: false` and is no claim about the model
  ([A1.7](A1.7-tdf.md) §9.5 item 8, §9.6 Q6.4).*
- **D±:** from the Onsager matrix and the TDF, Lehnert 2025 Eq. 6:
  D± = −z₊z₋(L₊₊L₋₋ − L₊₋²) RT / [(z₊²L₊₊ + 2z₊z₋L₊₋ + z₋²L₋₋) c] · TDF.
  Lehnert's TDF is twice Newman's (A1.7 §1); which one Eq. 6 needs is settled by a test against a closed-form case
  before the function is used (task GRU-1). Reported in the COM frame and converted to VOL by Lehnert Eq. 9.
  *Changed 2026-12-22 ([A11](A11-salt-diffusion.md) §7, D1; decided by Claude Opus 5.5 (`claude-opus-5-5`) under
  PyProgMo's delegation of 2026-12-21; open to overrule): the factor 2 is settled by the Nernst–Hartley test (A11 §3).
  D± is reported in VOL as the headline and in SOL beside it, D±^VOL = (1 − c ν_e)·D±^SOL, with the model's own ν_e
  from ρ(c) as in §6.4 and its error as a separate part; not in COM. The TDF of each block goes with the L of the same
  block, so the SE of D± contains the TDF's.*
- **Comparison:** no band (gap 1). The proxies are Landesfeind 2019 (EC:EMC: TDF Eq. 21 primary, Eq. 19 and Nyman
  beside it; D± Eq. 18) and the like-for-like product a(c) = TDF · (1 − t₊) of A1.7 Q3. *Frames (A11 §2): Lehnert 2025
  (Fig. 4) reads Landesfeind's measured D± as VOL; Nyman's apparent diffusion coefficient is VOL by its definition
  (their Table 1). Landesfeind itself names no frame.*

### 6.8 Ion pairs, and how they map onto the mass-action model

- **Definition (as delegated-2026-12-08-gruber G4, fixed before any count):** a Li⁺ and a PF₆⁻ are in contact when the
  Li–P distance is below the first minimum of g(Li–P), searched at r ≤ 0.55 nm; the cutoff is reported per point.
  Clusters by `ucmd-analysis association` (connected Li–PF₆ contact graph).
- **α_MD** = fraction of Li⁺ with no PF₆⁻ in contact (the free ions of Gruber's 1:1 picture). Reported with the fraction
  of Li⁺ in charged clusters (everything that can carry current) and the solvent-separated fraction (a PF₆⁻ between the
  first and second minimum).
- **Mapping:** Gruber's Eq. 4 with α_MD in place of α_diss: K_a^MD(c, T) = (1 − α_MD)/(α_MD² c), c the nominal molarity
  (Gruber's variable); with the simulated molarity beside it.
- **What MD can test that the paper cannot:** (1) whether K_a^MD is independent of c, as the single-equilibrium model
  assumes; (2) its T dependence, ln K_a^MD against 1/T at 1 M over the five temperatures (van 't Hoff ΔH°, ΔS° of
  association); (3) whether a fit of Gruber's Eq. 7 to the **model's own** σ and η returns the K_a that the model's
  structure has (§6.9). If not, the fitted K_a is a Walden-fit parameter and not an ion-pairing constant, which is the
  interesting answer for the author.
- **No band** (gap 4): Gruber's K_a is a fit parameter (0.040 or 0.094 L/mol by the two fits); Krachkovskiy's direct
  estimate is an order of magnitude more pairing; the qualitative T trends differ too (Gruber: none; Krachkovskiy,
  EC:EMC 3:7: more pairs at 35 than at 5 °C). The M1 control already gives K_a^MD ≈ 0.21 L/mol at 1 M, 25 °C (§2.1).

### 6.9 DCW and mass-action parameters from the predicted η, ρ, σ

Gruber's models take (c, η, ρ) and return σ. MD predicts all four at each point, so the parameters follow without
experiment:

1. **DCW (Eq. 2):** ordinary least squares of log₁₀σ_MD on log₁₀(c/η_MD) and log₁₀ρ_MD over the transported points of a
   set, units mS/cm, mol/L, mPa s, g/cm³; nominal c, as in the paper. Fits: γ = 2 fixed (A, α) and γ free (A, α, γ);
   after set B also the three-point fit on 0.25, 1.2, 3.0 M like their Stage 1. Errors by a parametric bootstrap
   over the per-point SEs of σ, η, ρ (they are independent runs).
2. **Mass action (Eqs. 5, 7):** nonlinear least squares of σ_MD = Λ∞ c α_diss(c, K_a) η_MD^−α_W (K_a, Λ∞, α_W), one
   global K_a and per temperature (A1 gives five), in NumPy (`ucmd-analysis` `fit.py`; no SciPy).
3. **Walden consistency (the most useful single test):** σ_DCW = 10^(A + α log₁₀(c/η_MD) + 2 log₁₀ρ_MD) with Gruber's
   full-data A, α, evaluated at the model's own η and ρ, against σ_MD. If the model's η is wrong but its σ–η–ρ link is
   the measured one, this passes while G3 and G4 fail; if it fails, the ions move wrongly for their own viscosity
   (the reading the M1 GK study was designed for).
4. **Compared:** α and γ against Table I (α 0.922 ± 0.004 full, 0.926 ± 0.007 three-point; γ 1.97 ± 0.11 free). A and
   Λ∞ absorb unit constants and correlate with α, so they are compared only through the σ they predict. K_a and α_W
   are reported (§6.8).

## 7. Bands (proposed before any run; Q6)

A point **passes** if the central value is inside the band, **misses** if it is outside, and is **undecided at 2σ** if
its ±2 SE interval contains a band edge (the convention of T4 and V-1). A quantity is **reproduced on a set** if no
point of the set misses.

| # | quantity | reference (ledger) | band | from |
|---|---|---|---|---|
| G1 | ρ(c, T) at 1 atm | `gruber2026_si1_eta_rho_grid` | ±1 % | T1 |
| G2 | α_P = −∂ ln ρ/∂T at 1 M (five T) and at each c of set B | derived from the same | ±15 % | new |
| G3 | η(c, T), Green–Kubo | `gruber2026_si1_eta_rho_grid` | ±20 % | T2 |
| G4 | σ(c, T), Onsager, ions ±1 | `gruber2026_si1_sigma_grid` | ±15 % | T3 |
| G5 | apparent activation energies of σ and η at 1 M (Arrhenius over 10, 25, 45 °C) | derived from the same | ±15 % | polarizability.md §2 ("temperature") |
| G6 | Walden consistency σ_MD / σ_DCW(Gruber A, α; c, η_MD, ρ_MD) | `gruber2026_table1_dcw_mass_action` | ±15 % | new |
| G7 | DCW exponent α fitted to MD (γ = 2), sets A and A + B | the same: 0.922 (full), 0.926 (three-point) | ±0.05 | new |
| G8 | ⟨P⟩ in NVT at the NPT volume | 1 bar | within 2 SE | consistency |

**Reported without a band** (gaps of §2.4, proxies named in the report): t₊ (COM, SOL, VOL), TDF, D±, D_i (as
simulated and corrected), Đ_ij, α_MD and K_a^MD(T), the DCW γ and A, the mass-action K_a, Λ∞, α_W, κ_T, P(ρ_exp).

- G2 and G5 test the temperature dependence separately, because ρ and σ can sit inside their bands at every T with the
  wrong slope.
- G6 is the band of G4 applied to the σ–η–ρ relation; G7's ±0.05 is the distance between Gruber's DCW α and their
  classical Walden α (0.922 against 0.881), i.e. the effect the density term is meant to capture.
- No band may be moved after the first R1 number exists (polarizability.md §2).

## 8. Cost

**Inputs (measured):** plain model 46–99 ns/day on the 7036-atom box (MI50, HIP mixed; 46.5 in the POL-D3 timing with a
busy CPU); complete Drude model 1.39 × the plain cost (POL-D3 GPU timing); Green–Kubo runs with the tensor every 3 fs
7.3–8.4 ns/day at 12 975 atoms (the 2026-12-08 Gruber runs; the lower value is used). All scaled with the atom count.
The Drude pressure tensor is assumed to cost 1.39 × the plain one too; POL-D3p measures it.

| box | atoms | R1 MD (ns/day) | R1 Green–Kubo (ns/day) |
|---|---|---|---|
| 500 carbonates, 1 M | 6 485 | 36–77 | 10.5 |
| 1000 carbonates, 1 M | 12 951 | 18–39 | 5.3 |

**Per point:** NPT 9 ns + NVT 90 ns + Green–Kubo 6 or 12 ns: **1.9–3.3 GPU days** at 1 M (η ≤ 5 mPa s), 2.4–3.9 for the
viscous points, 3.5–6.5 in the 1000-carbonate boxes.

| item | GPU days (fast–slow) |
|---|---|
| R1 r_CoM run of the Gruber mixture (POL-R1 §4 b, fixed charges) | about 0.05 |
| **set A1** (1 M, five T) | 10.4–17.8 |
| **set A2** (25 °C, five c) | 14.4–25.0 |
| size check (1 M, 25 °C, 1000 carbonates) | 3.7–6.6 |
| anchor extension to SE(σ) ≤ 7.5 % (up to +270 ns) | 3.5–7.5 |
| M1 control on A1 | 7.5–12.8 |
| M1 Green–Kubo η at 1 M, 25 °C again, on the Linux disk (3 × 1 ns, 12 975 atoms) | about 0.4 |
| **set B** | 26.8–46.5 |
| **set C** | 55–94 |
| TDF extension (0.5, 1, 2 M at 25 °C to about 300 ns) | 11–24 |

- **Set A with its controls is about 40–70 GPU days, i.e. one to two months of the MI50** if it runs alone. B doubles it;
  C needs another two to three months. This is why C is decided after A and B (Q9), when the real speed and noise of R1
  are known.
- **Cheaper variants** the author can choose (Q7): 3 × 20 ns NVT instead of 3 × 30 outside the anchor (−30 % of the MD
  time; σ about ±18 % if M1's noise holds); Green–Kubo η only at the five temperatures of 1 M and at A2 (a fifth to a
  third less in B and C; the DCW fits then need η interpolated, as Gruber do).
- **Disk** (Linux disk, 330 GB free on 2026-12-12): positions every 2 ps over 90 ns are 3.5 GB per point at 6.5k atoms
  and 7 GB at 12.6k; the anchor's 10 fs segment is about 17 GB; the Green–Kubo tables about 0.5 GB per point. Set A
  with the M1 control, the size check and the anchor extension about 100 GB, B about 50 GB, C about 100 GB: about
  250 GB in all, most of the free space. Whether raw trajectories are kept after a set is reported is the author's
  call (nothing is deleted by an agent).
- **CPU:** the analysis is minutes to an hour per point; the TDF and Stefan–Maxwell bootstraps are the largest.

### 8.1 Cost with the measured Drude numbers (added 2026-12-17 by Claude, for #72 and #73)

Two inputs of the table above have been measured since 2026-12-12, and both raise the cost:

- **The Drude pressure tensor** (strain probe, 12 energies per tensor) takes 0.07 s in mixed and 0.14 s in double on the
  7036-atom R0 box, against 9.3 ms (mixed) for the plain M1 box: 7.5× the plain tensor, not 1.39× (ucmd-engine
  `validation/pol-d3p-npt/REPORT.md` §3, `validation/v1-pressure-tensor/REPORT.md` §2). With a tensor every 3 fs
  (§6.3) the tensor, not the MD, sets the Green–Kubo speed.
- **Drude MD in HIP double**, the only precision that passes the conformance check on that box so far: 7.7–8.0 ns/day
  (`studies/2026-12-12_pol-chain-smoke`, jobs `977e`, `411a`), against the 33–71 ns/day assumed above for mixed.

`plan_numbers.py` prints both (the table above is unchanged; the new block models a Green–Kubo run as MD plus one tensor
every 3 fs, with the tensor time scaled linearly in the atom count). The same model gives 9.4–11.8 ns/day for the M1
Green–Kubo runs, measured 7.3–8.4 (2026-12-08) and 9.6–12.5 ns/day (2026-12-16), so it is not pessimistic.

| R1, GPU days (fast–slow) | 1 M, 25 °C point | A1 | A | B | C |
|---|---|---|---|---|---|
| table above (mixed, tensor 1.39 × plain) | 1.9–3.3 | 10.4–17.8 | 24.8–42.8 | 26.8–46.5 | 55–94 |
| mixed, measured tensor | 2.9–4.4 | 17.4–25.4 | 41.1–60.5 | 43.9–65.1 | 92–134 |
| mixed, measured tensor, NVT 3 × 20 ns | | 15.5–21.2 | 36.4–50.4 | 38.9–54.4 | 82–113 |
| **double**, measured | 15.1–15.6 | 82.8–85.2 | 198–204 | 215–221 | 438–450 |
| double, NVT 3 × 20 ns | | 65.5–67.2 | 157–161 | 171–175 | 350–359 |

- In double one Green–Kubo run gets 1.6 ns/day at 1 M (500 carbonates), so 6 ns of Green–Kubo cost 3.7 GPU days per
  point and 12 ns cost 7.5: more than the 90 ns of NVT.
- **Set A with its controls in double is about 270 GPU days** (A about 200; the size check about 2 × a point, about 30;
  the anchor extension up to 270 ns at 8.5 ns/day, about 30; the M1 control 7.5–12.8), i.e. about nine months of the
  MI50, against the 40–70 days of §8. In mixed, with the measured tensor, about 60–90.
- The double/mixed ratio of the MD (4.2–9 ×) compares a run of the whole chain with a timing script on a busy CPU; the
  diagnosis study `studies/2026-12-17_pol-precision-terms` times both precisions in one harness (#73).
- Not counted: P at the measured density (§6.1, 5 ns per set), the r_CoM run, analysis.

## 9. Dependencies and order

| dependency | what it gives | state 2026-12-19 |
|---|---|---|
| **POL-D3p** (bridge) | NPT and the pressure tensor for Drude packages | merged (ucmd-engine `eb50e42`, 2026-12-12) |
| **POL-D4** (R0 neat reproduction gate) | trust in our Drude implementation before any R1 number | D2, D3 and D3p merged; C0 decided (#77), not submitted |
| **POL-D6** (R1) | q', α, K_LJ (incl. DMC–EMC and every VC pair), Li⁺–O(VC) override; the `qm-pol` source; author reviews R1 | choices decided (#76); QM done except the r_CoM run and the Li⁺ override fit; then the author reviews R1 |
| R1 Q4, Q5 | Li⁺–F override; PF₆⁻–PF₆⁻ K_LJ | decided (#76): override fitted to QM only; K_LJ = 1.0 |
| ucmd-analysis | DCW and mass-action fits, D± (Lehnert Eq. 6 with the factor-2 test), ν_e from ρ(c), one per-point pipeline | task GRU-1 |
| builder | the Gruber recipes per c with the rule of §4 (counts from `plan_numbers.py`, tested), for `qm-pol` and for M1 | task GRU-2 |
| **disk workaround** | on kernel 7.3.4 large, fragmented files on the NTFS data disk give `Input/output error` (≥ 17 `thermo.tsv` of 20–650 MB). Every study of this campaign writes its runs to `~/ucmd-runs/<study>` on the Linux disk, the study folder holds a symlink, and the GPU worker mounts that folder (`UCMD_OPENMM_MOUNTS`), as for `2026-12-08_m1-box-replicate`. Nothing on the data disk is deleted or rewritten | in place since 2026-12-11 |
| queue | every run as a queue job, chained per replica: M1 `--needs gpu-hip-mixed`; R1 `gpu-hip-double-pol` (#73). The `-pol` tags are configured for ucmd-engine `eb50e42` (Drude NPT, POL-D3p) since 2026-12-19; the GPU worker uses it since its restart on 2026-12-21 | running |

**Order:**

1. Now (no GPU; §10 is answered since 2026-12-19): GRU-1 and GRU-2 (code, tests); the M1 control's Green–Kubo η at 1 M, 25 °C
   on the Linux disk (GRU-3; M1 needs no POL-D3p), which closes the open M1 reading of σ. The M1 NPT temperature scan
   `2026-12-12_gruber-vc-Tscan-M1` (submitted by the main session, §2.1) is read when its summary exists.
2. After POL-D3p, POL-D4 and POL-D6 (R1 approved): the r_CoM run, then **A1** at the anchor first (1 M, 25 °C:
   ΔT_half, speed and noise measured), then the other four temperatures, with the M1 control.
   *(2026-12-19: only the anchor is committed; the other four temperatures wait for its report, §10 "Scope".)*
3. Report A1 (G1–G8, K_a^MD(T)); the author decides the run lengths for the rest (Q7).
4. **A2** and the size check; report with the first DCW fit (A1 + A2).
5. **B**; report with the three-point DCW and mass-action comparison.
6. **C** and the TDF extension only if the author approves them after 5 (Q8, Q9). *(Proposed, 2026-12-27: the TDF
   extension also only after A1.7 target 2 passes; §6.7.)*

## 10. Questions (answered 2026-12-19, see the end of this section)

- **Q1. "Pressure":** read as the equation of state (ρ at 1 atm, P at the measured density, κ_T, α_P) plus the pressure
  tensor for η, as §6.1? Or did you mean the **vapour pressure** of the electrolyte? That would need the chemical
  potentials of four solvents in the electrolyte (insertion or free-energy perturbation, not implemented), and there is
  no measurement for this electrolyte to compare with. *(Recommended: the equation-of-state reading now; vapour pressure
  as a separate design if you want it.)*
- **Q2. Composition convention:** one composition per nominal c, with the salt count fixed by Gruber's measured density
  at the reference temperature (§4), the same at every T, as for their samples? The alternative, Lehnert's, tunes the
  ion count until the model's own concentration is c; it hides a density error in the composition. *(Recommended: §4.)*
- **Q3. Reference temperature of the nominal c:** 25 °C (the paper's reference and calibration temperature)? The paper
  does not say; 20 °C changes the salt count by 0.5 %. *(Recommended: 25 °C.)*
- **Q4. EC's density for the vol %:** 1.321 g/ml (Sigma-Aldrich via Lehnert SI Table S2, no temperature; as the M1
  study)? EC is solid at 25 °C, so any value is a convention; it moves EC by at most 2 of 1000 molecules.
  *(Recommended: 1.321.)*
- **Q5. Boxes:** 500 carbonates for c ≥ 0.75 M and 1000 for c ≤ 0.5 M, plus one 1000-carbonate size check at 1 M,
  25 °C? The large box everywhere would double the cost. *(Recommended: yes.)*
- **Q6. Bands G1–G8 of §7**, and "reproduced on a set" = no point misses. *(Recommended: as proposed; fix them before
  the first R1 run.)*
- **Q7. Run lengths:** 3 × 30 ns NVT per point, 6 × 1–2 ns Green–Kubo, the anchor extended to SE(σ) ≤ 7.5 %, transport
  only where the model is diffusive (§5)? And may A1's measured noise set the lengths for A2–C (shorter or longer)?
  *(Recommended: yes to both; the rule for using A1's noise is written into A2's README before A2 runs.)*
- **Q8. TDF:** from the transport runs (about ±10–15 %) everywhere, with an extension to about 300 ns at 25 °C for 0.5,
  1 and 2 M (11–24 GPU days) decided after A? *(Recommended: yes, decided after A.)*
- **Q9. Scope:** A1 → A2 → B, each reported before the next; C (55–94 GPU days) decided after B? *(Recommended: yes.)*
- **Q10. M1 control:** on A1 only (five temperatures at 1 M, new composition), and its Green–Kubo η at 1 M, 25 °C run
  again on the Linux disk now (about 10 GPU hours), leaving the unreadable files untouched? The running NPT scan
  `2026-12-12_gruber-vc-Tscan-M1` (old composition) stays a separate first look, not a campaign point.
  *(Recommended: yes.)*

### Answers recorded by Jo, 2026-12-14 (kept as the record; replaced by the decision below)

*Status note:* Jo merged these answers himself (PRs #88, #89). #72 was assigned to Jo but carries no delegating
comment, so by the issue's own rule they did not count as decided. They stand where the decision of 2026-12-19 says
the same; it differs in Q5 (timing of the size check) and Q7 (run lengths).

Q1 equation of state now, vapour pressure only as a separate design. Q2 one composition per nominal c, salt count from the
measured density. Q3 25 C. Q4 EC 1.321 g/ml. Q5 500 carbonates for c >= 0.75 M, 1000 for c <= 0.5 M, plus the
1000-carbonate size check at 1 M. Q6 bands G1-G8 as proposed (section 7), fixed before the first R1 run. Q7 run lengths as
proposed; the rule for using A1's noise for A2-C is written into A2's README before A2 runs. Q8 TDF from the transport
runs, the extension to 300 ns decided after set A. Q9 A1, A2, B, each reported before the next; C decided after B. Q10 M1
control on A1 only; the M1 Green-Kubo eta at 1 M, 25 C is run again on the Linux disk (GRU-3, about 10 GPU hours).

NPT length (resolves the 10 vs 25 mPa s mismatch): 3 ns per replica, 5 ns where eta_exp > 25 mPa s, as in `plan_numbers.py`
and the cost table of section 8 (recorded 2026-12-14, Jo; adopted below, Q6).
Precision (#73): double, so the GPU-day totals of section 8 (computed with mixed speeds) grow about 4x. *(The factor
is not 4: against the table of section 8 it is about 5 to 8 for A1; see §8.1.)*

### Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19)

**Who decided what.** The author adopted the answers Q1–Q10 below as recommended by Claude on 2026-12-17 ("Take the
agents recommendations", 2026-12-19). The paragraph "Scope" after the table was not recommended to the author before:
the author delegated the cost question on 2026-12-19, and Claude chose the answer. It is open to overrule.

| Q | decision | differs from Jo's answer? |
|---|---|---|
| Q1 | Equation of state (ρ at 1 atm, P at ρ_exp, κ_T, α_P) and the pressure tensor; vapour pressure only as a separate design. No measurement of vapour pressure exists for this electrolyte (`gruber2026_measurement_scope`), and it needs solvent chemical potentials we cannot compute. | no |
| Q2 | One composition per nominal c, salt count from Gruber's measured ρ (§4). It keeps a density error visible instead of hiding it in the composition. | no |
| Q3 | 25 °C (Gruber's reference and calibration temperature; ±0.5 % salt count against 20 °C, §4). | no |
| Q4 | EC 1.321 g/ml (Lehnert 2025 SI Table S2, `lehnert2025_si_table_s2_component_densities`), as a convention: EC is solid at 25 °C, and the choice moves at most 2 of 1000 molecules. | no |
| Q5 | Box sizes as proposed. The 1000-carbonate size check at 1 M, 25 °C (about 6–9 GPU days in mixed, about 30 in double) is scheduled after A1 and confirmed with Q7, not run blind. | timing of the size check |
| Q6 | Bands G1–G8 and "reproduced on a set" as proposed, fixed before the first R1 number. G1, G3, G4 are the approved T1–T3; G2, G5–G7 were new in this design. The NPT length rule (5 ns only where η_exp > 25 mPa s, as `plan_numbers.py` and the cost table) belongs here too. | no |
| Q7 | **The protocol is approved, the lengths are not yet.** Fixed now: 3 independent packings, the anchor (1 M, 25 °C) first with 3 × 30 ns NVT and 6 × 1 ns Green–Kubo, the diffusive-regime rule of §5. Decide after the anchor, with #73 decided and the anchor's real speed and noise known: the NVT length elsewhere (30 or 20 ns per replica), whether Green–Kubo runs at every point or only on A1 and A2 (§8's cheaper variant), and the SE(σ) ≤ 7.5 % extension. Reason: in double, A1 alone is 66–85 GPU days and set A about 200 (§8.1), against 10–18 and 25–43 when Q7 was written. | **yes** |
| Q8 | TDF from the transport runs; the 300 ns extension decided after set A. | no |
| Q9 | A1 → A2 → B, each reported before the next; C decided after B. Note for that decision: C is 92–134 GPU days in mixed and about 440 in double (§8.1). | no (cost note) |
| Q10 | M1 control on A1 only (new composition). The second half (M1 Green–Kubo η at 1 M, 25 °C again, on the Linux disk) is now covered by the author's own study `2026-12-16_gruber-vc-viscosity-gk-T` (3 × 1 ns at 25 °C, also 0 and 45 °C; the 25 °C runs ended 2026-12-17, analysis queued), so GRU-3 needs no separate study. | the 1 M η part is done otherwise |

**Scope (chosen by Claude under the author's delegation of 2026-12-19; open to overrule).** The estimate of set A with
its controls grew from 40–70 to about 270 GPU days in double (§8.1). So the campaign is committed step by step:

1. **Committed now: the anchor point only** (R1, 1 M, 25 °C: 3 × 3 ns NPT, 3 × 30 ns NVT, 6 × 1 ns Green–Kubo),
   about 15 GPU days in double. It starts when C0 has passed (POL-D4), the author has reviewed R1 (POL-D6), and the GPU part
   of the #73 diagnosis is read.
2. **Gate after the anchor:** its report gives the measured speed and noise. With the state of #73 (double, or mixed
   if it has been admitted by then), the NVT and Green–Kubo lengths and the rest of A1 are decided.
3. **A2 and the size check** after the A1 report; **B and C are not started in double** without a new decision on cost.
4. **The M1 control on A1** (7.5–12.8 GPU days, plain model, HIP mixed) may run before: it needs neither R1 nor #73.
5. **The bands G1–G8 do not change** because of the cost.

- *Why:* one anchor measures the two numbers the estimate depends on (speed and noise) and already tests ρ, η and σ
  against Gruber at the paper's reference state. Committing nine GPU months on a modelled speed would be a guess.
- *What would change it:* #73 admits mixed (set A with its controls is then about 60–90 GPU days), or the anchor's
  measured cost differs clearly from 15 GPU days.

The task states that follow from this are in `docs/tasks.toml` (GRU-0 to GRU-4).

## 11. Not decided here

- The run lengths beyond the anchor, and sets A2, B and C (§10, "Scope"). No parameter of R1 is chosen; that is POL-D6.
- No campaign job is submitted.
- Raman and IR of this electrolyte (delegated-2026-12-08-gruber G2–G3) stay outside the campaign.
- Vapour pressure (Q1) and any calibration (polarizability.md Q4) are not designed here.
