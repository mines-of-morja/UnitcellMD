# Iteration 2: a polarizable model that reproduces the measurable set (plan; nothing implemented)

- **Status:** **approved 2026-12-09** (author: "I take your recommendations"); answers in §8. Implementation starts with
  D1–D3 and D6 on branches. Spec changes are still merged only after the author approves the spec text (D1).
- **The author, 2026-12-09:** "We did a lot of dynamics and computations and the results we got did not fit the
  experiment well enough. Rather we now go into the next iteration: add polarizability to the force field, recalibrate
  the force field and re-run the dynamics. What we want at the end is being able to reproduce the electrochemical
  transport parameters, density, thermodynamic factors, conductivity, viscosity, temperature, basically the measurable
  quantities by the model … Extend the project with the scope in mind."
- **What this replaces:** the plan of 2026-12-08 in this file built α only as a property, for Raman, and kept explicit
  polarization behind a later gate (its Q1). The author's direction answers Q1: **explicit polarization in the force
  field comes now.** That plan is kept unchanged as
  [polarizability-property.md](polarizability-property.md) (Part B below); Raman follows the model.
- **Reads with:** [AI-2](AI-2-qm-derived-force-field.md) (route R1; §2.1 fixes LJ + Drude after S0),
  [M4-drude-diagnostic.md](M4-drude-diagnostic.md) (OPLS&Pol assembled in OpenMM, gas phase),
  [polarizable-sources.md](../research/polarizable-sources.md) (sources, licences, OpenMM Drude),
  [forcefield-strategy.md](../research/forcefield-strategy.md) (ladder M0–M4; this is M4),
  [ab-initio-direction.md](../research/ab-initio-direction.md) (the overall goal), `tools/qm/README.md` (AI-1, AI-1b).

## 1. Why: what the fixed-charge model misses

| quantity (1 M LiPF₆ EC:EMC 3:7, 20 °C unless stated) | model | experiment | source |
|---|---|---|---|
| viscosity η | 12.8 ± 1.7 mPa s | 3.05 (×4.2) | V-1; Logan 2018 |
| η of neat EMC, 25 °C | 1.80 ± 0.13 mPa s | 0.65 (×2.8) | V-1 |
| conductivity κ (collective; ion charges ×0.75 in the model, formal charges in κ) | 0.35 ± 0.05 S/m (41 %) | 0.84 | V-2, V-6 summary; Landesfeind 2019 Eq. 15 |
| κ of the Gruber mix EC:DMC:EMC + VC, 25 °C | 0.545 ± 0.071 S/m (−51 %) | Gruber 2026 | Gruber study §7 |
| density ρ | +0.2 % (M0) to +1.1 % (M1) | Landesfeind fit | V-4, SC-4 |
| EMC: ρ and ΔH_vap together | no LJ scaling meets both: the SC-7 solve leaves the map (s_σ 0.972 < 0.98) | Oh 2018; SC-5 ledger | SC-7 step 1a, 2026-12-08 |

- The model binds the solvent too strongly: η is too high and the mobilities too low. κ stays at about half of
  experiment even with Lehnert's ion charge scaling ζ = 0.75, which was itself fitted to κ.
- **SC-7's result is the typical sign of missing polarization:** a fixed-charge model that reproduces the gas-to-liquid
  energy (ΔH_vap) needs a different cohesion than one that reproduces the packing (ρ). Induced dipoles supply the
  missing, environment-dependent part.
- **Published evidence that Drude polarization repairs this class of error:** OPLS&Pol (Wang & Wu 2026: neat densities
  MAE 0.007 g/cm³, neat self-diffusion "quantitatively improved", Nernst–Einstein σ of LiPF₆ carbonate electrolytes in
  "quantitative agreement"); APPLE&P (Borodin 2009; Maiti 2023: κ "in excellent agreement", OPLS-AA an order of
  magnitude low at high salt). Read and limited in [polarizable-sources.md](../research/polarizable-sources.md) §1a:
  neither tested an Onsager κ, a viscosity or a 1 M LiPF₆ density. **Those are the tests this iteration adds.**
- **Why not the QM-only route alone (AI-2) now:** AI-1b decided on 2026-12-09 that only SAPT2+(3)δMP2/aTZ passes gate 2.
  It takes hours per dimer point, so AI-2's full dimer sets need about a CPU-year here (AI-2 §3). AI-2 stays the
  destination (§4, stage R2). The model form and the engine work of this iteration are the same, so nothing is
  built twice.

## 2. The target: the measurable set

The model is judged on quantities that are measured, at the states where they were measured. **Experiment is the test,
never a fit target**, unless the author declares a calibration (Q4). The bands below are **proposals** (Q2). The
author fixes them before the first production run, and they are not moved afterwards.

| # | quantity | reference (ledger) | states | proposed band |
|---|---|---|---|---|
| T1 | density ρ | Landesfeind 2019 fit (`landesfeind2019_density_fit_ec_emc_3_7`) | 0.5–2 M; 10–40 °C | ±1 % |
| T2 | viscosity η | Logan 2018 (`logan2018a21_eta_ec_emc_3_7`), Landesfeind 2019 | 1 M, 20–40 °C, then c | ±20 % |
| T3 | conductivity κ (full Onsager, ions at ±1) | Landesfeind 2019 Eq. 15 (`landesfeind2019_kappa_eq15_ec_emc`) | 0.5–2 M; 10–40 °C | ±15 % |
| T4 | transference number t₊ (Newman, solvent frame) | Landesfeind 2019 Eq. 20 | 1 M, 20 °C first | ±0.1 |
| T5 | thermodynamic factor TDF | Landesfeind 2019 (to be entered in the ledger) | 0.5–2 M, 20 °C | ±25 % |
| T6 | self-diffusion D₊, D₋ (and solvents) | Landesfeind 2019; neat solvents: OPLS&Pol SI Table 13 | 1 M, 20 °C; neat 25 °C | ±20 % |
| T7 | neat solvents: ρ(T), ΔH_vap, η | SC-5 ledger (Oh 2018 and others) | EC (40 °C, liquid), EMC, DMC | ρ ±1 %, ΔH_vap ±1 kJ/mol, η ±20 % |
| T8 | static dielectric constant ε of the neat solvents | to be entered (ledger) | 25 °C (EC 40 °C) | ±15 % |

- **What a fixed-charge model cannot give and this one must:** κ and t₊ with full ion charges, no ζ. ζ = 1 is what a
  polarizable model means. If κ only comes out right with a scaled charge, the iteration has failed at that point, and
  this is reported.
- **"Temperature"** in the author's list is read as the temperature dependence of T1–T3 (activation energies).
  T3 over 10–40 °C covers it.
- **Order of the tests:** T7 (neat) → T1, T2, T3, T6 at 1 M, 20 °C → T4 → T1–T3 over c and T → T5. Each step only
  after the previous one is reported.

## 3. The model

One functional form serves every parameter stage (§4). It is OPLS&Pol's form, which is also AI-2 §2.1's LJ + Drude:

    V = V_bonded (OPLS-AA)
      + Σ q_i q_j / (4π ε0 r)              cores and Drude particles; permanent charges q' plus the Drude pair (q_D, −q_D)
      + Σ K_D · d²                         Drude springs, d the core–Drude separation; K_D = 500 kcal mol⁻¹ Å⁻² (OPLS&Pol
                                           SI Eq. 9), i.e. k = 2 K_D = 1000 in the ½ k d² form of the spec and OpenMM
      + Thole screening of all Drude dipole pairs within 1.2 nm (a = 2.6)
      + Tang–Toennies damping of the Li⁺ core with Drude sites (b = 4.5, c = 1.0)
      + Σ 4 ε_ij K_LJ,ij [(σ_ij/r)¹² − (σ_ij/r)⁶]   LJ, with the pair-specific scaling K_LJ

- **Drude particles** on every non-hydrogen atom; hydrogens' α folded into their heavy atom. Li⁺ has one too
  (α = 0.019 Å³, SI Table 9, p. S24; the Li⁺ Drude core: SI Note 2, Eq. 17, and the Note 11 input script).
  *(Both corrected 2026-12-11; found by the D1 and D6 agents, checked against the SI. No code had used the wrong
  values. The 0.019 Å³ and its page rechecked 2026-12-17, #84.)*
- **Ions at ±1.** No charge scaling.
- **Dynamics:** extended Lagrangian with a dual thermostat: cores at T, Drude relative motion at 1 K. A hard-wall limit
  on the Drude separation is counted, never silent (invariant 7: a wall event is logged with its count). Time step 1 fs,
  as in OPLS&Pol and our protocol (ADR 0017).
- **Cost:** LJ + Drude ran at 99 ns/day for the 7036-atom box on the MI50 (S0), before Thole over all pairs and the Li⁺
  term. The complete model is timed before production (AI-2 §2.1, ≤ 4× LJ). Its cost decides the campaign size (§6).

## 4. Parameters: three stages, each a plug-in source

Each stage is a parameter source of the builder (ADR 0008), so they can be compared on identical systems.

| stage | what | where the numbers come from | experiment | cost |
|---|---|---|---|---|
| **R0 published** | OPLS&Pol as printed | Wang & Wu 2026, SI Tables 7–10 (transcribed and checked, `docs/research/opls-pol/`); OPLS-AA bonded and LJ from our packages (same family); Li⁺ Dang; PF₆⁻ our CL&P | none fitted by us | days (code) |
| **R1 recalibrated** | the same workflow from our own QM: RESP charges, atomic α, K_LJ by their Eq. 14 from our descriptors; Li⁺–X pair overrides fitted to our Li⁺ binding curves (AI-1c `cbs-cv`, MP2/aTZ minima); VC and PC added | Psi4 (`tools/qm`), monomers and Li⁺ complexes only | none | about a week of CPU (estimate, measured in step D5) |
| **R2 QM-derived** | AI-2: C6 and C12 from SAPT components | AI-2 §3 | none | a CPU-year at the passing level; needs Q6 |

- **R0 first, because of the publication rule** (publication.md rule 4): reproduce a published number before trusting
  our own. R0's gate is OPLS&Pol's own neat densities (SI Table 12) and neat D (SI Table 13) on our implementation.
- **Known limits of R0, stated with every result:**
  - our OPLS-AA topology for EC (LigParGen, the base set `opls-aa-carbonates`; builder `opls-pol/source.toml`,
    `base_set`) may differ from theirs, because their SI figures are images (M4-0 §3). It is not M1's Caleman EC
    (ADR 0014), which M4-0 used; see [forcefield-iteration.md](forcefield-iteration.md) §5. *(Corrected 2026-12-23;
    said "(Caleman)". The builder source has taken EC from the base set since it was added.)*
  - the LJ table of their SI Fig. 2 was read by eye;
  - VC is not covered, so the Gruber electrolyte waits for R1;
  - M4-0 found Li⁺–EC binding 8.5 kcal/mol too strong in the gas phase, against our MP2.
- **R1 is the recalibration the author asked for.** It keeps the form and changes only where numbers come from. Every
  input is QM. The Li⁺ pair overrides are the one place where R1 deliberately differs from OPLS&Pol: M4-0 showed the gas
  phase gap sits in the Li⁺ LJ and the charges, not in the Drude part.
- **If R1 still misses a band:** the candidates for a declared calibration (Q4) are named before any fit:
  1. neat-solvent ρ and ΔH_vap (as SC-7 did, now with polarization);
  2. never κ, η or t₊ of the electrolyte: those stay tests.
- **The fixed-charge M1 model stays as the control arm** in every comparison table, so that the effect of polarization is
  measured, not assumed.

### R1 choices of #76

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).** The author adopted the recommendations of
2026-12-17 for every item below. The R1 QM jobs ran on the choices of `tools/qm/README.md` §POL-R1 (those that the design
[POL-R1-qm-inputs.md](POL-R1-qm-inputs.md) recommends, because #57 was merged without answers); #76 asked to confirm or
change them. The evidence comes from the finished results in `tools/qm/results/r1_*.json`, assembled with
`tools/qm/pol_r1_params.py` into a scratch parameter file (not committed: see "Still open"). It is compared with
OPLS&Pol as transcribed in `docs/research/opls-pol/parameters.json`. All pages are those of the Wang & Wu SI. Deciding
these choices does not approve R1: the author reviews the finished R1 parameters before they run (POL-D6).

| # | choice | decision | evidence |
|---|---|---|---|
| 1 | Q1: D3(BJ) in the Psi4 image | confirm | done (`tools/qm/Dockerfile.d3`, installed with `--freeze-installed`). D3 enters the geometries only |
| 1 | Q2: A, μ, α as means over 10 liquid snapshots | confirm | The snapshot means reproduce SI Table 9 (p. S24): A of EC 6.577 against 6.599 Å³ (−0.3 %), EMC 9.351 against 9.350, DMC 7.476 against 7.468. μ is 5.91, 1.03 and 0.98 D against 6.04, 0.98 and 1.08 D, each within the paper's SD. At the lowest minima, μ of EMC and DMC is 0.43 D (−56 %, −60 %). K_LJ by Eq. 14 for the five printed neutral pairs (Table 10): from the snapshots −0.1 to +2.1 % (EC–EC 0.461 against 0.452); from the minima up to +11.5 % (EC–EC 0.504). PF₆⁻ gets μ = 0.54 ± 0.23 D from the snapshots, while the paper prints 0. Through Eq. 14's c₁ term this moves K of a solvent–PF₆⁻ pair by less than 0.5 % |
| 1 | Q3: PF₆⁻ charges | **changed:** our ESP fit **without** the hyperbolic restraint (P +1.139, F −0.357 e). Report CL&P (P +1.34, F −0.39) beside it | With the design's stage-1 restraint (a = 0.0005, §2.2 of the R1 design) the fit gives P +0.776, F −0.296, ESP RMS 8.0·10⁻⁴ au on the 750 Mantina points. With the restraint off: RMS 4.1·10⁻⁴. CL&P on the same points: 5.6·10⁻⁴. By O_h symmetry the fit has one free parameter, so the restraint is not needed to pin P. Here it moves P by 0.36 e and doubles the RMS. The carbonates are hardly affected (EC carbonyl O −0.530 with the restraint, −0.539 without). Implemented 2026-12-19 (`UNRESTRAINED` in `pol_r1_params.py`; tested) |
| 1 | Q4: the Li⁺–F override | confirm the amendment ("pairs with Li⁺, fitted only to QM"). Fit it only after Q3 and item 3 are settled | The override absorbs whatever the PF₆⁻ charges do at 1.9 Å. Refitting costs minutes and no QM |
| 1 | PF₆⁻–PF₆⁻ K_LJ = 1.0 | confirm, as for R0 (author, 2026-12-11) | The paper prints no value (Table 10). Eq. 14 comes from CL&Pol, which scales ion–ion pairs; for two anions its c₀ term (Q² = 1) would give a strongly reduced K. C1 tests the sensitivity, as planned |
| 1 | Q5–Q8 | Q5 (b) with (a) as the check; Q7 S first, P as fallback; Q8 superseded by the VC `--checks` (README choice 7): confirm. **Q6, see the note below** | — |
| 2 | LJ in R1 | the base set (`opls-aa-carbonates`), with Dang's Li⁺ (σ 1.506 Å, ε 0.165 kcal/mol) as R0 and as the `qm-pol` source implements it | For EC, EMC, DMC and PF₆⁻ the base set's LJ **equals** SI Fig. 2 (`opls-pol/lj.json`) type by type: σ to 0.002 Å (F 3.12 against 3.118 read by eye), and ε identical after kJ → kcal. So the choice changes nothing for these four species. It decides only VC (base set only) and Li⁺. The issue text says "the Li⁺ of the base set", which would be Jensen & Jorgensen 2006 (σ 2.87 Å, ε 0.0005 kcal/mol). The source takes Dang (`qm-pol/source.toml`, `li_lj`). Dang keeps R0 and R1 comparable, and the overrides replace Li⁺–O(carbonyl) and Li⁺–F anyway |
| 3 | Li⁺ Drude particle and α | keep the Drude particle, with our QM α = 0.0290 Å³ | **Literature:** free Li⁺ 0.192486 a.u. = 0.0285 Å³ (Hylleraas plus relativistic correction) and 0.1883(20) a.u. = 0.0279 Å³ (spectral analysis), both in Mitroy, Safronova & Clark, J. Phys. B 43, 202001 (2010), Table IV. Ours (M06-2X/aug-cc-pwCVTZ, `r1_minima_Li.json`) is +1.8 % and +4.0 % above them. OPLS&Pol's 0.019 Å³ (SI Table 9, p. S24; verified in #84) is 33 % below and has no stated source. CL&Pol uses 0.032 (as quoted in SI Table 11, p. S29). **Magnitude:** q_D = √(2K_D α / k_e) is 0.296 e (0.239 e at 0.019). In the field of a bare −1 e at the Li–P distance of the face minimum (2.46 Å), −½αE² is 0.13 kcal/mol (0.09 at 0.019), an undamped upper bound. So the choice of α moves Li⁺ binding by < 0.05 kcal/mol, against the L1 band of 0.5. **Numerics:** this is the smallest Drude charge of the model (F 1.1 e; P, α 2.46 Å³, 2.7 e, the near-cancelling pair of #73), and the displacement is about 0.016 Å, so it adds no precision problem. **Conflicts:** the builder refuses packages that mix polarizable and fixed-charge molecules (`ucmd_builder/forcefield/drude.py`, `resolve_package`), and OPLS&Pol gives Li⁺ a Drude core (SI Note 2, Eq. 17; Note 11). So R1 design §2.3 ("no Li⁺ Drude particle; it enters no R1 term") is wrong. α_Li enters q_D, the Thole screening of the Li⁺ pairs and the override fit |
| 4 | ESP radii | Merz–Kollman for H, C, O; Mantina (P 1.80, F 1.47 Å) for PF₆⁻ | MK charges are closer to SI Table 7 than Mantina charges: EC RMS Δq 0.073 against 0.095 e, DMC 0.044 against 0.066 (max 0.116 and 0.103 with MK). Multiwfn's default radii (the paper's) are still unchecked |
| 5 | EMC conformers | six starts: confirm. **New:** charges from a joint RESP over cc-g and cc-t instead of the lowest alone | All six starts give distinct minima. cc-g and cc-t lie 0.04 kcal/mol apart (M06-2X/aug-cc-pVTZ; Boltzmann 0.51 and 0.48); the other four are 3.0–3.4 kcal/mol higher (≤ 0.3 % each). RESP on cc-g alone and on cc-t alone differ by up to 0.07 e (carbonyl C 0.905 against 0.973, carbonyl O −0.556 against −0.606), so "the lowest" picks the charges by a coin toss. Implemented 2026-12-19 (`CHARGE_CONFORMERS` in `pol_r1_params.py`; tested); the joint carbonyl C is +0.933 |
| 6 | Li⁺–PF₆⁻ curve on the face motif | confirm, no rerun | Face is lowest at both levels. MP2/aTZ E_int (CP): face −142.51, edge −139.66, vertex −124.00 kcal/mol. `cbs-cv`: −145.38, −142.55, −126.37 (`r1_li_minima_mp2_aug-cc-pvtz.json`, `r1_li_cbs_cv.json`). Edge and vertex serve as L6's held-out points |

**Note on Q6 (bands).** The design wanted the bands fixed "before any R1 number exists", and R1 numbers now exist. On
the reproduction checks of R1 design §6 they give:
- **Pass:** A (±2 %) and K_LJ of the neutral pairs (±3 %).
- **Miss:** q' (max |Δq| ≤ 0.05 e, RMS ≤ 0.03 e): EC 0.116/0.073, DMC 0.103/0.044 with MK radii. Lifting the restraint
  narrows DMC to 0.066/0.030, but EC stays at 0.107/0.058.
- **Miss:** the lumped heavy-atom α (each within 10 %). The α-V split gives carbonyl C 0.83 Å³ against 1.24 printed
  (−33 %) and carbonyl O +18 %. CH₂ with its H is 1.80 against 1.76.

**Decided: the bands stay as written, and the two misses are recorded as misses.** Design §6's rule for a miss applies:
diagnose, α-P cross-check, then the author chooses R1's or R0's value per quantity. Changing a band now would be fitting
the criterion to the result.

*(2026-12-31, diagnosis so far: `b3lyp` instead of `b3lyp5` moves the charges by less than 0.001 e, and field step and CPKS move
the molecular α by less than 0.01 %. Neither is the cause. EMC misses the q' band too, 0.149/0.064 for the joint fit. Open: D3, the
MK point density, α-P. [Results](../../studies/2026-12-22_r1-l5-and-checks/README.md), §4.)*

**Still open for R1** (POL-D6): the r_CoM run of the fixed-charge mixture (K_LJ of every solvent–PF₆⁻ pair needs it), the
Li⁺ override fit (after it, with the PF₆⁻ charges above), the diagnosis of the two misses, `r1_params.json`, and the
author's review.

## 5. Software work (the infrastructure, test-first)

| piece | change | invariant or ADR touched |
|---|---|---|
| **spec** | v0.2.0: Drude sites per atom (k_D, q_D or α, Drude mass taken from the core, Thole a), screened-pair rule, Li⁺ damping pairs (b, c), K_LJ through pair overrides (ADR 0015) or a per-species ε scale. JSON Schema, validator, fixtures | spec change, **author's approval** (Q3); invariant 5: the package carries the Drude masses, the engine guesses none |
| **builder** | parameter source `opls-pol` (R0), later `qm-pol` (R1); Drude-site generation and the K_LJ table; recipes unchanged | ADR 0008 plug-in |
| **bridge (OpenMM)** | `DrudeForce`; Thole over all Drude pairs and the Li⁺ damping as custom forces; `DrudeNoseHooverIntegrator` (or Langevin, Q5); Drude temperature and wall events in the log | ADR 0010; invariant 10 holds in the reference engine |
| **engine (Rust reference)** | energies and forces of the Drude terms for single-point conformance (as the bridge's conformance check does now); dual-thermostat dynamics later, as an operator | ADR 0010 requires the reference; **proposal: forces now, dynamics later** (Q5) |
| **outputs** | cores only, in canonical order (invariant 4); Drude positions not in the trajectory unless asked, induced dipoles as an optional dataset | spec |
| **analysis** | no change for T1–T6; T8 (ε) needs the total dipole incl. induced dipoles; TDF by the A1.7 method | — |

**Tests before code** (each named in its task, none loosened):
- finite-difference forces of every new term;
- a two-particle Drude–Thole case against its closed form;
- OpenMM against a NumPy reference to 10⁻⁶ relative: M4-0's `li_binding_drude.py` already assembles OPLS&Pol in OpenMM's
  Reference platform and serves as the starting oracle;
- Reference against HIP, mixed and double;
- energy conservation of the extended Lagrangian with the thermostats off;
- the Drude temperature staying near 1 K in a production-length run, and wall events counted.

### Barostat and pressure tensor with Drude particles (#75)

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).** The author adopted the
recommendation of 2026-12-17. Pressure tensors of Drude packages (Green–Kubo viscosity, T2) are computed in double precision only. The
decision of #73 already puts every Drude production run on `gpu-hip-double-pol`, and the bridge's tensor probe uses the
run's precision, so this adds no cost. Evidence: on three configurations of the 7036-atom R0 box the tensor is
≤ 0.24 bar off the engine's analytic virial in HIP double and 5.3–13.7 bar off in HIP mixed, on a virial of up to
57 000 bar (ucmd-engine `validation/pol-d3p-npt/REPORT.md` §3). The mixed error is rounding noise, about 1 % of the
off-diagonal standard deviation (520–570 bar), so it would add little to a Green–Kubo integral; it is still above the
1 bar per component that V-1 fixed for the comparison with the CPU engine ([V-1-viscosity-gpu.md](V-1-viscosity-gpu.md), decided 2026-11-28), and a mixed-precision tensor would need that criterion
changed, which needs a decision of its own. The barostat rule and the molecular-pressure deviation of the same issue are in
[ADR 0028](../decisions/0028-barostat-and-drude-particles.md).

## 6. Dynamics campaign (after the software gates)

| run | system | what it answers | estimate |
|---|---|---|---|
| C0 | neat EC (40 °C), EMC, DMC, OPLS&Pol's states and ours | R0 reproduction gate (SI Tables 12–13); T7, T8 | small boxes, hours each |
| C1 | 1 M LiPF₆ EC:EMC 3:7, 20 °C, the 7036-atom box, 3 replicas × 30 ns NVT after NPT. *Proposed, not approved (2026-12-27):* on one replica, 60 ps more with positions and velocities every 2 fs ([pol-g3-vibration-check.md](pol-g3-vibration-check.md) §3.1) | T1, T2, T3, T6; Li⁺ shell. *Proposed:* G3's condition, whether the bands respond to Li⁺ (same file, §3.5) | about 1–2 GPU days at 50–100 ns/day; the segment minutes and about 5 GB |
| C2 | t₊ and the frame conventions (ADR 0013) from C1, and a longer arm if C3 of A1.5 asks for it | T4 | analysis |
| C3 | c = 0.5, 1.5, 2 M at 20 °C; T = 10, 30, 40 °C at 1 M | T1–T3 over c and T | about 1 GPU week |
| C4 | TDF (A1.7 method) | T5 | per A1.7 |

Each run gets a study README with question, protocol, analysis and pass criterion before its first step
(publication.md). C1 goes to R1 parameters too, once R1 exists, as the same study with a second arm.

## 7. Steps and gates

| step | content | gate |
|---|---|---|
| **D0** | this plan | author approves; answers Q1–Q8 |
| **D1** | spec v0.2.0 proposal + ADR (Drude sites, screened pairs, Li⁺ damping, K_LJ) | author approves the spec change |
| **D2** | builder source `opls-pol` (R0), packages for C0 and C1; validator passes | tests |
| **D3** | bridge Drude backend + Rust single-point conformance; the test list of §5 | tests; timing of the complete model (≤ 4× LJ) |
| **D4** | C0: R0 neat liquids against OPLS&Pol's printed numbers | **reproduction gate**: within the paper's scatter, else stop and report |
| **D5** | C1 with R0 (and the M1 control) | report against T1–T3, T6. *Proposed, not approved (2026-12-27):* and the G3 check of [pol-g3-vibration-check.md](pol-g3-vibration-check.md), pass rule fixed in C1's README before the segment is analysed |
| **D6** | R1 inputs (QM jobs in the queue: RESP, α, Li⁺ curves, VC/PC), R1 source | QM checks; author reviews R1 before C1-R1 |
| **D7** | C1 with R1; C2–C4 with the better of R0 and R1 | the measurable-set report (the next summary) |
| **D8** | Raman (Part B), with α from the Drude model or the QM route | separate gate. *Proposed, not approved (2026-12-27):* D8 chooses the source of α; the QM ∂α/∂x job and A10.3 also wait for a pass of the G3 check ([pol-g3-vibration-check.md](pol-g3-vibration-check.md) §3.5), which D8 does not replace: a fail stops the intensities for that model and does not reopen D8 (same file, §5) |

D1–D3 are code and touch no physical parameter. D2 and D3 can run in parallel once D1 is approved. The GPU is free
now, so C0 can follow D3 within days.

## 8. Open questions for the author

- **Q1. Order:** R0 (published OPLS&Pol) first as the reproduction step, then R1 (our QM)? *(Recommended: yes.)*
- **Q2. Bands** of §2, T1–T8: confirm or change before the first production run.
- **Q3. Spec:** v0.2.0 with Drude sites as in §5, and K_LJ through pair overrides (many pairs) or a new per-species ε
  scale (one field)? *(Recommended: per-species scale; fewer numbers, closer to the paper.)*
- **Q4. Calibration:** if R1 misses, may neat-solvent ρ and ΔH_vap be declared calibration targets (never electrolyte
  transport)? Or does a miss stay a reported miss?
- **Q5. Reference engine:** Drude forces in the Rust engine now (single-point conformance), and its Drude dynamics
  later as an engine task? And Nosé–Hoover (as OPLS&Pol) or Langevin for the Drude thermostat?
  *(Recommended: forces now; Nosé–Hoover, as the paper and our production thermostat.)*
- **Q6. R2 (AI-2):** keep it as the destination at the current cost? Or approve the cheaper scheme for its dimer sets?
  That scheme is SAPT0 shapes with a SAPT2+(3)δMP2 correction at a few points per class; it needs its own gate test
  against AI-1's references.
- **Q7. Charge-scaling trial M3 (ζ_ECC = 0.721, approved, not run):** drop it in favour of this iteration, or run it as
  a second fixed-charge control? *(Recommended: drop; M1 with ζ = 0.75 is already the control.)*
- **Q8. The Gruber electrolyte (VC):** wait for R1, which covers VC? *(Recommended: yes.)*

**Answers (author, 2026-12-09: "I take your recommendations"):**

| Q | answer |
|---|---|
| Q1 | yes: R0 first, then R1 |
| Q2 | the bands of §2 as proposed (T1 ±1 %, T2 ±20 %, T3 ±15 %, T4 ±0.1, T5 ±25 %, T6 ±20 %, T7 ρ ±1 % / ΔH_vap ±1 kJ/mol / η ±20 %, T8 ±15 %) |
| Q3 | a per-species ε scale (one field per species pair) |
| Q4 | no recommendation was given; recorded as §4 proposes: neat-solvent ρ and ΔH_vap may become a declared calibration only after an R1 miss, declared in the study README before the fit; electrolyte κ, η, t₊ never. The author may overrule |
| Q5 | Drude forces in the reference engine now (single-point conformance), Drude dynamics later; Nosé–Hoover for the Drude thermostat |
| Q6 | no recommendation was given; recorded as deferred: R2 stays the destination, the cheaper scheme is decided after R1 |
| Q7 | M3 (ζ_ECC trial) dropped; M1 with ζ = 0.75 is the control |
| Q8 | yes: the Gruber electrolyte waits for R1 |

**Further answers (author, 2026-12-11):**

| question | answer |
|---|---|
| spec 0.2.0 (ADR 0026) | approved, with choice 8 changed: Drude particles start relaxed |
| K_LJ of PF₆⁻–PF₆⁻ in R0, which the paper does not print | "use a reasonable scaling": **1.0**, i.e. OPLS-AA's own ε, unscaled. Our assumption, not OPLS&Pol's number; every R0 result with LiPF₆ says so, and C1 tests how sensitive it is |
| temperature of the neat EC run (C0) | 20 °C. EC melts near 36 °C, so this is a supercooled liquid: it has no measured density or D to compare with, and the paper does not print the temperature of its own EC numbers |

### Precision of Drude production runs (#73)

**Answer recorded by Jo, 2026-12-14** (kept as the record). #73 was assigned to Jo but carries no delegating comment, so
it did not count as decided. The decision below agrees on HIP double and differs on looking for the cause.

Production runs of Drude packages use HIP double (`gpu-hip-double-pol`). Evidence: on the 7036-atom R0 box mixed fails the
conformance energy (1.9e-6 against 1e-6, job 6d27; forces 1.7e-5 are within 2e-4), double passes (1.9e-7, forces 9.7e-8) at
7.7-8.0 ns/day against 33 ns/day mixed (`studies/2026-12-12_pol-chain-smoke/README.md`, `ucmd-engine/validation/pol-d3-drude/REPORT.md`).
A Drude-specific mixed tolerance would loosen a global criterion (ADR 0010) for one model and needs its own ADR; chasing
the cause is unpromising (the near-cancellation of the +-2.7 e core and Drude charges, POL-D3 report section 6). Cost:
about 4 times the mixed GPU time (about 11 GPU days for 3 x 30 ns at 8 ns/day, section 8 of the Gruber design).

#### Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19)

The author adopted Claude's recommendations of 2026-12-17, Q73.1–Q73.3 included.

**Decision: (a) now as the interim rule, (c) before (a) becomes the campaign rule; (b) only in the form (b′) below,
and only if (c) supports it.**

1. **Interim, effective now:** every Drude run uses HIP double (`gpu-hip-double-pol`) until this section is
   decided again. This is what ADR 0012 already implies, independently of the failed check: its §1 puts validation
   runs (C0 is one) in double, and its §3 admits mixed for production only after a statistical comparison with double
   on the same stack. That comparison exists for the plain model (`validation/e37-precision`), not for a Drude model.
2. **Before the Gruber campaign's run lengths are fixed (#72 Q7), the cause is looked at (option c).** Jo's answer
   calls this unpromising; the cost at stake justifies it. Two small queue jobs were submitted on 2026-12-19:
   `studies/2026-12-17_pol-precision-terms` (CPU, about 10–20 min; GPU, about 10 min). They split the 0.78 kJ/mol by
   force group, measure the force and barostat-ΔU errors that matter for dynamics, and time mixed and double in the
   same harness. At stake: set A of the campaign is about 200 GPU days in double and 41–61 in mixed (Gruber design
   §8.1), because the Drude pressure tensor and MD are much slower in double than §8 assumed.
3. **(b′) instead of (b):** do not loosen the 10⁻⁶ energy limit. If (c) finds the deviation in the PME handling of the
   large core–Drude charges, with forces and ΔU errors harmless, the check can keep 10⁻⁶ evaluated **in a double
   context at start-up** (model identity at full precision, a few seconds), while the run steps in mixed and its forces
   meet the mixed tolerance 2·10⁻⁴ (ADR 0012 §2). That changes ADR 0012 §2 ("within 1e-6 in energy for every
   precision"), so it needs an ADR amendment, and mixed then still has to pass ADR 0012 §3's comparison on a Drude box
   (NPT; the `-pol` tags have POL-D3p since the GPU worker's restart on 2026-12-21).
4. **Why the relative energy criterion is fragile here:** the conformance configuration displaces every particle by
   0.01 nm, Drude particles included, so its energy (+4.06·10⁵ kJ/mol) is mostly spring and bond strain. The same
   0.78 kJ/mol is 9·10⁻⁶ of the relaxed start energy (about −8.4·10⁴ kJ/mol). The margin of double (1.9·10⁻⁷, i.e.
   0.08 kJ/mol) is therefore also smaller on other boxes than the number suggests; the diagnosis measures both.

**Answers:**
- Q73.1: HIP double for all Drude runs as the interim rule, effective now: **yes.**
- Q73.2: submit the two diagnosis jobs: **yes.** CPU part done 2026-12-19, GPU part queued (state and result: the
  study README, §6).
- Q73.3: if (c) supports it, (b′) may be written up as an ADR amending ADR 0012 §2, with a Drude-box statistical
  comparison as its admission test: **yes.** The 10⁻⁶ limit itself does not change. The ADR needs its own approval.
- Queue tag: `gpu-hip-double-pol`.

#### DRAFT of the final decision: waits for the GPU job `a50c` and for the author (not decided)

Written 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) while the author is away. **Nothing here is decided.** The
interim rule above (HIP double for every Drude run) stays in force. When the GPU part is in, the author picks the row
of the outcome table that matches, or none, and this block becomes the decision with its date and who decided.

**Evidence so far** (R0 box, 7036 atoms and 3708 Drude particles, unless stated otherwise):

| quantity | HIP mixed | HIP double | OpenMM CPU platform | source |
|---|---|---|---|---|
| conformance energy, relative (limit 10⁻⁶) | 1.9·10⁻⁶, **fails** | 1.9·10⁻⁷ | 2.7·10⁻⁷ | jobs `6d27`, `977e`; `4878` |
| conformance forces, relative (limit 2·10⁻⁴ mixed, 10⁻⁵ double) | 1.7·10⁻⁵ | 9.7·10⁻⁸ | 9.6·10⁻⁶ | same |
| ΔE of the conformance configuration | −0.78 kJ/mol | 0.08 kJ/mol (sign not recorded) | +0.11 kJ/mol | same |
| share of ΔE in PME (direct + reciprocal), `reference` / `relaxed` | GPU part | GPU part | 99 % / 100 % | study README §6 |
| largest force deviation of a group, `relaxed` | GPU part | GPU part | 6.4·10⁻⁴ (PME direct), above 2·10⁻⁴ | §6 |
| largest ΔU error of six volume moves | GPU part | GPU part | 0.046 k_BT (limit of §4: 0.1) | §6 |
| pressure tensor against the analytic virial | 5.3–13.7 bar | ≤ 0.24 bar | – | ucmd-engine `validation/pol-d3p-npt` §3 |
| MD speed | 33.5 ns/day (timing script, busy CPU) | 7.7–8.0 ns/day (chain runs) | – | POL-D3 §5; chain smoke README |
| neat EC box of C0 (2000 atoms, 1200 Drude particles): conformance energy | not run | not run | 2.1·10⁻⁶, fails | C0 README §7 |

- **The model is identical:** OpenMM's Reference platform agrees with the Rust engine to 3·10⁻¹⁰ (energy) and
  5·10⁻¹⁴ (forces). What differs is arithmetic precision.
- **The CPU platform is not HIP mixed.** On the same box its deviation is seven times smaller and has the other sign,
  and it ran in OpenMM 8.6.1 (oracle venv), not the 8.5 of the HIP image that production uses. Its localisation in PME
  and its force miss may not be carried over; the GPU part measures both in 8.5.
- **Observed on the CPU platform, not yet explained:** ΔE is almost the same on two very different configurations
  (+0.109 and +0.113 kJ/mol at energies of +4.06·10⁵ and −8.4·10⁴ kJ/mol), and the ΔU errors are small. That looks
  like an offset that hardly depends on the positions. One possible reason (a hypothesis): at small separation the
  core–own-Drude exclusion term tends to a constant, −k_e q_c q_D · 2α/√π, so its single-precision rounding is nearly
  the same for every pair of a kind and adds up linearly. If HIP mixed behaves the same way, the energy check fails on
  an offset that enters neither forces nor ΔU. That is the case (b′) was written for.
- **Forces are a separate question.** In the relaxed configuration (smallest core–Drude distance 2.6·10⁻⁵ nm) the
  CPU platform's PME direct-space force misses 2·10⁻⁴. The conformance configuration hides this, because its
  largest force comes from the displaced springs. Which particles carry the miss is not measured yet (proposal P1
  below).

**The open GPU part:** job `j20261219-145501-a50c` (tag `gpu-hip-double-pol`, about 10 min) runs the same script on
Reference, HIP mixed and HIP double in OpenMM 8.5, and times both precisions in one harness. It is the next GPU job
after the −20 °C run `81c0` (58.9 of 100 ns on 2026-12-22 at 34–56 ns/day, so it should end on 23 or 24 December).
Its inputs were checked on 2026-12-22 without the GPU: run.toml, reference.json and the package of `r0_m1start/T20C`
(readable, on the Linux disk), the engine worktree `ucmd-engine-pol-eb50e42` at `eb50e42` with a clean bridge, the
image `ucmd-openmm:gfx906-hip` (OpenMM 8.5, HIP platform present, all imports of the script resolve), the render node,
and the worker's configuration. The summary job `j20261222-111710-bb65` (CPU, after `a50c`) applies the readings of
the study README §4 and writes `out/gpu/summary.md` in the queue's copy `local/2026-12-17_pol-precision-terms/`.

**What each GPU outcome would mean** (readings of the study README §4, fixed before the run; HIP mixed):

| outcome | (a) HIP double | (b′) energy check in double, run in mixed | (c) the cause | campaign cost (#72, Gruber design §8.1) |
|---|---|---|---|---|
| **A.** Reading 1 met (in PME), reading 3 met (every group < 2·10⁻⁴ on both configurations, every ΔU error < 0.1 k_BT) | stays the rule until (b′) is admitted | **eligible** (Q73.3). The ADR draft 0029 goes to the author. Order: ADR accepted, then bridge code for the start-up check in a double context (today's check refuses a mixed Drude run, so nothing in mixed can start before), then ADR 0012 §3's comparison on a Drude box (NPT with POL-D3p). The precedent `validation/e37-precision` runs NPT 1 ns and NVT 0.2 ns per precision, about 5–6 GPU hours here at the speeds above (estimate) | explained as far as §4.1 goes: OpenMM's single-precision PME handling of the large Drude charges, not our kernels (the core–own-Drude exclusion term is the suspect; P1 would show it) | after admission R1 production runs in mixed: the anchor point 2.9–4.4 GPU days instead of about 15, set A 41–61 instead of about 200 (with controls about 60–90 instead of about 270). B1 (anchor first) is unchanged |
| **B.** Reading 1 met, reading 3 missed (as on the CPU platform) | **becomes the campaign rule**; #73 closes with (a) | off the table: "mixed is not pursued" (§4.3) | located, but not in our kernels. The only way back to mixed is a numerically stable core–own-Drude exclusion term in the bridge; whether OpenMM can express it without changing the model is that design's first question (engine work, test-first, a decision of its own) | double: anchor about 15 GPU days, set A about 200 (about 270 with controls); B1 stands, and #72 Q7 is fixed with double costs |
| **C.** Reading 1 missed, the Thole/TT groups carry ΔE (reading 2) | stays the interim rule | not eligible before the fix | a formulation fix in `drude.py` (ucmd-engine), test-first, then the same GPU job again (about 10 min) | plan with double until then |
| **C′.** Reading 1 missed, another group carries ΔE (e.g. DrudeForce, LJ) | stays the interim rule | not eligible | not covered by §4: report and ask | plan with double |
| **D.** The job fails, or the harness's HIP mixed conformance energy differs clearly from `6d27`'s 1.9·10⁻⁶ | stays | – | triage the failure, or explain the difference first (bridge `eb50e42` against `b3ad7b4`, same Drude model) before reading the rest | – |

- **Speed (reading 4), whatever the row:** if double is within 2× of mixed in the harness, `plan_numbers.py` is
  recomputed with the measured ratio (a docs change, no GPU); otherwise Gruber design §8.1 stands. The harness times
  MD only. The Green–Kubo runs are set by the tensor (0.07 s mixed, 0.14 s double per tensor), so for them the ratio
  is about 2 in any case.
- **Not covered by ADR 0012 §3:** the pressure tensor. In row A, whether the Green–Kubo runs may use the mixed tensor
  (5.3–13.7 bar against the analytic virial, against ≤ 0.24 bar in double) is a question of its own. The plain-model
  Green–Kubo runs use the mixed tensor today (2.2 bar, ucmd-engine `validation/v1-pressure-tensor` §2).

**Proposal P1 (not submitted; cheap, no new parameter; scripts in PR #142):** split the force deviation of the relaxed configuration by
particle. Which atoms and Drude particles carry it, how much of it is internal to a core–own-Drude pair (equal and
opposite, so it moves only the Drude particle, by δF/k_D) and how much acts on the atom. CPU platform about 5 min of
CPU; the same on HIP mixed about 5 min of GPU. This changes no reading. It says where a bridge remedy (row B) would
have to act, and whether reading 3's force criterion measures what matters for the dynamics; that is the author's
call.

**Decided 2026-12-29 by Claude Opus 5.6 (`claude-opus-5-6`) under PyProgMo's delegation; open to overrule: row B.** HIP mixed
met reading 1 and missed reading 3 (forces 3.3·10⁻⁴), so double is the rule, ADR 0029 is withdrawn and P1 is not run. The
cause of the energy offset is known now: study README §9. [delegated-2026-12-29.md](../decisions/delegated-2026-12-29.md) D1, D3.
The questions below are answered by it.

**Questions for the author on return:**
1. Which row applies, after reading `summary.md` of job `bb65`? Or overrule.
2. Row A: approve, change or reject the ADR draft 0029 and its admission run. Decide whether the Green–Kubo runs may
   use the mixed tensor.
3. Row B: close #73 with (a). Is the bridge remedy worth a design note, or is double final for R1?
4. The one reading choice in `summarize.py` (PME share as a signed sum, as §6 computed it; PR #138).
5. P1: run it or not (PR #142; CPU about 5 min, HIP mixed about 5 min).

**Deliverable once decided:** this block becomes "Decided (date, who)". The queue tag line in
`tools/queue/docs/agents.md` ("Double is the rule for every Drude run until mixed is admitted") stays as it is in rows
B–D. In row A it changes only after the ADR is accepted, the comparison has passed and the bridge has the double
start-up check: then `gpu-hip-mixed-pol` for production and `gpu-hip-double-pol` for validation and NVE runs
(ADR 0012 §1).

## 9. Not decided here

- No parameter is chosen and no band is fixed; §2 and §4 propose.
- No spec change, no code, no job. The first job is D3's timing of the complete model, after D1–D2.
- Raman production (Part B), AI-2's dimer sets (R2) and SC-7's next map point are not decided here. SC-7's EMC refit is
  superseded for the polarizable model, because R0 and R1 refit nothing to ρ or ΔH_vap. It stays on record for the
  fixed-charge model.

## Part B: α as a property (Raman)

Unchanged from 2026-12-08 in [polarizability-property.md](polarizability-property.md). The polarizable model adds a
third source for α(t): the Drude model's own response (sum of the induced dipoles' response to a uniform field). Which
source Raman uses is decided at D8.

## 10. Start state of the first polarizable runs, C1 (#74)

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).** The author adopted the
recommendation of 2026-12-17: start (c), with (a) as the fallback.

**Question.** Which configuration starts C1 (R0, the 7036-atom 1 M LiPF₆ EC:EMC 3:7 box, 3 replicas)? No engine
minimizes a package with Drude particles (`ucmd minimize` refuses them), Drude NPT is new (POL-D3p), and in its GPU check
the R0 box went 1.195 → 1.165 → 1.178 g/cm³ in 50 ps without converging (ucmd-engine `validation/pol-d3p-npt/REPORT.md`
§3). Every start therefore needs a long NPT equilibration; the start decides how safely the first steps run, how
independent the replicas are, and what the R0 arm is compared with.

**Options.**

| | start | evidence | for | against |
|---|---|---|---|---|
| (a) | M1's packing at its NPT mean volume (`m1_1x_s1`, 1.195 g/cm³), PF₆⁻ atoms remapped (`ucmd-build positions --match graph`) | pol-chain smoke (`studies/2026-12-12_pol-chain-smoke/README.md`, Result): T_D ≤ 1.15 K, largest core–Drude distance 0.0114 nm; POL-D3p NPT ran from it | the gentlest start measured; no minimization step | carries M1's liquid structure (ions at ±0.75, Caleman EC) into R0, so the slow parts (Li⁺ shells, ion pairs) start biased toward the control arm; one M1 box per replica must exist (three do: `m1_1x_s1..s3`), and none exists for C3's other c, VC or the R1 compositions |
| (b) | the R0 box as Packmol wrote it (1.205 g/cm³, closest pair 0.220 nm), not minimized | pol-chain smoke: survived 20 ps NVT, but T_D reached 1.54 K and the largest core–Drude distance 0.0190 nm | nothing to prepare | 0.019 nm is just under the 0.02 nm runaway bound that C0 uses as its health criterion (`studies/2026-12-12_pol-c0-neat-r0/README.md` §4); the unminimized neat-DMC box started at 42 kbar with atoms at 600–800 K after 10 fs (same README §3.1). One survival in one seed is thin |
| (c) | **not in the issue:** C0's route. Build the R0 box and its fixed-charge twin (the same recipe with `source = "library"`, `set = "opls-aa-carbonates"`: same packing, same bonded terms), minimize the twin with `ucmd minimize`, put its positions into the R0 package (`ucmd-build positions --match names`) | decided for C0 (#77 Q3; C0 README §9). CPU smoke of C0's DMC box from it: T_D 0.3–0.7 K, largest core–Drude distance 0.0078 nm (C0 README §8). Not yet run on the 1 M box | one start protocol for every polarizable study; works for any recipe (C3's concentrations, VC, R1) with no fixed-charge campaign first; three packing seeds give three independent replicas, as T2 had for M1; the R0 arm and the M1 control both start from a minimized Packmol box, so they differ only in the model | the twin's charges and LJ are not R0's (they only remove overlaps, 100–800 FIRE steps); one CPU minimization per box (M1's 7036-atom box took 787 steps, about a minute, `m1_1x_s1` provenance); untested with ions and Drude particles |

**Decision: (c), with (a) as the fallback.** This differs from the issue's recommendation (a). (a) was the right
call on 2026-12-12, when C0's route did not exist; now the same route is decided for C0, and C1 is the first study of a
campaign (C1–C4, R1, Gruber) whose later boxes have no M1 twin. Starting R0 from M1's equilibrated structure would also
make the R0-vs-M1 comparison depend on how long the NPT stage erases M1's memory. (b) is not recommended: its one
survival came within 5 % of the bound at which C0 calls a run unhealthy.

**Check before the replicas:** the first C1 job runs its NPT from (c) and is judged with C0's health criteria
(`drude_temperature_K` mean below 2 K, `drude_max_distance_nm` below 0.02 nm, no NaN; C0 README §4). If it fails, C1
starts from (a) instead (`m1_1x_s1..s3`, one per replica) and the study README says so.

**Not decided here** (C1's study README, before its first run): the NPT length and averaging window (C0 uses 10 ns and
the last 5 ns, README §3–4; the M1 starts used 5 ns and the last 1 ns, `m1_1x_s1` provenance), and the packing seeds.
The barostat rule for Drude particles is ADR 0028 (#75).

**Tool (done, #74):** the two overlapping tools, `tools/study/positions_from_package.py` (C0) and the smoke study's
`make_packages.py`, are one builder command, `ucmd-build positions PACKAGE --from SOURCE -o OUT --note WHY
[--match names|graph]` (ucmd-builder `src/ucmd_builder/positions.py`, tests `tests/test_positions.py`). It lives in the
builder because the builder owns the initial system and validates every package it writes; it keeps PACKAGE's model,
copies positions and cell, drops velocities, holds no Drude positions (the run relaxes them, spec §5.4) and refuses a
copy that leaves a bond more than 0.02 nm from its r0. Rescaling to a mean volume stays in
`tools/study/package_from_run.py` (it reads H5MD; h5py is kept out of the headless builder). On the real packages it
reproduces C0's `ec/emc/dmc_200` and the smoke study's `r0_m1start` with byte-identical positions.
