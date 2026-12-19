# R5/R6: Lennard-Jones from QM and Drude polarization (design note for ADR 0027; draft, 2026-12-05, Jo)

- **Status:** **accepted as the record of 2026-12-05, superseded** (author review, 2026-12-14,
  UnitcellMD#82) by [AI-2](AI-2-qm-derived-force-field.md) §2.1 (S0: LJ + Drude, each LJ
  coefficient fitted to its SAPT component), [polarizability.md](polarizability.md) and
  [ADR 0026](../decisions/0026-drude-polarization-in-the-spec.md) (spec 0.2.0). Corrections
  recorded by the author: (1) the CHARMM k_D = 1000 kcal mol⁻¹ Å⁻² (U = ½ k d²) is the same
  spring as OPLS&Pol's K_D = 500 (U = K_D d²), not an alternative (§3, Q8.5; units.md §5);
  (2) "IR J(t) includes the Drude motion" (§4) is not true under spec 0.2.0: trajectories are
  cores-only with q′, so the IR is a fixed-charge IR. Q8.4 is overruled for R0/R1, which use
  RESP q′ + Drude like OPLS&Pol, and stays open for R2. The text below is unchanged from the
  draft (design only, nothing implemented, no parameter chosen there).
- **Companions:** ADR 0027 (ab initio first, proposed 2026-12-05, accepted as amended 2026-12-19; its roadmap items
  R5 and R6 are now AB-5 and AB-6);
  [forcefield-strategy.md](../research/forcefield-strategy.md);
  [route-plan.md](../research/ion-model/route-plan.md) and its [README](../research/ion-model/README.md);
  [polarizable-sources.md](../research/polarizable-sources.md);
  [opls-pol/README.md](../research/opls-pol/README.md);
  [M4-drude-diagnostic.md](M4-drude-diagnostic.md) (M4-0, run 2026-12-04);
  [IM-A0-li-lj-and-charges.md](IM-A0-li-lj-and-charges.md).
- **Question:** how R5 (Lennard-Jones / dispersion–repulsion from QM) and R6 (Drude
  polarization, route C) would work, what they cost, and what must be decided first.

## 1. Scope and state

- This is the design for roadmap items R5 and R6 of ADR 0027. It designs; it does not build.
- R1 (QM polarizability α and ∂α/∂x per molecule, `tools/qm/polarizability.py`) exists on
  branch `jo/qm-polarizability`. R3 (RESP charges, `tools/qm`) is in progress on branch
  `jo/qm-resp`. R5 and R6 have no code and no parameters.
- What exists and is reused below: the MP2/aug-cc-pVTZ Li⁺–solvent binding set
  (`tools/qm/README.md`, checked against Olguin 2016 to 0.35 kcal/mol on EC); the T6 dimer
  infrastructure at DFT-D (`tools/qm/cluster_dft.py`, results for ωB97X-D, ωB97M-V, M06-2X in
  `tools/qm/results/`); the M4-0 Drude diagnostic (`tools/ffcheck/li_binding_drude.py`), which
  assembles the transcribed OPLS&Pol model in OpenMM with finite-difference-tested forces;
  the OPLS&Pol transcription with machine checks (`docs/research/opls-pol/`, all pass).
- Ledger status of the references used here (grep of `docs/research/summary/literature.json`,
  2026-12-05): ledgered are `wang2026_*` (OPLS&Pol settings: K_D, Thole a = 2.6, Tang–Toennies,
  K_LJ, dual Nosé–Hoover at 1 K), `olguin2016_table1`, `borodin2009_*`, `maiti2023_*`. **Not**
  ledgered: QUBE (Cole 2016), QUBEKit (Horton 2019), Tkatchenko–Scheffler, the AIM
  partitioning methods (Hirshfeld-I, MBIS, DDEC), the SAPT references, Thole 1981,
  Lamoureux & Roux 2003, the CHARMM Drude papers. Each is marked [to be ledgered] where used.

## 2. R5: Lennard-Jones from QM — the options

ADR 0027 rule: no parameter fitted to experiment; every parameter cites a QM calculation of
this project. The LJ terms are the hardest part (ADR 0027, roadmap note on R5).

### 2a. Atoms-in-molecule electron densities → Tkatchenko–Scheffler C6 and radii → σ, ε

- **What it is.** Partition the QM electron density of each molecule into atomic contributions
  (Hirshfeld-I, MBIS or DDEC [all to be ledgered]), scale free-atom C6 coefficients and van der
  Waals radii by the partitioned volumes (Tkatchenko & Scheffler 2009 [to be ledgered]), and
  convert to LJ σ and ε. This is the QUBE route: Cole et al., *J. Chem. Theory Comput.* 12,
  2312 (2016) [to be ledgered]; its open implementation is QUBEKit, Horton et al. 2019 [to be
  ledgered].
- **An ADR 0027 caveat, stated clearly:** QUBE fits a few global scaling parameters (on top of
  the per-atom QM values) to liquid data. Under ADR 0027 those scalings must either come from
  QM or be taken fixed from the original paper, without refitting. A refit to ρ or ΔH_vap is
  not allowed.
- **Needs:** an electron-density partition per molecule and conformer. Psi4 does not ship
  Hirshfeld-I/MBIS/DDEC partitioning [to be checked]; a partitioner would be a new dependency
  or new code in `tools/qm`. A rule from C6 plus radius to the r⁻¹² repulsive wall is also
  needed; C6 alone fixes only the attractive side.
- **Cost:** one density per molecule and conformer, CPU; cheaper than dimer scans. The
  partitioner is the new work.
- **Transferability:** the atom-in-molecule values respond to the molecular environment, which
  is the route's strength; the repulsive wall and the global scalings are its weak points.

### 2b. SAPT dimer scans

- **What it is.** SAPT0 or sSAPT0 [references to be ledgered] on dimers — Li⁺–solvent,
  solvent–solvent, PF₆⁻–solvent, PF₆⁻–PF₆⁻ — over orientations and distances. SAPT decomposes
  the interaction into electrostatics, exchange, induction and dispersion, so the LJ fit is
  constrained by physically separated terms, and the induction part is handed to R6 instead of
  being folded into LJ.
- **Needs:** SAPT in Psi4 [to be checked]; a per-dimer scan protocol; a fit from dimer curves
  to per-atom-type σ, ε.
- **Cost:** higher per point than DFT-D; the total cost is not known here [to be checked —
  ADR 0027 lists "SAPT cost" as an open risk]. 
- **Transferability:** the best of the three QM routes, because the decomposition separates
  what the model terms must carry. This is also the CL&Pol precedent: SAPT-based scaling of LJ
  when Drude particles are added (route-plan README §3, detail unverified there).

### 2c. Dispersion-corrected DFT dimer curves

- **What it is.** The same dimer set as (b), computed with the dispersion-corrected functional
  that passes T6 stage 1 against MP2 (ωB97X-D, ωB97M-V and M06-2X are already run for the
  Li⁺–solvent dimers, `tools/qm/results/t6_dimers_*.json`). The full interaction curve is
  fitted, without SAPT's decomposition.
- **Needs:** the existing `tools/qm` scripts, extended from single binding energies to distance
  scans; a fit to per-type σ, ε.
- **Cost:** the cheapest QM route per point; single points at DFT-D are minutes on the
  workstation's 16 cores [to be measured on the first scan].
- **Transferability:** good for the pairs that are scanned; no decomposition, so the split
  between LJ, charges and Drude terms is a modelling choice, not a QM output.

### 2d. Keep OPLS-AA LJ as the baseline

- Zero new QM. OPLS-AA was historically fitted to liquid ρ and ΔH_vap (ADR 0027, context
  table), so it is not ab initio. Under ADR 0027 it stays what ADR 0009 became: the baseline
  the ab-initio model is compared with, not the target.

### 2e. Recommendation and the QM data needed

- **Primary route: (c)**, DFT-D dimer scans on the T6-stage-1 functional, with **(b) SAPT on a
  few pairs as the cross-check** once its cost is known. This is ADR 0027's Q27.4 default. The
  reasons: the infrastructure and the functional choice exist (T6); the cost per point is
  known-sized and small; SAPT's decomposition is bought only where it decides something (the
  Li⁺ pairs and one solvent–solvent pair). Route (a) is held in reserve: it is the only route
  that needs no dimer set at all, but it needs a partitioner we do not have and a repulsion
  rule, and its global scalings collide with ADR 0027 (§2a). Route (d) is the baseline, not a
  route.
- **QM data for the first round (a proposal, not a cited number):** dimers EC–EC, EMC–EMC,
  EC–EMC, PF₆⁻–EC, PF₆⁻–EMC, PF₆⁻–PF₆⁻; Li⁺–solvent curves exist from T6. Per pair about 6–10
  orientations (carbonyl-O‑to‑H, dipole-aligned, stacked) times 8–12 distances each [proposal,
  to be fixed by the author], with the EMC and DMC conformers as in the packages. That is of
  order 10³ single points for the first set [estimate].
- **Known trap:** dimer curves underdetermine per-type (σ, ε); many pairs reproduce one curve.
  The fit must be simultaneous over all dimers with shared atom types, and the band it must
  meet is fixed before the fit (§5).

## 3. R6: Drude polarization (route C)

- **Atomic polarizabilities.** R1 gives the molecular α tensor. The Drude model needs an
  isotropic α per non-hydrogen atom. Two partition routes: fit atomic α (and the Thole
  parameter) to reproduce the molecular tensor (the Thole 1981 construction [to be
  ledgered]), or take AIM-partitioned atomic polarizabilities from the density route of §2a.
  OPLS&Pol lumped the H polarizabilities into the bonded heavy atom (ledger
  `wang2026_oplspol_functional_form`). Default: the Thole-type fit of atomic α to R1's
  molecular tensor, one QM level, recorded.
- **Thole screening.** a = 2.6, applied to all Drude pairs, is the OPLS&Pol value (ledgered)
  and the CHARMM Drude convention [to be ledgered]. It is taken from the source, not fitted to
  experiment. OpenMM's `DrudeForce.addScreenedPair` handles an explicit pair list; screening
  **all** pairs in the condensed phase needs a custom nonbonded force (our reading, untested —
  polarizable-sources.md §1a and §2).
- **Drude mass and spring are numerical conventions, not fitted data.** OPLS&Pol: K_D = 500
  kcal mol⁻¹ Å⁻², m_D = 0.4 amu (ledgered; `li_binding_drude.py` uses the same). The CHARMM
  Drude convention is k_D = 1000 kcal mol⁻¹ Å⁻² (= 4184 kJ mol⁻¹ Å⁻²) with m_D = 0.4 amu [to
  be ledgered]. The physical input is α; the Drude charge follows from α = k_e q_D²/k
  (`li_binding_drude.py`, the SI's Eq. 13), so the (k, q_D) pair is one free convention, not
  one free parameter.
- **Dual thermostat and time step.** The extended-Lagrangian Drude scheme with a second, cold
  thermostat on the core–shell relative motion is Lamoureux & Roux, *J. Chem. Phys.* 119,
  3025 (2003) [to be ledgered]. OPLS&Pol runs the Drude particles at 1 K with a dual
  Nosé–Hoover, 1 fs, SHAKE on C–H (ledgered). Our production step is 1 fs (ADR 0017), so no
  time-step change is forced; a check that 1 fs is stable at the chosen k_D belongs to the
  first build.
- **Double counting with gas-phase RESP charges.** An ESP fit is a gas-phase property; in the
  liquid the polarization is then partly counted twice — once in the charges, once in the
  Drude response (ADR 0027, risks). OPLS&Pol's answer was the pair-specific K_LJ removing the
  polarization folded into OPLS-AA's LJ (polarizable-sources.md §1a); a QM-derived LJ (R5)
  avoids that specific double counting, and the charge side stays open. The clean option is to
  fit the core charges with the Drude response present and solved self-consistently, so the
  ESP is reproduced by charges plus induced dipoles together [the CL&Pol/CHARMM-Drude way — to
  be checked and ledgered]. Plain gas-phase RESP plus Drude is the rejected option.
- **Li⁺ polarizability.** OPLS&Pol give Li⁺ α = 0.019 Å³ and add a Tang–Toennies damping on the
  Li⁺ core (b = 4.5, c = 1.0, ledgered; from CL&Pol, Goloviznina 2021). M4-0 showed why the
  damping is not optional: without it the Li⁺ polarization collapses onto an oxygen
  (`tools/ffcheck/README.md`, line 6 of the Drude table). Our α for Li⁺ comes from R1. Default:
  Li⁺ polarizable, TT parameters from the cited source; the alternative (nonpolarizable Li⁺,
  no TT) is simpler and is decision Q8.7.
- **The ζ question.** With explicit polarization there is no charge scaling: ions run at full
  ±1 (opls-pol README: "ions are at the full ±1"), and the screening is the model's own. ζ = 1
  for the Drude track. R2's ζ_ab-initio remains the choice for the fixed-charge ab-initio
  track only (the first half of the minimal experiment, §6).

## 4. Engine, spec, builder and analysis changes

Sizes: S small, M medium, L large. Nothing here is approved; spec changes need an ADR
(CLAUDE.md), precedent ADR 0015 for spec 0.1.2.

| Component | Change | Size |
|---|---|---|
| spec | Drude sites in molecule types (element `null` pseudo-particles exist, spec §3), a core–shell spring bond form, `forcefield.thole_pairs` and a Tang–Toennies pair list next to `pair_overrides` (system-package.md §5.2); dual-thermostat settings in run.toml; CHANGELOG, schemas, fixtures, validator, all readers together (spec §9). One spec minor (0.2.0) + one ADR. | S |
| ucmd-builder | generate Drude sites per molecule type from R1's α table; split q′ = q_core + q_D with q_D from α and k_D (as `li_binding_drude.py` does); build the Thole and TT pair lists; record the transform with its citation (ADR 0008 §4). | M |
| bridge (OpenMM) | `DrudeForce` with explicit screened pairs; `DrudeLangevinIntegrator` / `DrudeNoseHooverIntegrator` exist in OpenMM 8.3.1 (image) and 8.6.1 (venv) (polarizable-sources.md §2); hard wall via `setMaxDrudeDistance` (default 0.02 nm). Condensed-phase Thole on **all** Drude pairs and the Li⁺ TT term need custom nonbonded forces (untested reading). `identity.py` must track molecules including their Drude particles. The conformance gate (1e-6 energy, 1e-5 forces, bridge README) runs against OpenMM's Reference platform, which has a Drude implementation in the source listing; HIP and OpenCL Drude on the gfx906 are untested — a GPU check job first (polarizable-sources.md §4). | M (L if the all-pairs Thole/TT custom forces must be written and tuned for HIP/OpenCL) |
| CPU engine (`ucmd-engine`) | theory.md §15.2 lists polarizable models as not implemented. A native Drude (extended Lagrangian in `ucmd-md`, Thole/TT in `ucmd-providers-classical`, dual thermostat as an operator per invariant 10) is L. **Recommendation: explicitly not now.** OpenMM (Reference for tests, GPU for production) is the only Drude backend; the CPU engine stays the fixed-charge reference. Consequence to record in the R6 ADR: a Drude package then cannot run with only `ucmd` (invariant 11's classical-run self-sufficiency is waived for polarizable packages). | L if implemented; S (one ADR sentence) if deferred |
| ucmd-analysis | Drude particles join their molecule through the bond graph, so molecule-based quantities (COM, diffusion, residence, RDFs, S(k→0)/TDF, Stefan–Maxwell) exclude them by construction once the builder bonds core–shell; masses already include them. κ and t₊ are unchanged in form: the current sums all particles, core and shell charges together (formal charges are a molecule property, spec §3). IR J(t) includes the Drude motion by construction (A8/A10); the Raman intensities use R1's QM ∂α/∂x, not the Drude model. | S–M |

## 5. Validation (held-out; criteria fixed before the runs)

- **Gas phase first, CPU only** (`tools/ffcheck`): the fitted charges + LJ reproduce the R5
  dimer curves within a band fixed before the fit [proposal: mean unsigned error on the well
  and the repulsive wall, number to be set by the author]; the Drude model's molecular α
  tensor reproduces R1's QM tensor [proposal: eigenvalues within a few percent, number to be
  fixed]. The M4-0 test battery is the template: finite-difference forces, closed-form Thole
  case, neutrality (`tools/ffcheck/test_li_binding_drude.py`).
- **Then neat liquids, held-out:** ρ(T), ΔH_vap, ε (A7), η (A6) of EC and EMC, against
  experiment as tests only (ADR 0027 b).
- **Then the electrolyte, held-out:** ρ(c), V_φ, η, κ, D±, t₊, TDF. The bands of route-plan §5
  (ρ ±0.5 %, V_φ ±3 cm³/mol, Li–O ±0.05 Å) become validation bands, not fit targets (ADR 0027
  b). The Gruber 2026 ternary data stay the never-fitted prediction test (route-plan Q8; ADR
  0027 Q27.6).
- **If OPLS&Pol parameters are used as a cross-check:** publication.md rule 4 applies —
  reproduce its neat densities (SI Table 12) and a neat self-diffusion (Table 13) at its level
  first (polarizable-sources.md §1a).

## 6. Order of work, dependencies, and a minimal first experiment

- **Dependencies.** R6 needs R1 (α in, tensor check), R3 (charges in), R5 (LJ in) and the §4
  spec/bridge work. R5 needs only the T6 functional choice and this note's route decision. R2
  (ζ_ab-initio) is on the fixed-charge track only. R4's Li⁺ pair terms fold into R5's dimer
  set: the Li⁺–solvent curves exist (T6; MP2 reference in `tools/qm`).
- **Order:** (1) R1 and R3 finish (in progress). (2) Author's route decision (§8) → R5 dimer
  scans, CPU, Docker Psi4 → LJ fit → ffcheck gas-phase gate. (3) Minimal fixed-charge
  experiment (below). (4) R6 ADR + spec 0.2.0 → bridge Drude on Reference → GPU check on
  HIP/OpenCL → the same experiment plus Drude. (5) R7 validation campaign.
- **Minimal first experiment:** neat EC and neat EMC, R3 charges + R5 LJ, fixed charges; then
  the same two liquids plus Drude. Each liquid: NPT equilibration plus production for ρ and
  ΔH_vap (A5), about 6 ns per liquid per model [proposal].
- **Cost, from the repo's own numbers:** 0.44 GPU h per ns for a 7000-atom box, mixed
  precision (calculation-plan.md; report.md: about 55 ns/day mixed, 34 double, about 1 ns/day
  on 16 CPU threads), scaling with 1/N (A1.7). Boxes of 1000 EC (10 000 atoms) and 1000 EMC
  (15 000 atoms) cost about 0.6–0.9 GPU h per ns [estimate]. Fixed-charge pair: 2 liquids × 6
  ns ≈ 8–11 GPU h [estimate]. Drude multiplies by 2–4 (strategy M4): 17–45 GPU h [estimate].
  Total order 30–55 GPU h, about two nights of the GPU queue in ≤ 2 h jobs (the route-plan's
  own comparison). QM side: RESP is minutes per conformer (strategy, QM method); the dimer
  scans are of order 10³ DFT-D single points, minutes each — order one CPU week [estimate, to
  be measured on the first scan]; the MP2 reference points are 0.3–1.8 h per complex on 16
  threads (`tools/qm/README.md`).

## 7. Risks

- **Ab initio does not guarantee accuracy** (ADR 0027). The baseline's own numbers: η ×4.2 at
  the electrolyte point, ×2.8 for pure EMC (delegated-2026-12-04). An honest R7 outcome can be
  "the fixed-charge ab-initio model fails by factors; Drude needed" — or "fails anyway".
- **The dimer → LJ fit is an inverse problem.** Per-type (σ, ε) are underdetermined by
  molecular dimer curves; conformer weights and orientations are choices. Mitigation:
  simultaneous fit with shared types, bands fixed first (§5).
- **The repulsive wall.** C6-based routes (2a) fix the attraction; the r⁻¹² wall needs a
  separate rule. Dimer fits (2b/2c) get the wall from the scans but inherit the functional's
  exchange repulsion.
- **Double counting on the charge side stays open** even with QM LJ (§3; ADR 0027 risks).
- **GPU Drude is unproven here.** HIP/OpenCL Drude on the gfx906 is untested; all-pairs Thole
  and Li⁺ TT need custom forces (our reading, untested). The fallback (OpenMM Reference/CPU) is
  far too slow for 100 ns (report.md: about 1 ns/day CPU for fixed charge; no CPU Drude
  platform folder in the OpenMM listing, polarizable-sources.md §2).
- **Polarization catastrophe.** Without the Li⁺ Tang–Toennies term the Drude collapses (M4-0,
  line 6 of the Drude table).
- **Cost of production.** 100 ns per state point × 0.44 GPU h/ns × 2–4 for Drude ≈ 90–180
  GPU h per electrolyte state point [estimate from the cited inputs]. Transport statistics
  (Q7's 2 × SEM band) need several replicas.
- **Psi4 coverage.** SAPT in Psi4 and its cost [to be checked]. OPLS&Pol's descriptor chain
  used ORCA 6.0 + Multiwfn; ORCA is not available here (CLAUDE.md), so any equivalent step is
  a method change to validate (polarizable-sources.md §1a).
- **VC.** Not covered by OPLS&Pol; a Gruber-electrolyte Drude run needs our own VC
  parameterization regardless (polarizable-sources.md §1a; SC-9 for the neat-liquid checks).

## 8. Decisions asked of the author

Each with the default I would take; none is taken without a yes.

- **Q8.1, the R5 route:** primary (c) DFT-D dimer scans on the T6-stage-1 functional, with (b)
  SAPT on a few pairs as the cross-check once its cost is known? Default: yes (ADR 0027 Q27.4's
  default).
- **Q8.2, the AIM/QUBE route (2a):** not now; revisited only if (c) fails its gas-phase gate?
  Default: yes.
- **Q8.3, the dimer set:** EC–EC, EMC–EMC, EC–EMC and the PF₆⁻ pairs first, about 6–10
  orientations × 8–12 distances per pair, the Li⁺ pairs from T6? Default: yes; the set grows
  only on a measured failure.
- **Q8.4, charges under Drude:** core charges fitted with the Drude response present
  (self-consistent), not plain gas-phase RESP + Drude? Default: yes — the plain combination
  double-counts polarization (§3).
- **Q8.5, the Drude conventions:** m_D = 0.4 amu, K_D = 500 kcal mol⁻¹ Å⁻², Thole a = 2.6 on
  all pairs, adopted from OPLS&Pol as cited conventions (not fitted), with α per atom from R1?
  Default: yes; the CHARMM values (k_D = 1000 kcal mol⁻¹ Å⁻²) are the documented alternative
  [both to be ledgered].
- **Q8.6, the CPU engine:** no Drude in `ucmd-engine` for now; OpenMM (Reference + GPU) is the
  only Drude backend, recorded in the R6 ADR? Default: yes.
- **Q8.7, Li⁺:** polarizable with the cited Tang–Toennies damping (b = 4.5, c = 1.0), α from
  R1? Default: yes; the simpler nonpolarizable Li⁺ (no TT) is the fallback if the GPU custom
  force is the blocker.
- **Q8.8, spec:** one spec minor (0.2.0) and one ADR covering Drude sites, Thole pairs, TT
  pairs and the dual-thermostat run settings? Default: yes.
- **Q8.9, the minimal experiment:** neat EC and EMC, R3 + R5 fixed charge first, then plus
  Drude, with the §5 criteria fixed before any run? Default: yes.
- **Q8.10, ζ:** fixed-charge track uses R2's ζ_ab-initio; the Drude track runs at ζ = 1 (full
  ion charges)? Default: yes.
