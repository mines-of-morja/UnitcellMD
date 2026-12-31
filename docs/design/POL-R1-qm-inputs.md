# POL-D6, stage R1: the QM inputs of the recalibrated polarizable model (design)

- **Status:** Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19):
  Q1–Q8 (§7) and the choices of #76 are answered in polarizability.md §4, "R1 choices of #76". Where that section
  differs from the text below (§2.2 charges of PF₆⁻ and EMC, §2.3 Li⁺), it holds. Written as a proposal on 2026-12-11. Design only: no QM job is submitted,
  no parameter exists. The first deliverable of task POL-D6 (`docs/tasks.toml`); the second (the `qm-pol` builder
  source) follows after approval and after the jobs below.
- **Reads with:** [polarizability.md](polarizability.md) (the approved plan; R1 in §4, step D6 in §7, Q4 in §8),
  [AI-2](AI-2-qm-derived-force-field.md) (§2.1 the Li⁺ overrides, §3 QM data per term),
  [ab-initio-direction.md](../research/ab-initio-direction.md) (Q-AI.1), [M4-drude-diagnostic.md](M4-drude-diagnostic.md)
  (the Li⁺ gap), [opls-pol/](../research/opls-pol/) (R0's numbers), `tools/qm/README.md` (AI-1, AI-1b, AI-1c).
- **Paper:** C. Wang, Q. Wu, npj Comput. Mater. 12, 248 (2026), doi 10.1038/s41524-026-02118-6, Methods and SI
  Notes 2 and 4, Tables 7–10 (read 2026-12-09, `pdftotext -layout`).

## 1. What R1 changes against R0, and why

R1 keeps R0's functional form (polarizability.md §3) term by term. It changes only where numbers come from.

| quantity | R0 (published) | R1 (this design) |
|---|---|---|
| permanent charges q' of EC, EMC, DMC | SI Table 7 (RESP, ORCA + Multiwfn) | our RESP, same level, Psi4 + our NumPy fit (§2.2) |
| q' of PC, VC | none (not in the paper) | our RESP |
| q' of PF₆⁻ | CL&P (Lopes, as the paper) | our RESP, CL&P reported beside it (Q3) |
| atomic α (H lumped), A, μ | SI Table 9 | our M06-2X/aug-cc-pVTZ values, split over the atoms with MBIS volumes (§2.3) |
| K_LJ | SI Table 10, 8 pairs | SI Eq. 14 from our A, μ, Q and r_CoM, every pair of the species set (§4) |
| Li⁺–O(carbonyl), Li⁺–F(PF₆⁻) | Dang Li⁺ LJ + geometric rule | pair overrides σ, ε fitted to our Li⁺ binding curves (§3) |
| everything else | | **unchanged:** OPLS-AA bonded and LJ of our packages, Dang Li⁺ LJ for the other Li⁺ pairs, K_D = 500 kcal mol⁻¹ Å⁻², Drude mass 0.4 amu, Thole a = 2.6, Tang–Toennies b = 4.5 Å⁻¹ and c = 1.0, Eq. 14's c₀ = 0.25 and c₁ = 0.11, which atoms carry a Drude particle |

**Why these and only these:**
1. **The author asked for it** (polarizability.md, 2026-12-09): recalibrate the force field, reproduce the measurable set.
2. **R0 does not cover the Gruber electrolyte.** VC and PC are missing, and so are K_LJ for EMC–DMC and PF₆⁻–PF₆⁻.
3. **R0 rests on a transcription.** Some numbers were read by eye (`lj.json`, SI Fig. 1). The paper's topology may differ
   from ours (M4-0 §3). Our own QM on our topology removes the doubt for q' and α. The
   Li⁺ LJ read by eye stays, except where an override replaces it.
4. **The Li⁺ gap.** M4-0 found OPLS&Pol's gas-phase Li⁺–EC binding 8.5 kcal/mol too strong against our MP2, and EC −
   EMC at −12.4 against −6.24 kcal/mol (second reading, 2026-12-06). The gap sits in the Li⁺ LJ and the charges, not
   in the Drude part. The overrides are the one place where R1 deliberately leaves the paper's recipe.

**What R1 is not.** It is not R2. Its LJ (except the overrides) and bonded terms stay OPLS-AA, which was fitted to
liquid experiments. R1 adds no experimental number, but it is not free of them, and no R1 result may be called ab
initio. The overrides are fitted to supermolecular totals, not to SAPT components (AI-2 §2.1 does that in R2).

**Spring constant.** The SI writes U_D = K_D d² (Eq. 9) and q_D = √(α·2K_D) (Eq. 13), so the constant of ½ k d² is
k = 2 K_D = 1000 kcal mol⁻¹ Å⁻², as M4-0's code has it. polarizability.md §3 writes k_D/2 · d² with 500, which would
double every polarizability at the same q_D. R1 uses k = 2 K_D; that line should be corrected.

## 2. Monomer quantities: levels, replacements, species, provenance

### 2.1 The paper's levels and ours

ORCA and Multiwfn are not installed. Psi4 1.9.1 (the `ucmd-psi4:1.9.1` image) was probed on a water molecule on
2026-12-09 and 2026-12-11 (about a minute; no production number):

| feature | in the image | used for |
|---|---|---|
| B3LYP, B3LYP5, M06-2X (libxc 6) | yes | geometries, ESP, descriptors |
| D3(BJ), D3zero (`s-dftd3`, `dftd3`) | **no** (QCEngine finds no executable) | Q1 |
| CPKS static polarizability | B3LYP5 and ωB97X-D yes; **M06-2X no** ("Vx: RKS does not support rotated V builds for MGGA's") | code check only |
| finite field (`perturb_h`, `perturb_dipole`) with M06-2X | yes; replaces CPKS for A | A |
| MBIS charges, dipoles, volume ratios (`oeprop`) | yes | atomic α |
| Hirshfeld partition | **no** (`HIRSHFELD_CHARGES` is silently ignored) | — |
| ESP on a point grid (`GRID_ESP`) | yes | RESP, probe fits |
| external point charges (`external_potentials`) | yes | probe α fit |
| RESP plugin (`resp`) | **no** | replaced by our fit |

| step | paper (Methods, SI Note 4) | R1 in Psi4 | what could differ |
|---|---|---|---|
| geometry for the charges | B3LYP-D3(BJ)/def2-SVP | `b3lyp5`/def2-SVP; with D3(BJ) if Q1 adds `s-dftd3` | D3 changes the geometry only, never the density at a fixed geometry |
| ESP | B3LYP-D3(BJ)/def2-TZVP | `b3lyp5`/def2-TZVP, ESP on Merz–Kollman shells | ORCA's B3LYP uses VWN5 (to be confirmed in the ORCA 6 manual before the run); Psi4's `b3lyp` uses VWN-RPA and `b3lyp5` VWN5. Both are run on EC and reported |
| charges | RESP in Multiwfn 3.7 | two-stage RESP (Bayly et al., J. Phys. Chem. 97, 10269 (1993), to be read), NumPy, `tools/qm/resp_fit.py` | Multiwfn's default point density and radii are not printed in the paper |
| A, μ | M06-2X(-D3zero)/aug-cc-pVTZ | M06-2X/aug-cc-pVTZ, (99, 590) grid; finite field for A, SCF dipole for μ | at a fixed geometry only the DFT grid and the numerical derivative: D3 adds no density |
| atomic α | "atom-resolved contributions to A … through wavefunction analysis using Multiwfn"; the scheme is not named | A split by MBIS volumes (§2.3) | the scheme. This is the step most likely to miss |
| structures | the means and SDs of Table 9 run over several structures; the SI does not say which | §2.4 | |

**Note on Table 9.** Every H carries α = 0.134 Å³ with SD 0.000, in every species. The paper's H values therefore look
fixed, not partitioned (our inference; the SI does not say). R1 gives H its own share and lumps it into the heavy
atom, as the model does (SI Note 2). All α comparisons are made on the **lumped** heavy-atom α, which does not depend
on how H was split off.

### 2.2 Charges q'

- **Geometry:** the lowest conformer of each species (§2.4), optimized at the geometry level.
- **Points:** four Merz–Kollman shells at 1.4, 1.6, 1.8 and 2.0 × the vdW radii, about 1 point per Å² (Singh & Kollman,
  J. Comput. Chem. 5, 129 (1984), to be read). ESP from Psi4's `GRID_ESP`.
- **Fit:** stage 1 with hyperbolic restraint a = 0.0005, b = 0.1; stage 2 refits the CH₂ and CH₃ groups with a = 0.001
  on their carbons, the other charges frozen; topologically equivalent atoms constrained equal (the classes of Table
  7: EC H21, EMC H41–H43, …; for PC and VC from the molecular graph). Total charge exact.
- **Sensitivity, reported:** a multi-conformer RESP over the conformers of §2.4 for EMC, DMC and PC.
- **Tests first** (`tools/qm/test_resp_fit.py`): recovery of known point charges from their own ESP with the restraint off
  (to 10⁻⁶ e); invariance under rotation of the molecule; one published RESP example (the reference to be chosen and read
  before the code).

### 2.3 Polarizabilities: A, μ, atomic α

- **A and μ:** M06-2X/aug-cc-pVTZ. A = Tr α / 3, with α_ab = ∂μ_a/∂F_b by central differences at F = ±0.001 a.u. along
  x, y and z (6 SCF runs); a₀³ → Å³ from the constants module. μ from the SCF density at zero field.
  - Psi4's `perturb_dipole` adds +λ·μ to the Hamiltonian, so the field is −λ (the probe gave the sign).
  - Checks: F = 0.002 a.u. changes A by less than 0.5 %; with B3LYP5, finite field and CPKS agree within 0.5 %.
- **Atomic α, method α-V (primary):** A split in proportion to the atoms' volumes,
  α_i = A w_i / Σ_j w_j with w_i = α_i^free · V_i/V_i^free.
  - The V_i/V_i^free are Psi4's MBIS volume ratios. MBIS: Verstraelen et al., J. Chem. Theory Comput. 12, 3894 (2016).
    The volume scaling is that of Tkatchenko & Scheffler, Phys. Rev. Lett. 102, 073005 (2009). Both to be read before
    the code.
  - α^free of H, C, O, F and P come from our own finite-field runs at the same level, averaged over the field directions.
    Only their ratios matter. The published free-atom sets are not used: whether experiment entered them is not checked.
  - Σ_i α_i = A by construction, and every α_i is positive. H is then lumped into its heavy atom.
- **Atomic α, method α-P (cross-check; minima of EC, EMC and DMC):** point charges of ±0.5 e, one at a time, at about
  three positions per heavy atom outside the vdW surface. The lumped α_i of the Drude model (Thole a = 2.6, the
  exclusion reading of D1/D3) are fitted to the induced ESP on the Merz–Kollman points. This is AI-2 §3's route and
  that of the CHARMM Drude field (Anisimov et al., J. Chem. Theory Comput. 1, 153 (2005), to be read). It gives the α
  with which *this model* reproduces the QM response.
- **Rule, fixed now:** R1 uses α-V. α-P replaces it only if α-V misses the α band of §6 and α-P meets it. Both are
  reported.
- **Rejected: splitting the finite-field response itself** (change of MBIS dipole plus charge flow times position).
  Its sum is exact, but the charge-flow part of each atom depends on the chosen origin. In the water probe the O share
  ranged from 17 % to 86 % with the field direction. Outer atoms gain and central ones lose.
- **Model check, reported, not gating:** the molecular polarizability of the assembled Drude model (OpenMM Reference,
  uniform field) against the QM A. Σα = A does not imply this, because Thole couples the dipoles.
- **Li⁺:** α at M06-2X/aug-cc-pwCVTZ (finite field), reported against the printed 0.019 Å³. It enters no R1 term (K_LJ
  = 1 for Li⁺ pairs; no Li⁺ Drude particle).
  *(#76: superseded in part. OPLS&Pol gives Li⁺ a Drude core (SI Note 2, Eq. 17), and the builder refuses to
  mix polarizable and fixed-charge molecules, so R1 needs one too. α_Li then enters q_D, the Thole screening and the
  override fit. Decided 2026-12-19 (PyProgMo and Claude Opus 5.5,
  `claude-opus-5-5`): Li⁺ keeps its Drude particle, with our 0.0290 Å³; polarizability.md §4, "R1 choices of #76".)*

### 2.4 Species, conformers and structures

| species | conformer minima (geometry level, deduplicated by RMSD and energy) | liquid snapshots | snapshot source (existing, fixed-charge) |
|---|---|---|---|
| EC | 1 (envelope) | 10 | `2026-11-17_solvent-densities-tail-on` `ec_pure/T40C` |
| PC | 2 (methyl pseudo-equatorial and pseudo-axial) | 10 | same study, `pc_pure/T25C` |
| VC | 1 (planar) | 10 | `2026-12-03_gruber-vc-nvt-25C` (VC molecules of the three replicas) |
| DMC | 2 (cis-cis, cis-trans) | 10 | same study as EC, `dmc_pure/T25C` |
| EMC | 4 (cis-cis and cis-trans, ethyl trans and gauche) | 10 | same study, `emc_pure/T25C` |
| PF₆⁻ | 1 (O_h) | 10 | `2026-11-28_box-size-1M-nvt1x` |
| Li⁺ | atom | — | — |

- **Why snapshots.** The paper's SDs (rigid PF₆⁻: A = 4.642 ± 0.040 Å³) show that its means run over geometries, most
  likely liquid configurations. R1 follows: **A, μ and α are the means over the 10 snapshots**, each molecule isolated at
  its snapshot geometry, so that mean and SD compare like for like with Table 9. The conformer minima and their
  Boltzmann average (M06-2X/aug-cc-pVTZ energies, 298.15 K) are reported beside them (Q2).
- **μ for Eq. 14:** the arithmetic mean, as the paper prints it; √⟨μ²⟩ is reported too, because Eq. 14 uses μ².
- **Charges come from the lowest minimum**, not from the snapshots. Table 7 prints no SD, so the paper's q' are one fit.
- The snapshots carry the old model's geometry (OPLS-AA bonded terms). That is a model input to a QM descriptor, not an
  experimental number. It is stated in the provenance.

### 2.5 Provenance written per result

Every result JSON in `tools/qm/results/r1_*.json` records:
- the Psi4 version, the Docker image ID, the threads, the wall time;
- the level, basis, DFT grid, convergence thresholds and field strength;
- the geometry (xyz, Å) and its origin: conformer search seed, or study, run, frame, time and system-package hash;
- the git hash of `tools/qm`, the command line.

The R1 parameter file (`tools/abinitio/sets/r1/params.json`, AI-2 §5) carries, per number, its source file, key and
class: `qm-ours`, `qm-ours+md` (K_LJ of the PF₆⁻ pairs, through r_CoM), `inherited-R0` (with R0's source) or
`form-constant`. `tools/ffcheck/param_origin.py` is extended to read it for the
Q-AI.1 audit (§6).

## 3. The Li⁺ pair overrides

### 3.1 Which pairs, and the rule

- **Li⁺–O(carbonyl)** of EC, EMC, DMC, PC and VC: σ, ε per pair (ADR 0015, spec 0.1.2 `pair_overrides`). This respects
  AI-2's rule: an ion–solvent pair, fitted only to QM.
- **Li⁺–F of PF₆⁻:** an **ion–ion** pair. AI-2's rule as written allows overrides "only for ion–solvent pairs". The fit is
  designed here. Using it needs the author's amendment of that rule (Q4). Otherwise Li⁺–F stays at R0, and the Li⁺–PF₆⁻
  curve is a test only.
- **All other Li⁺ pairs** (O ether, C, H, P) keep Dang's Li⁺ LJ with the geometric rule, as in R0. Overrides are final
  pair values. K_LJ = 1 for every Li⁺ pair, as in the paper.
- The overrides are fitted with R1's own q', α, Thole and Tang–Toennies terms, and with the intramolecular exclusion
  reading that D1/D3 fix (M4-0: "literal" and "screened" differ by 2–3 kcal/mol). If any of these changes, the overrides
  are refitted. That costs minutes, no QM.

### 3.2 The level of the curves

The reference is AI-1c's `cbs-cv` at the MP2/aug-cc-pVTZ complex minima (`tools/qm/results/ai1_li.json`). A full
`cbs-cv` point costs 26 min (EC) to 2.5 h (EMC), mostly its CCSD(T)/aDZ step. The scan level is therefore:

- **`mp2cbs-cv`:** the first two terms of `cbs-cv` (HF/aug-cc-pVQZ + MP2 correlation extrapolated aTZ/aQZ, Li in
  aug-cc-pwCVXZ with its 1s correlated, counterpoise), at every point;
- **plus δCCSD(T)/aDZ**, the third term, at three points per curve, interpolated piecewise-linearly in r and held
  constant beyond the outer points. At those three points the target is exactly `cbs-cv`.

**Validation at the minima** (kcal/mol; the `cbs-cv` parts stored in `ai1_li.json`):

| complex | `cbs-cv` | `mp2cbs-cv` | δCCSD(T) | band max(0.5, 2 %) | MP2/aTZ-cv (HF at aQZ) | Δ |
|---|---|---|---|---|---|---|
| Li⁺–EC | −52.64 | −52.17 | −0.47 | 1.05 | −51.77 | +0.87 |
| Li⁺–DMC | −45.52 | −45.02 | −0.50 | 0.91 | −44.64 | +0.88 |
| Li⁺–EMC | −46.35 | −45.83 | −0.52 | 0.93 | −45.44 | +0.91 |
| Li⁺–PC | −53.93 | −53.47 | −0.46 | 1.08 | −53.05 | +0.88 |

- `mp2cbs-cv` alone lies within gate 2's band at all four minima, with half the band to spare. MP2/aTZ-cv sits at the
  edge of the band (DMC 0.88 of 0.91, EMC 0.91 of 0.93) and always on the same side, so it is not used.
- δCCSD(T) adds the last 1 %, so the fit target is `cbs-cv` at the three δ points.
- **Check of the interpolation:** one held-out δ point on the EC and the DMC curves (at +0.45 Å). Pass if the
  interpolated δ is within 0.1 kcal/mol. If it fails, δ is computed at every point (the cost is in §5).

### 3.3 Curves and points

- **Geometry:** the MP2/aug-cc-pVTZ complex minimum, solvent rigid. Li⁺ moves along the O→Li line. Interaction energies
  at fixed geometry, counterpoise-corrected. The force-field side is the same E_int: complex minus fragments at the same
  geometry, the Drude particles relaxed in each (cores fixed).
- **New minima first:** Li⁺–VC at MP2/aug-cc-pVTZ (`li_binding_qm.py`, Li on the carbonyl O). Li⁺–PF₆⁻ from three starts:
  Li⁺ on a face (tridentate), on an edge (bidentate) and on a vertex (monodentate). `cbs-cv` at each new minimum.
  - SI Fig. 5 gives 138.34 kcal/mol for Li⁺–PF₆⁻ at M06-2X/def2-TZVP. That is a comparison, not a target.
  - `ai1_ladder.py` checks that the frozen orbitals are those below −5 hartree. P 2p sits near that line in an anion;
    the check is run on PF₆⁻ in a smoke test first.
- **Points per curve (10),** offsets from the QM minimum r₀ (Li–O 1.75–1.76 Å; Li–F of the PF₆⁻ motif): −0.25, −0.15,
  −0.08, 0, +0.10, +0.25, +0.45, +0.75, +1.25, +2.00 Å. δCCSD(T) at −0.15, 0 and +1.25 Å.
  - Points with E_int above +10 kcal/mol are dropped (AI-2 §3). None are expected: the steepest point is 0.25 Å inside
    the minimum.
- **Curves fitted:** EC, EMC, DMC, PC, VC along Li–O(carbonyl); PF₆⁻ along Li–P for the lowest of the three motifs.

### 3.4 Fit

- **Objective:** Σ_i [(E_FF,i − E_QM,i)/b_i]², with b_i = max(0.5 kcal/mol, 0.02 |E_QM,i|), gate 2's band. The band
  weights the deep region by its own relative accuracy, and the tail by an absolute floor.
- **Method:** Levenberg–Marquardt in NumPy (AI-2 §3: no SciPy), the force field evaluated by OpenMM's Reference platform
  through `tools/ffcheck/li_binding_drude.py`. Start from R0's combined values. Uncertainties from the Jacobian, reported.
- **Two variants, decision fixed now:**
  - **S (shared):** one σ, ε for Li⁺–O(carbonyl), fitted to EC, EMC and DMC together; PC and VC held out.
  - **P (per solvent):** σ, ε for each solvent's carbonyl O type, fitted to its own curve.
  - R1 takes **S if it meets every band of §3.5 on all five solvents**, the held-out ones included. Otherwise P. Both are
    reported.
  - **What P costs.** M4-0 showed that the EC − EMC error comes with the RESP charges. P can absorb a charge error
    into the Li⁺–O LJ of one solvent. Its liquid consequence is then unknown, and this is stated with any R1 result
    that uses P.
- **Tests first** (`tools/abinitio/test_fit_li_pairs.py`): recovery of σ, ε from a synthetic curve made by the model
  itself (to 10⁻⁶ relative); the force-field E_int at a fixed geometry against M4-0's code path.

### 3.5 Bands of the fit (proposed, Q6)

| # | check | band |
|---|---|---|
| L1 | E_int at each fitted minimum against `cbs-cv` | max(0.5 kcal/mol, 2 %), gate 2's band |
| L2 | along each fitted curve | weighted RMS of (ΔE/b_i) ≤ 1; every point within 2 b_i |
| L3 | position of the force-field minimum along the scan | within ±0.03 Å of the QM minimum |
| L4 | differences at the minima: EC − DMC (`cbs-cv` −7.12), EC − EMC (−6.29), PC − EC (−1.28), VC − EC (new) | within 0.5 kcal/mol, gate 2's difference criterion |
| L5 | held out: Li⁺ moved 30° off the O=C axis at r₀, in plane (both sides) and out of plane; 3 points per carbonate at `mp2cbs-cv` + the δ of the radial curve | within 2 b_i |
| L6 | held out: the other two Li⁺–PF₆⁻ motifs at their `cbs-cv` minima | within 2 b_i |
| L7 | relaxed E_bind (with R1's bonded terms) against MP2/aTZ (EC −48.15, DMC −41.27, EMC −41.92, PC −49.86); Li⁺(S)₄ clusters against T6 (ωB97M-V/def2-TZVPD; since 2026-12-22 in `tools/qm/results/t6_clusters_wb97m-v_sp.json`, caveats in T6 "Stage 1b") | reported, no band: deformation and many-body effects |

If S and P both miss L1–L4, that is reported with the numbers (AI-2 §2.1). An exponential Li⁺ repulsion would be a new
pair form in the spec and is the author's decision.

*(2026-12-31, provisional: both miss, with the present q′. L5 and L6 are not evaluated.
[Result and options](../../studies/2026-12-31_r1-li-fit/README.md).)*

## 4. K_LJ by SI Eq. 14 from our descriptors

    K_LJ^ks = [1 + c₀ (r_CoM^ks)² (Q_k² A_s + Q_s² A_k)/(A_k A_s) + c₁ (μ_k² A_s + μ_s² A_k)/(A_k A_s)]⁻¹,   c₀ = 0.25, c₁ = 0.11

(r in Å, A in Å³, μ in D, as `docs/research/opls-pol/check.py` reproduces all eight printed values to 0.3 %.)

- **r_CoM enters only pairs with an ion.** For two neutral species the c₀ term is zero. So EC, EMC, DMC, PC and VC among
  themselves need only A and μ: 15 pairs, no MD.
- **Pairs that need r_CoM:** EC, EMC, DMC, PC, VC with PF₆⁻, and PF₆⁻–PF₆⁻. Li⁺ pairs have K = 1.
- **Sensitivity** (from the printed values): r_CoM + 0.1 Å changes K of a solvent–PF₆⁻ pair by −0.007 to −0.011
  (2 %). μ + 1 SD changes K of the neutral pairs by −0.015 to −0.024. A + 2 % changes K by at most +0.005.
- **PF₆⁻–PF₆⁻ is not in the paper.** Eq. 14 gives a small K for two charged species. Whether the paper applies it to
  ion–ion pairs is not stated. R0 faces the same question. Q5 asks the author once for both.

**Where r_CoM comes from** (the paper: first maximum of the CoM RDF of its fixed-charge runs):

| option | runs | covers | cost |
|---|---|---|---|
| (a) existing M1 trajectories (ζ = 0.75, package charges) | `2026-11-28_box-size-1M-nvt1x` (EC, EMC with PF₆⁻), `2026-12-03_gruber-vc-nvt-25C` and `-b` (EC, DMC, EMC, VC with PF₆⁻) | all but PC–PF₆⁻ | analysis only |
| (b) new short runs with R1's fixed-charge model (R1 q', no Drude, ions ±1: the analogue of the paper's OPLS-RESP) | 1 M LiPF₆ EC:EMC 3:7 (the C1 box); the Gruber mixture; 1 M LiPF₆ in PC. 2 ns NPT + 3 ns NVT each, ADR 0020 statics | all | about 1 GPU hour each, from S0's LJ timing (228 ns/day for 7036 atoms, LJ model) |

**Proposal:** (b) for R1, because it is the paper's procedure on R1's own charges, and (a) as the check. The difference,
times the sensitivity above, is reported as the uncertainty of K. (b) waits for the monomer charges (§5) and needs the
`qm-pol` source in its fixed-charge mode.

## 5. Cost and job list

**Measured timings** (16 threads, the workstation's CPU worker):

| what | EC | DMC | EMC | PC | source |
|---|---|---|---|---|---|
| `cbs-cv` aQZ step (CP) | 191 s | 226 s | 408 s | 373 s | `ai1_li.json` |
| `cbs-cv` aTZ step (CP) | 45 s | 52 s | 85 s | 80 s | same |
| `cbs-cv` CCSD(T)/aDZ step (CP) | 1355 s | 2213 s | 8514 s | 5367 s | same |
| → `mp2cbs-cv` per point | 236 s | 278 s | 493 s | 453 s | sum |
| MP2/aTZ Li⁺ complex optimization + E_bind | 953 s | 1443 s | 6442 s | 4273 s | `li_binding_mp2_aug-cc-pvtz.json` |
| M06-2X/def2-SVP optimizations + def2-TZVPD energies, Li⁺ complex | 367 s | 524 s | 896 s | 800 s | `t6_dimers_m06-2x.json` |

**Not measured:** M06-2X/aug-cc-pVTZ with six finite-field runs on a monomer, the B3LYP/def2-TZVP ESP grid, any
PF₆⁻ calculation. VC is taken at EC's cost (an upper bound: two fewer H). PF₆⁻ is taken at DMC's cost (similar active
space and basis). **The monomer estimates are uncertain by a factor of about 3**, hence benchmark B0.

| job | content | estimate (CPU h) | basis of the estimate |
|---|---|---|---|
| **B0** benchmark | EMC cis-cis: geometry, ESP, 1 + 6 finite-field SCF, MBIS, one probe SCF; each step timed | 0.5 | proposed, **not submitted** |
| R1-M1 | conformer minima (11) + Li⁺: geometry, ESP, RESP inputs, descriptors | 3.3 | about 15 min per EMC structure, scaled by size |
| R1-Li1 | new minima: Li⁺–VC, Li⁺–PF₆⁻ × 3 starts; `cbs-cv` at the 4 new minima | 4.0 | EC and DMC timings above |
| R1-Li2 | radial curves: 9 new `mp2cbs-cv` points × 6 curves; δCCSD(T) at 2 new points × 6 curves; 2 held-out δ points | 17.4 | 4.9 + 11.6 + 1.0 |
| R1-M2 | snapshots: 10 × 6 species, descriptors only | 9.2 | 6–15 min per structure |
| R1-M3 | probe α-P on the EC, EMC, DMC minima (about 57 probes) | 1.5 | 1–2 min per probe |
| R1-Li3 | held-out orientations: 15 points at `mp2cbs-cv` | 1.4 | above |
| **total** | | **about 37 CPU h (1.6 days)** | inside the "about a week" of polarizability.md §4 |

- **Fallback cost:** full `cbs-cv` at every curve point would be about 64 h for R1-Li2 instead of 17.
- **GPU:** the three r_CoM runs of §4 (b), about 3 GPU h, after R1-M1.
- **Fits:** minutes on the CPU (OpenMM Reference), outside the queue.

**Queue order** (CPU, lowest priority, behind the AI-1b jobs). On 2026-12-11 the queue is down, so nothing can be
submitted now. The new scripts named here (`pol_r1_monomer.py`, `li_scan.py`) do not exist yet; D6 writes them
test-first.

```sh
# 0. the benchmark (proposed, not submitted)
python3 tools/queue/ucmd_queue.py submit command --needs cpu --priority 0 --as pol-qm --title "R1 B0 benchmark" -- \
    bash tools/qm/run_psi4.sh tools/qm/pol_r1_monomer.py bench --species EMC --out tools/qm/results/r1_bench.json
# then, each --after the one before, --priority 0:
#   R1-M1   pol_r1_monomer.py minima    --species EC PC VC DMC EMC PF6 Li   --out tools/qm/results/r1_minima.json
#   R1-Li1  li_binding_qm.py (VC, PF6 starts), then ai1_ladder.py li --levels cbs-cv   (new minima)
#   R1-Li2  li_scan.py --levels mp2cbs-cv delta-ccsdt --out tools/qm/results/r1_li_scans.json
#   R1-M2   pol_r1_monomer.py snapshots --from tools/qm/r1_inputs/snapshots/ --out tools/qm/results/r1_snapshots.json
#   R1-M3   pol_r1_monomer.py probes    --species EC EMC DMC --out tools/qm/results/r1_probes.json
#   R1-Li3  li_scan.py --orientations --out tools/qm/results/r1_li_offaxis.json
```

Monomer jobs come first so that the reproduction gate (§6) is known early. Every job resumes from its JSON, as
`ai1_ladder.py` does.

## 6. Checks before R1 is used

**R1-a, reproduction of the paper's QM numbers** (rule 4 of publication.md; EC, EMC, DMC, and PF₆⁻ for α and A):

| quantity | compared with | band (proposed, Q6) |
|---|---|---|
| q' per atom (lowest conformer) | SI Table 7 | max \|Δq\| ≤ 0.05 e; RMS ≤ 0.03 e per molecule |
| q' as Li⁺ sees it | M4-0's gas-phase E_bind of the paper's fixed-charge model (EC −53.13, EMC −40.36, DMC −37.80 kcal/mol, our assembly) recomputed with our q' | within 1.5 kcal/mol |
| A (snapshot mean) | SI Table 9 | within 2 % |
| μ (snapshot mean) | SI Table 9 | within the paper's SD (EC 0.18, EMC 0.29, DMC 0.36 D) |
| lumped heavy-atom α | SI Table 9, H included at 0.134 Å³ each | each within 10 %, RMS within 5 % per molecule; carbonyl O above ether O, as printed |
| K_LJ of the 8 printed pairs, by Eq. 14 from our values | SI Table 10 | within 3 % (about the effect of 1 SD in μ) |

**If a reproduction band is missed:**
1. diagnose before deciding: `b3lyp` against `b3lyp5`, the geometry with and without D3 (if Q1), the MK point density,
   α-V against α-P;
2. if it stays missed, report the numbers. For that quantity the author chooses between R1's value (our QM, with the
   miss stated) and R0's printed value (still QM, the paper's). Either way no experimental number enters;
3. a reproduction miss is **not** a trigger for Q4's calibration. Q4 is about the measurable set, below.

**R1-b, Li⁺ curves:** §3.5, L1–L6 pass, or the miss is reported and the author decides.

**R1-c, Q-AI.1 audit:** a test reads `params.json` and fails if any number that R1 sets has a class other than
`qm-ours` or `qm-ours+md`. The second class is stated openly: r_CoM comes from MD with OPLS-AA LJ, which was fitted to
experiment. Its weight is small (§4). The inherited numbers (OPLS-AA bonded and LJ, Dang Li⁺ LJ for the non-overridden
pairs, CL&P PF₆⁻ if Q3 keeps it) and the form constants (K_D, Thole a, Tang–Toennies b and c, c₀ and c₁) are listed in
the report with their origin. The origin of c₀ and c₁ (Goloviznina et al.) has not been read; it is read and recorded
before R1 is used.

**After R1 runs (D7, not this design): a band of the measurable set is missed.** Then polarizability.md §4 and Q4
(recorded 2026-12-09) apply:
- a declared calibration may use **only neat-solvent ρ and ΔH_vap**, declared in the study README before the fit, on
  neat solvents (disjoint from the electrolyte that is predicted);
- **never** electrolyte κ, η or t₊; they stay tests;
- the uncalibrated R1 result is always reported next to the calibrated one (Q-AI.1).

## 7. Questions (answered 2026-12-19, polarizability.md §4)

- **Q1. D3 in the QM image.** Add conda-forge `simple-dftd3` (the `s-dftd3` program, LGPL-3.0; small, no system package)
  so that geometries use the paper's B3LYP-D3(BJ) exactly? *(Recommended: yes. Without it, geometries are B3LYP without
  D3; the reproduction test shows whether it matters.)*
- **Q2. Structures for A, μ, α:** means over 10 liquid snapshots per species (the paper's apparent procedure), with the
  conformer minima reported beside them? *(Recommended: yes.)*
- **Q3. PF₆⁻ charges:** our RESP (every number QM) or CL&P as in the paper? *(Recommended: our RESP, CL&P reported.
  Known weakness: the ESP determines the buried P poorly, so the restraint decides much of its charge.)*
- **Q4. Li⁺–F override:** amend AI-2's rule to "pairs with Li⁺, fitted only to QM", so that the Li⁺–PF₆⁻ fit of §3 can
  be used? Or keep Li⁺–F at R0 and use the curve as a test? *(Recommended: amend. It is fitted to QM like the others,
  and R0's Li⁺–F is untested.)*
- **Q5. r_CoM:** new short fixed-charge runs with R1 charges (option b, about 3 GPU h) or the existing M1 trajectories
  (a)? And PF₆⁻–PF₆⁻: K = 1, as for the Li⁺ pairs, or Eq. 14? *(Recommended: (b) with (a) as the check; PF₆⁻–PF₆⁻ is
  answered once for R0 and R1.)*
- **Q6. Bands:** the reproduction bands of §6 and the Li⁺ bands of §3.5, before any R1 number exists.
- **Q7. Li⁺ variants:** variant S first and P as the fallback, by the rule of §3.4? Other Li⁺ pairs (O ether, C, H, P)
  stay at Dang + geometric rule in R1, and their QM fit is left to R2? *(Recommended: yes to both.)*
- **Q8. Benchmark:** may B0 be written and, once the queue runs again, submitted at priority 0 before the rest is
  approved? *(Recommended: yes; it fixes the monomer estimates.)*

## 8. Not decided here

- No parameter is chosen, no band is fixed, no job is submitted.
- The `qm-pol` builder source, the parameter file format and the scripts named in §5 are D6's implementation, after this
  design is approved.
- The Li⁺–Drude damping (Tang–Toennies b, c) and the Thole a stay R0's. Fitting them to SAPT induction is R2 (AI-2 §2.1).
