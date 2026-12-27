# A10: Raman spectrum from QM polarizability derivatives (design note for ucmd-analysis#10; draft, 2026-12-05, Jo)

- **State:** **core accepted; assembly: review item 1 built, items 2 and 3 parked until D8**
  (author review, 2026-12-14, UnitcellMD#82; updated 2026-12-22). Accepted: the spectral core
  (`spectra`, `raman`) and test A10.1. The assembly (`raman_model.py`, §2–§5, §9) waits for D8
  of [polarizability.md](polarizability.md). No CPU for the QM derivatives before then: G2
  showed the force field's bands neither sit at the experimental positions nor shift on Li⁺
  binding. Where each review point stands:

  | # | Review point (2026-12-14) | State 2026-12-22 |
  |---|---|---|
  | 1 | fixed bound/free membership per block, with mixed molecules dropped as G2 did (the merged code switches a molecule's whole α in and out of the series per frame at every crossing of r_cut) | **built** in ucmd-analysis#19 (draft), as described in §5. Either D8 route gives per-molecule α series that are split into bound and free, so this point does not wait for D8 and costs no compute |
  | 2 | permutation and conformer handling (methyl rotation, EMC/DMC conformers) and the held-out M-lin check of [polarizability-property.md](polarizability-property.md) | **parked until D8**: needed only on the QM route |
  | 3 | one QM script for the model file (`tools/qm/polarizability.py` and `tools/qm/raman_alpha.py` both write it) | **parked until D8**: needed only on the QM route |

  Item 1 was built on 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`), the author's agent, for
  mines-of-morja/ucmd-analysis#10. That issue stays `blocked` on D8. Nothing else in the
  assembly changed.

  **Note, 2026-12-24** (Claude Opus 5.5, `claude-opus-5-5`, the author's agent, for
  ucmd-analysis#10; nothing decided): §13 gives evidence and a recommendation for each of the
  four open points of §5 ("Differences from G2") and the material for D8. Points 2–4 have
  optional code, one commit each, on ucmd-analysis branch `claude/10-raman-open-points`
  (defaults unchanged). The issue stays `blocked` on D8.

  **Note, 2026-12-27** (Claude Opus 5.5, `claude-opus-5-5`, the author's agent, for
  ucmd-analysis#10; nothing decided):
  - D1 of 2026-12-03 already chose the QM route under delegation, so D8 is the author's
    confirmation of it (§13.2).
  - G3's condition, which gates the QM CPU, is neither met nor scheduled (§14.2).
  - §14 also gives review item 2's evidence with a restated held-out criterion (proposed), and
    the A10.2 reference (ucmd-analysis `bcbad47`, opt-in).

  Originally: draft of 2026-12-05 for
  mines-of-morja/ucmd-analysis#10, labels `needs-design` and `blocked`. The named blockers are (a) the A9 spectra module (VDOS/IR, shared
  pipeline and data segment) and (b) Psi4 runs in the `tools/qm` Docker image at a QM level the
  author must confirm (§11, decision 1).
- **Deviation, stated openly:** Jo implemented the *spectral core* (2026-12-05) as a draft PR on
  ucmd-analysis branch `jo/10-raman-core`. That deviates from two CONTRIBUTING rules: `blocked`
  means "waits for something outside the task … Don't start it", and `needs-design` means
  "Implement only after the author approves it". The deviation is disclosed here; the author
  (Moritz Limbacher) must consent before anything merges. What exists and what this note still
  specifies is in §1. Nothing beyond the core merges before this design is approved.
- Items marked "mine" are my own derivations or estimates, not printed equations. Each has a test
  or a stated check in §8.

## 1. Scope and state

**Scope of this note:** how the system polarizability time series α(t) is built from a trajectory
(§2), the analysis-private model file written by `tools/qm` (§3), the Psi4 workflow that produces
it (§4), the bound/free assignment (§5), data (§6), intensity factors (§7), tests (§8), CLI (§9).
Not in scope: DID / local-field models, Drude polarization (route C of `raman.md`), engine or spec
changes, GUI work (A10 output is drawn by the existing table view, A8 §6).

**Implemented on `jo/10-raman-core` (fixed, this note builds on it):**

- `ucmd_analysis.spectra`: `autocorrelation(x, max_lag)` (unbiased, zero-padded FFT, sum over
  components), `taper(n, kind)` (one-sided Hann default),
  `cosine_spectrum(acf, dt_ps, *, window="hann", pad=4)` →
  (wavenumber_cm, S) with normalization (1/2π)∫S dω = C(0), `harmonic_correction(wavenumber_cm, T)`
  = βħω/(1−e^{−βħω}).
- `ucmd_analysis.raman`: `polarizability_parts(alpha)` → isotropic ᾱ = Tr α/3 and anisotropic
  β = α − ᾱ·1 for a series of shape (n_frames, 3, 3); `raman_spectrum(alpha, dt_ps,
  temperature_K, *, max_lag_ps, n_blocks=5, window="hann", pad=4)` → I_iso from ⟨δᾱ(0)δᾱ(t)⟩, I_VH from
  (1/10)⟨Tr β(0)β(t)⟩ (rotationally invariant, all five traceless components), I_VV = I_iso +
  (4/3) I_VH, plus a lab-frame consistency column from ⟨α_xy(0)α_xy(t)⟩ and the two other
  off-diagonal components; classical and harmonic-corrected columns; block mean ± SEM;
  `band(result, lo_cm, hi_cm)` → band areas and depolarization ratio ρ = I_VH/I_VV per block. The
  relations ⟨α_zz²⟩ = a² + 4γ²/45 and ⟨α_xz²⟩ = γ²/15 with γ² = (3/2) Tr β² are from D. A. Long,
  *The Raman Effect*, Wiley 2002, ch. 5 [eq. no. to be checked].
- Test A10.1 on synthetic α(t): implemented (§8).

**Not implemented (the content of this note):** the construction of α(t) from a trajectory, the
model file, the Psi4 workflow, the CLI.

## 2. System polarizability model

The system polarizability is molecule-additive, first order in the Cartesian displacements:

> α_sys(t) = Σ_mol R_m(t) [ α_m⁰ + Σ_i (∂α/∂x_i)_m · Δx_i(t) ] R_m(t)ᵀ          (1, D1 item 2)

with Δx_i(t) = x_i(t) − x_i^ref the displacement of atom i of molecule m from the QM reference
geometry, expressed in the molecule's Eckart frame, and R_m(t) the rotation that carries the
Eckart frame into the lab frame.

**Frame and rotation.** R_m(t) comes from a mass-weighted Kabsch superposition of the MD geometry
onto the reference geometry, per molecule per frame. The Eckart frame is the frame that minimizes
the mass-weighted RMSD between reference and displaced geometry, which makes the vibrational
displacement orthogonal to overall rotation; that this minimum-RMSD condition is equivalent to the
Eckart conditions is shown by Kudin & Dymarsky, J. Chem. Phys. 122, 224105 (2005) [to be
verified]. The same alignment is used on the Psi4 side when the finite differences are taken (§4),
so the derivative tensor and the displacements live in the same frame.

**First-order truncation.** α is linear in Δx; second derivatives ∂²α/∂x_i∂x_j are not computed
(their cost roughly squares the job count of §4). Justification: thermal vibration amplitudes are
small against bond lengths (~0.005–0.01 nm rms per atom at 300 K, mine). Large-amplitude motion
(methyl libration, EC ring puckering) enters only through the instantaneous geometry fed into the
linear model; the model does not know its own nonlinearity. This is risk 1 of §10.

**Neglected effects, stated explicitly:**

1. **Intermolecular dipole-induced-dipole (DID) and local-field contributions** to α: the system
   tensor is a plain sum of isolated-molecule tensors. This is a known limitation of
   molecule-additive Raman models [to be ledgered/verified — a citable DID reference is needed
   before this limitation is quantified]. DID is a possible later extension; it is not in scope
   (§11, decision 4).
2. **Interaction-induced (collision-induced) scattering:** not modelled.
3. **Li⁺ polarizability ignored:** the Li⁺ electronic polarizability is tiny against the molecular
   ones [to be ledgered/verified — cite a polarizability table]. Li⁺ enters the spectrum only
   through the geometry and dynamics of the molecules bound to it.
4. **Electronic response to the environment ignored:** ∂α/∂x are gas-phase derivatives. A
   Li⁺-bound carbonate keeps the free molecule's derivative tensor (consequence for A10.3, §8).

## 3. The model file (analysis-private, written by tools/qm)

Per molecule type, one file. This is analysis input, not a spec file (decision of 2026-12-04,
second set, item 3); it moves into `spec/` only when a second consumer exists.

**Format: NPZ** (NumPy zip archive) with an embedded JSON metadata string [mine; §11, decision 2].
Reasons: the derivative tensor is (3N, 3, 3) float64 — JSON would inflate it by about an order of
magnitude and introduce decimal round-trips; NPZ needs no new dependency (NumPy is already an
analysis dependency); the archive is hashable.

**Keys:**

| key | content |
|---|---|
| `format` / `format_version` | "ucmd-raman-model" / 1 |
| `molecule_type` | species name, must match the system package's molecule type |
| `elements` | (N,) element symbols in the molecule template's atom order |
| `xyz_ref_nm` | (N, 3) QM reference geometry, nm |
| `masses_amu` | (N,) masses used in the Eckart weighting |
| `alpha0_au` | (3, 3) static polarizability of the reference geometry |
| `dalpha_dx_au` | (3N, 3, 3), ∂α/∂x per Cartesian displacement |
| `units` | {"alpha": "a0^3", "dalpha_dx": "a0^2", "xyz": "nm"} |
| `qm_method`, `qm_basis`, `qm_code`, `qm_frozen_core` | e.g. "wb97x-d", "aug-cc-pvdz", "psi4 1.9.1", true |
| `fd_step_angstrom`, `fd_scheme` | e.g. 0.005, "central" |
| `sha256_inputs` | SHA-256 over the XYZ input, level, basis and step (provenance, invariant 9) |

**Units (§11, decision 3):** store exactly what Psi4 returns — α in a₀³, ∂α/∂x in a₀² — and
convert at the analysis boundary (invariant 3). Display columns use Å³ (= 10⁻³ nm³);
1 a₀³ = 0.14818471 Å³ from the CODATA 2018 bohr radius. The alternative (Å³ in the file) would
bake a rounded conversion into a provenance file; rejected [mine].

**Atom-order check.** `elements` must equal the molecule type's template atom order of the system
package (invariant 4). On any mismatch the analysis refuses to run, naming the molecule type and
the first differing position. No silent reordering.

## 4. Psi4 workflow in tools/qm

New script `tools/qm/raman_derivatives.py`, run inside the existing image `ucmd-psi4:1.9.1`
(Dockerfile unchanged: Psi4 1.9.1, libint 2.9, libxc 6; validation only, like `li_binding_qm.py`
and `cluster_dft.py` — no component imports it). Per molecule type (EC, EMC, PF₆⁻; VC, DMC and
LiPF₆ clusters as needed):

1. **Geometry:** optimize at ωB97X-D/aug-cc-pVDZ (frozen core, `scf_type df` as in
   `li_binding_qm.py`), with `no_reorient no_com` so the QM frame stays the input frame.
2. **Static polarizability:** for DFT, Psi4 obtains the static α from the linear-response
   (coupled-perturbed Kohn–Sham) equations, requested as a property of the wavefunction [exact
   Psi4 keyword to be checked against the Psi4 1.9.1 manual]. PF₆⁻ as an anion needs the diffuse
   functions of the aug- basis [mine — that is why D1's basis is aug-cc-pVDZ and not cc-pVDZ].
3. **Finite differences:** 6N property jobs, central differences, one Cartesian displacement ±h of
   one atom at a time; each displaced geometry is Eckart-aligned back onto the reference before
   the property call, so ∂α/∂x does not mix in overall rotation [mine — the alignment is the same
   mass-weighted Kabsch as §2]. Step h = 0.005 Å [to be decided, §11 decision 7]: small against
   thermal amplitudes, large against DFT noise; the check is a halving run on EC (0.0025 Å). A
   mode's activity is ∝ |∂α/∂Q|², so the A10.2 area tolerance of 10 % corresponds to about 5 % in
   the derivative; the tolerance is applied to ∂α/∂x itself, which must change by less than 5 %,
   else the step is revisited.
4. **Assembly:** write one model file of §3 per molecule type into a model directory.
5. **A10.2 support:** one harmonic frequency calculation per molecule at the same level, giving
   frequencies and harmonic Raman activities [exact keyword to be checked against the Psi4 1.9.1
   manual]. The activities recomputed from our own ∂α/∂x — S_k = 45 ᾱ′_k² + 7 γ′_k² per mode k
   (Long 2002, ch. 5 [eq. no. to be checked]) — must reproduce Psi4's printed activities; this
   checks the derivative tensor itself, in the gas phase, before any liquid run.

**Level:** ωB97X-D/aug-cc-pVDZ, with EC checked against aug-cc-pVTZ; if ∂α/∂x changes by 5 % or
more, TZ becomes the level (D1 item 3). Confirmation is §11, decision 1.

**Cost [mine]:** EC 10 atoms → 60 displacement jobs; EMC 15 atoms → 90; PF₆⁻ 7 atoms → 42; plus
one optimization and one frequency call each. A DFT single-point plus response job at aug-cc-pVDZ
on 4 threads is of order minutes, so of order 1–4 h CPU per molecule; the aug-cc-pVTZ check adds
roughly the same again for EC. All of it fits into queued CPU jobs; no GPU is needed.

## 5. Bound vs free assignment, and molecule-resolved spectra

**As built 2026-12-22** (ucmd-analysis#19; review item 1 of UnitcellMD#82, built by Claude Opus
5.5 (`claude-opus-5-5`), the author's agent). The author's review of 2026-12-14 replaced the
per-frame assignment and the "state at the time origin" rule of 2026-12-05 with G2's rule. The
text of 2026-12-05 is kept at the end of this section.

**Contact (per frame):** a carbonate molecule touches a Li⁺ in a frame if any of its carbonyl O
atoms lies within r_cut of a Li⁺ (minimum image, `association.contacts`, strict <). r_cut is the
first minimum of g_LiO(carbonyl), as on 2026-12-05. The helpers exist in ucmd-analysis:
`structure.rdf` for g(r), `structure.first_minimum(r, g)` for the cutoff (tested in
`tests/test_first_minimum.py`), and `System.atoms_where(molecule, "O", bonded=1)` picks the
carbonyl oxygens. The CLI flag is `--r-cut-nm auto|<nm>`; `auto` is cli.py's `_r_cut`: g(r) up
to 0.8 nm on the first 200 frames, pooled over the modelled carbonyl species. r_cut is computed
once per run and written into the output header.

**Membership (fixed per block).** The blocks are the spectrum's blocks,
`uncertainty.blocks(n_frames, n_blocks)`, as `raman_spectrum` cuts them: equal, consecutive, and
the remainder frames at the end are not used. In each block a molecule is

- **bound** if it touches a Li⁺ in every frame of the block;
- **free** if it touches a Li⁺ in no frame of the block;
- **mixed** otherwise. A mixed molecule is dropped from `<species>:bound` and `<species>:free`
  for that block.

This is G2's rule: [delegated-2026-12-08-gruber.md](../decisions/delegated-2026-12-08-gruber.md)
G2, and `studies/2026-12-08_gruber-vc-spectra/` README §3 and `analyze.py` (`classify`).
ucmd-analysis reads the trajectory block by block (`system_alpha_from_h5md`), so the membership
blocks are exactly the spectrum's blocks.

**Series.** For t in block k, α_bound(t) = Σ_{m bound in k} α_m(t), and the same for free. The
species series and `all` keep every molecule in every frame (eq. (1)). G2 had no total series, so
nothing there decides otherwise. In each block, species = bound + free + mixed. The split is
therefore no longer exact: the mixed molecules are missing from both halves.

**Bias made visible.** The counts of bound, free and mixed molecules per block are written to
`meta["membership"]`, to the CLI JSON (`membership`) and to the table header, e.g.
`# note: EC molecules per block (5 blocks of 5000 frames): bound …; free …; mixed (dropped) …`.
The mixed count is the number of molecules that exchange within the block. That is the count
§5 of 2026-12-05 asked for.

**Test:** `tests/test_raman_membership.py` uses three molecules with α(t) in closed form:
- one is bound all the time and one is free;
- the third crosses r_cut inside a block, returns exactly on a block boundary, and crosses again
  in the unused tail.

The test checks the counts, the series per block, chunked reading and the CLI output. All four
tests failed on the code before the change.

**Differences from G2, stated:**

1. The contact is checked in every frame, as G2's README §3 states. G2's `analyze.py` checked
   every 0.1 ps (`--check-every-ps`). The check here is stricter: an excursion shorter than
   0.1 ps makes the molecule mixed. Proposed, for the author's approval.
2. There is one r_cut for all carbonyl species, from the pooled g(r). G2 used one cutoff per
   species, the first minimum searched only up to 0.45 nm (G4). Not changed; open for the
   author.
3. G2 split PF₆⁻ by the Li–P contact pair. The Raman assembly splits only carbonyl species. Not
   changed; open for the author.
4. G2 averaged its VDOS per molecule of a class. The Raman series are sums over the members, so
   band areas scale with the counts, which is what the A10.3 area comparison uses. A block with
   no member gives a zero spectrum to the block mean. G2 left such windows out. Not changed;
   open for the author.

*2026-12-24:* evidence and a recommendation for each of the four points in §13.1.

**Molecule-resolved spectra.** α_sys(t) = Σ_species α_species(t) holds without approximation.
Species self terms and the bound and free partial spectra are the spectra of these partial
series, computed by the same `raman_spectrum` call.

**Text of 2026-12-05, kept on record** (the assignment and the window rule are replaced by the
above):

> **Assignment (per frame):** a carbonate molecule is **bound** if any of its carbonyl O atoms lies
> within r_cut of a Li⁺, with r_cut the first minimum of g_LiO(carbonyl). The helpers exist in
> ucmd-analysis: `structure.rdf` for g(r), `structure.first_minimum(r, g)` for the cutoff (tested in
> `tests/test_first_minimum.py`), and `System.atoms_where(molecule, "O", bonded=1)` picks the
> carbonyl oxygens; the CLI flag follows the existing convention `--r-cut-nm auto|<nm>` of cli.py,
> with the same helper and meaning as `_r_cut` (`auto` = the first minimum of g(r)). r_cut is
> computed once per run and written into the output header.
>
> **Molecule-resolved spectra.** The sum in (1) splits without approximation: α_sys(t) = Σ_species
> α_species(t), and per species α_state(t) = Σ_{mol ∈ state} α_mol(t). Species self terms and
> state-resolved partial spectra are the spectra of these partial series, computed by the same
> `raman_spectrum` call.
>
> **State changes during a window.** The state of a molecule is taken at the time origin of each
> block/window. Bias [mine]: a molecule that exchanges within the window counts fully as its initial
> state; with residence times of tens of ps and ~10 ps windows this affects a minority of windows.
> The number of exchanging molecules per window is read off the same trajectory and reported in the
> output header, so the bias is visible, not hidden.

## 6. Data

- **Segment:** the 50 ps segment of the 2026-12-04 decision (second set, item 4), positions every
  2 fs (25 001 frames), from an equilibrated frame, NVE or weakly coupled NVT (A8 §4). Velocities
  are **not needed** for Raman — α is a function of positions only. The same segment serves A9,
  which needs velocities, so the run stores both; the Raman analysis reads only positions.
- **Chunked reading:** `read_h5md(start, stop)` per block. RAM [mine]: 12.9 k atoms × 5 000 frames
  × 3 × 8 B ≈ 1.6 GB per block, well inside the workstation's 31 GB.
- **Max lag:** the core refuses a max lag ≥ block length; the default max lag is half the block
  length, 5 ps for the 10 ps blocks (5 blocks over the 50 ps segment).
- **Constraints:** with constrained X–H bonds the C–H stretch bands (2800–3100 cm⁻¹) do not exist
  and that window is unusable. The 600–1100 and 1700–1850 cm⁻¹ windows stay usable: they are
  heavy-atom ring/skeleton and C=O modes, and a constrained stiff C–H bond shifts them only weakly
  [mine — the coupling through the mass matrix is small for modes with little H motion]. A10.2's
  second run (production timestep, §8) uses the same constraints as the production segment, so the
  test sees the same dynamics.
  Preferred and assumed below: flexible X–H at 1 fs (ADR 0020), so all three D1 windows exist.

## 7. Intensity factors

- **Classical headline, corrected column beside it** (decision of 2026-12-04, second set, item 2):
  I_cl(ω) is the cosine transform of the polarizability ACF with the spectra module's
  normalization; I_harm(ω) = I_cl(ω) · βħω/(1−e^{−βħω}) from `spectra.harmonic_correction`. Both
  columns are written; headline numbers are the classical ones.
- **Experimental Stokes factor** (ω_L − ω)⁴/ω at the laser frequency ω_L — the ω⁴ scattering law
  with the Stokes frequency factor (Long 2002 [eq. no. to be checked]): **not applied inside the
  module by default** [mine]. Within a narrow window (600–1100 cm⁻¹) it changes relative band
  areas by only a few per cent, and applying it would fix a laser wavelength in a file that should
  stay laser-free. Offered as an optional column and CLI option (`--stokes-laser-nm 532`) for
  direct comparison with a given experiment (§11, decision 6).

## 8. Tests

| ID | Test | Pass |
|---|---|---|
| A10.1 | One harmonic mode with known ∂α/∂Q, synthetic α(t) (**done** on the core branch) | I_iso, I_VH and the depolarization ratio ρ = 3γ′²/(45ᾱ′² + 4γ′²) (Long 2002 [eq. no. to be checked]) within 2 % of analytic |
| A10.2 | Pipeline validation, isolated EC and PF₆⁻ (below) | 0.25 fs run: bands match Hessian modes ±2 cm⁻¹, areas ±10 %; production-Δt run: bands above 1500 cm⁻¹ match the Verlet-shifted Hessian modes |
| A10.3 | Liquid EC:EMC 1 M (below) | bound/free ring-band areas with errors, against the D1 sources |

**A10.2, exact construction.** An isolated molecule (EC, PF₆⁻) in the build's own force field, in
a large box, low-amplitude MD at low T, run through the full pipeline: Kabsch → model file →
`raman_spectrum`. Reference: normal modes of the *same* force field from the OpenMM Hessian oracle
(`tools/oracle`), with the *same* dalpha model file contracted onto the mass-weighted
eigenvectors: S_k = 45 ᾱ′_k² + 7 γ′_k² (Long 2002 [eq. no. to be checked]). This tests orientation
handling, the FT, windowing and the model file — independent of QM quality and of OPLS-vs-DFT
frequency differences (A8 §5.3).

**Integrator frequency shift [mine].** Velocity Verlet shifts an oscillation of frequency ω to
ω̃ = (2/Δt)·arcsin(ωΔt/2) (standard harmonic-oscillator result [eq. no. to be checked]), i.e.
ω̃/ω − 1 ≈ (ωΔt)²/24: at Δt = 1 fs that is about +7 cm⁻¹ at 1700 cm⁻¹ and about +70 cm⁻¹ for the
C–H/O–H bands near 3000–3600 cm⁻¹. The ±2 cm⁻¹ criterion can therefore hold at the production
timestep only for the ≤ 1100 cm⁻¹ ring and PF₆⁻ modes. A10.2 hence runs twice: (a) integrated at
0.25 fs and stored every 2 fs, for the ±2 cm⁻¹ position and ±10 % area check on all bands;
(b) with the production timestep and constraints, where the bands above 1500 cm⁻¹ are compared
with the Verlet-shifted Hessian frequencies. Note [mine]: at 0.25 fs the residual shift is still
≈ +2.5 cm⁻¹ at 3000 cm⁻¹ and ≈ +4 cm⁻¹ at 3600 cm⁻¹, so the ±2 cm⁻¹ check is marginal at the top
end; the fallback is a 0.125 fs run. The Psi4 harmonic activities of §4 item 5 then check the QM
derivative tensor itself, in the gas phase.

**A10.3, liquid.** The EC:EMC 1 M segment of §6. Bound/free ring-band areas with block errors
against the D1 sources: EC ring 893/715 cm⁻¹ free, 904/730 bound; EMC 928/937 → 946 cm⁻¹; PF₆⁻ ν₁
≈ 741 cm⁻¹ (`docs/research/li-shell-experiments.md`; `raman_morita1998_ec_dmc`,
`raman_uchida2021_ec_dmc`, positions `raman_phelan2025_bands_ec_emc`). The claim is relative areas
and bound/free fractions, not band positions (D1 item 4). Stated caveat: bound molecules keep
gas-phase derivatives (§2), so a bound/free activity difference in our spectrum comes only from
geometry and dynamics, not from an electronic response to Li⁺ — the same assumption the literature
deconvolutions make when they apply a calculated activity ratio.

**Route A cross-check (bond polarizabilities):** only with cited parameters per bond type from the
literature [to be ledgered/verified — no bond-polarizability set is in the ledger today]. If no
citable set is found, the cross-check is dropped rather than run with invented numbers (CLAUDE.md:
never invent a parameter).

## 9. CLI and output

```
ucmd-analyze raman TRAJ.h5 --model DIR [--species EC,EMC,PF6] [--states]
    [--temperature-K 298.15] [--max-lag-ps 5] [--blocks 5] [--window hann]
    [--r-cut-nm auto|<nm>] [--stokes-laser-nm off|532]
```

- `--model`: a directory with one model file of §3 per molecule type. Files are matched to system
  species by `molecule_type`. A requested species without a model file is an error; nothing is
  silently skipped.
- `--max-lag-ps` defaults to 5, half the 10 ps block length (the core refuses a max lag ≥ block
  length, §6).
- Output: one ucmd-table `raman.tsv`, long format (drawable by the GUI's existing table view, A8
  §6 — no GUI change for A10). The table format accepts exactly one `group` role
  (`table_file.py`), so species and state are folded into a single column `series` (values like
  `all`, `EC`, `EC:bound`, `EC:free`, `PF6`). Columns: `wavenumber_cm`, `series`, `i_iso`, `i_vv`,
  `i_vh`, `i_vh_offdiag` (the lab-frame off-diagonal consistency column, code key
  `I_VH_offdiag`), each intensity as `_classical` and `_harmonic`, each with `_sem`, plus
  `n_blocks`. Header lines: `# plot: x=wavenumber_cm y=i_vv_classical group=series`, then r_cut
  and how it was found, T, window, blocks, max lag, model-file names and SHA-256, segment
  provenance. Example (schematic values; every row has as many cells as columns):

  ```
  # ucmd-table 1
  # title: Raman spectrum, EC:EMC 1 M LiPF6, 298.15 K
  # plot: x=wavenumber_cm y=i_vv_classical group=series
  wavenumber_cm	series	i_iso_classical	i_iso_classical_sem	i_iso_harmonic	i_iso_harmonic_sem	i_vv_classical	i_vv_classical_sem	i_vv_harmonic	i_vv_harmonic_sem	i_vh_classical	i_vh_classical_sem	i_vh_harmonic	i_vh_harmonic_sem	i_vh_offdiag_classical	i_vh_offdiag_classical_sem	i_vh_offdiag_harmonic	i_vh_offdiag_harmonic_sem	n_blocks
  893.0	EC:free	1.0e-3	5e-5	1.1e-3	5e-5	1.1e-3	6e-5	1.2e-3	6e-5	7.5e-5	6e-6	8.2e-5	7e-6	7.4e-5	8e-6	8.1e-5	9e-6	5
  904.0	EC:bound	3.0e-4	2e-5	3.3e-4	2e-5	3.3e-4	3e-5	3.6e-4	3e-5	2.5e-5	3e-6	2.7e-5	3e-6	2.4e-5	4e-6	2.6e-5	4e-6	5
  ```

## 10. Risks

| # | Risk | Handling |
|---|---|---|
| 1 | First-order α model fails for large-amplitude motion (methyl libration, ring puckering) | state the truncation; A10.2 at small amplitude isolates the pipeline from this |
| 2 | Band positions are the force field's, not DFT | no claim on positions (D1 item 4); VDOS (A9) assigns bands |
| 3 | Bound/free activity ratio assumed equal to gas-phase | stated caveat in A10.3; the literature deconvolutions make the same assumption |
| 4 | Exchange within a window biases state-resolved spectra | exchange count per window in the header (§5) |
| 5 | DID / local-field neglect biases I_iso and absolute intensities | out of scope, stated; headline is relative areas |
| 6 | Psi4 static-α keyword for DFT uncertain | checked against the 1.9.1 manual before the first run; A10.2 item 5 catches a wrong α |
| 7 | Kabsch on near-symmetric groups (PF₆⁻, methyls) flips between equivalent orientations frame to frame | δα is unchanged under a symmetry operation only if ∂α/∂x is symmetrized; symmetrize the reference assignment once and reuse it per molecule [mine; unit test: permuted equivalent atoms give the same spectrum] |
| 8 | PF₆⁻ basis sensitivity (anion, diffuse functions) | aug- basis mandatory; TZ check on EC covers the trend only partially — flagged |
| 9 | Thermostat on the segment broadens bands | NVE or weak NVT per A8 §4; the run README fixes it before the run |
| 10 | Finite-difference step bias | EC halving check (§4 item 3) |

## 11. Decisions asked of the author

1. **QM level:** confirm or overrule D1's level. Delegated-2026-12-03 D1 already chose
   ωB97X-D/aug-cc-pVDZ under delegation, with EC checked at aug-cc-pVTZ and the < 5 % rule (D1
   item 3); it stands unless the author overrules it — this is not an open choice. Recommended
   default: confirm.
2. **Model-file format:** NPZ with embedded JSON metadata (§3). Recommended default: NPZ.
3. **Model-file units:** atomic units as returned by Psi4, converted at the analysis boundary (§3).
   Recommended default: a.u.
4. **DID / local-field / interaction-induced scattering out of scope** (§2). Recommended default:
   out of scope; listed as a later extension.
5. **Frame:** mass-weighted Kabsch / Eckart per molecule per frame (§2). Recommended default: yes.
6. **Bound/free cutoff rule:** first minimum of g_LiO(carbonyl) via `structure.first_minimum`,
   `"auto"` (§5). Recommended default: auto, recorded in the header.
7. **Finite-difference step** h = 0.005 Å with the EC halving check (§4). Recommended default:
   0.005 Å.
8. **Stokes factor off by default**, optional column (§7). Recommended default: off.
9. **Li⁺ polarizability ignored** (§2). Recommended default: ignored.
10. **May the core PR merge before A9?** Branch `jo/10-raman-core` (spectra helpers, raman module,
    A10.1) was implemented ahead of the A9 pipeline by Jo, as a disclosed deviation from the
    `blocked` and `needs-design` rules (state header); it merges only with the author's consent.
    Recommended default: yes — it is independent, A9 will reuse the same `spectra` helpers, and
    merging avoids a long-lived branch; the public `ucmd-analyze raman` entry point lands only
    with this design's approval.

## 12. Sources

D. A. Long, *The Raman Effect*, Wiley 2002, ch. 5 — isotropic/anisotropic invariants, activities,
depolarization ratio [eq. nos. to be checked]; Kudin & Dymarsky, J. Chem. Phys. 122, 224105 (2005)
— Eckart frame as minimum mass-weighted RMSD [to be verified]; `docs/design/raman.md`;
`docs/design/A8-spectra-and-stefan-maxwell.md` §5; `docs/decisions/delegated-2026-12-03.md` D1;
`docs/decisions/delegated-2026-12-04.md` second set; `docs/research/li-shell-experiments.md`.
Open references to find before the corresponding claims are quantified: a DID-model reference, a
Li⁺ polarizability table, a bond-polarizability parameter set (§8, route A) [all to be
ledgered/verified].

## 13. For the author's decision (2026-12-24): the open points of §5, and D8

Prepared by Claude Opus 5.5 (`claude-opus-5-5`), the author's agent, for ucmd-analysis#10. No
run was started, no parameter chosen, no default changed, with one exception: `raman.band`
leaves blocks without a member out of the depolarization ratio ρ, where it used to return NaN
(point 4). Code: ucmd-analysis branch
`claude/10-raman-open-points`, one commit per point, so each can be taken or dropped (point 3
builds on point 2). Scripts: [A10/check_interval.py](A10/check_interval.py) (point 1),
[A10/alpha_snapshots.py](A10/alpha_snapshots.py) (D8; `--self-test` checks the Thole tensor
against a numerical Hessian, additivity, the two-dipole limit and rotation). Both read only
files in git and run in seconds with `ucmd-analysis/.venv/bin/python`.

### 13.1 The four open points of §5

| # | point | consequence (evidence) | built | recommendation |
|---|---|---|---|---|
| 1 | contact checked every frame, G2's script every 0.1 ps | from almost nothing up to 0.7 of the bound class in the scanned range, depending on how often a carbonyl O crosses r_cut for less than 0.1 ps; nobody has measured that | nothing | keep every frame; a tolerance, if wanted, by the existing t* rule |
| 2 | one pooled r_cut, G2 one per species | the minority species gets the majority's minimum; its counts carry the whole sensitivity | `r_cut_nm` per species, optional | per species for A10.3, values given explicitly |
| 3 | PF₆⁻ not split by the Li–P contact | the contact-pair share of ν₁ cannot be separated | `split_sites`, optional | use it in A10.3 with G2's contact definition |
| 4 | a block with no member gives a zero spectrum | correct for the totals; a real defect in the per-block ratio ρ (NaN) | fix | accept |

**Point 1.** An excursion of d frames with a random start is missed by checks every 50 frames
(0.1 ps at 2 fs) with probability 1 − d/50; one longer than 0.1 ps is always seen. For
excursions that arrive as a Poisson process (λ per 10 ps block, mean duration τ), the share of
molecules that the per-frame rule drops as mixed while G2's rule keeps them bound is
e^{−λp} − e^{−λ}, p = (τ/0.1 ps)(1 − e^{−0.1 ps/τ}) [mine]. Synthetic check
(`A10/check_interval.py`, with `raman_model.block_membership`; the Monte Carlo, 4000
molecules per cell, agrees with the formula within 0.011). Share of molecules reclassified,
from the formula:

| τ | λ = 0.1 | 0.5 | 1 | 3 |
|---|---|---|---|---|
| 10 fs | 0.09 | 0.34 | 0.54 | 0.69 |
| 20 fs | 0.08 | 0.30 | 0.45 | 0.50 |
| 100 fs | 0.03 | 0.12 | 0.16 | 0.10 |

- λ and τ are not measured: the residence studies stored a frame every 2 ps
  (`studies/2026-11-20_li-preference-m1`). The real difference is one look at G2's segment,
  which has 2 fs frames (a few minutes of CPU):

  ```python
  from ucmd_analysis.association import contacts
  from ucmd_analysis.io import read_h5md
  from ucmd_analysis.raman_model import block_membership
  t = read_h5md(TRAJ, start=5000, stop=10000)  # one 10 ps window after G2's 10 ps skip
  s = t.system
  li, o = s.atoms_where("Li", "Li"), s.atoms_where("EC", "O", bonded=1)  # one per EC
  touch = contacts(t.positions_nm, t.boxes_nm, li, o, R_CUT_EC).any(axis=1)  # (frames, EC)
  every, g2 = block_membership(touch), block_membership(touch[::50])
  print({k: [(every == v).sum(), (g2 == v).sum()] for k, v in (("bound", 1), ("free", 0))})
  ```

- The 0.1-ps rule also depends on where the check grid starts: shifting it by one frame
  changes a molecule's class. The per-frame rule does not, and it is what G2's README §3 fixed
  before the run.
- **Recommendation:** keep every frame. If excursions shorter than some t* should not break
  membership, fill gaps up to t* with the rule that `association.residence` already uses
  (Impey, Madden & McDonald, J. Phys. Chem. 87, 5071 (1983)) rather than sub-sampling: it is
  deterministic and independent of the grid. t* is the author's choice; G2's 0.1 ps is the
  obvious candidate.

**Point 2.** The pooled g(Li–O) is dominated by the species with the most contacts. In the
EC:EMC 1 M box (M1, GPU; `docs/research/report/report.md`, "Averaged over 1.5–3 ns"):

- the first minima are 0.36 nm for EC and 0.34 nm for EMC, and EMC carries 3.71 of the 4.18
  carbonyl contacts per Li⁺, so a pooled minimum sits near EMC's;
- EC's contacts per Li⁺ change by 17 % between 0.29 and 0.36 nm (0.39 → 0.47), EMC's by 0.5 %
  (3.69 → 3.71). The minority species carries the whole sensitivity, and it is EC whose ring
  bands A10.3 compares;
- the same report warns that EC's own minimum at 0.36 nm (a slow tail) also counts carbonyl O
  at 0.3–0.36 nm that are not bound. Per species is not automatically better for EC.

Built (ucmd-analysis `8eb8277`): `system_alpha(..., r_cut_nm={"EC": …, "EMC": …})` and CLI
`--r-cut-nm SPECIES=auto|NM` once per carbonyl species. Per-species `auto` is the first minimum
of that species' own g(r), without G4's 0.45 nm search limit; to reproduce G2, pass G2's
numbers. Mixing a single value with per-species values, or leaving a species out, is refused.
With one value the result is bit-identical to today. **Recommendation:** per-species cutoffs for
A10.3, given as numbers and written into the header, with EC's bound/free areas also reported at
the pooled cutoff as a sensitivity row.

**Point 3.** Without the split, PF₆⁻ enters only as one total, and the contact-ion-pair share
behind ν₁, which the literature reads ion pairing from (decision D1 of 2026-12-03), cannot be
separated. G2 counted 5–12 paired and about 65 free PF₆⁻ per window. Built (ucmd-analysis
`cf697e3`): `split_sites={"PF6": ("P", None)}`; CLI `--split-site PF6:P --r-cut-nm PF6=NM`.
`auto` is refused for such a site, because the first minimum after the highest peak of g(Li–P)
is the solvent-separated one (G4). **Recommendation:** use it in A10.3 with the contact-pair
cutoff of the pairing analysis (G2: 0.4675 nm in its segment), as an explicit number.

**Point 4.** From the code, `<species>:bound` and `<species>:free` are totals over the members
of a block. A block without a member is the total of no molecule, α ≡ 0, and zero is the
correct total: one molecule present in 3 of 4 blocks gives 3/4 of its band area (tested
analytically). Leaving the block out would raise the mean total by n_blocks/n_nonempty. G2
averaged per molecule, for which an empty window is 0/0 and has to be left out, so the two rules
agree once the quantity is named. The real defect was `raman.band`'s depolarization ratio, a
ratio per block: an empty block gave 0/0 and turned ρ into NaN with only a numpy warning. Built
(ucmd-analysis `4c85890`):

- `raman_spectrum` lists blocks whose α is zero in every frame;
- `band` leaves them out of ρ and says which blocks entered;
- a series with no member at all keeps its zero areas and gets ρ = NaN with `n_blocks` = 0
  (changed 2026-12-27 after review: it raised a ValueError, which dropped the valid zero areas
  and would stop a loop over all series, e.g. at VC:bound);
- the table header names every empty class block.

In G2's segment only VC:bound (0–2 molecules per window) had empty windows. EC (45–61 bound),
DMC (≈ 177), EMC (≈ 119) and PF₆⁻ (5–12 paired) had none. **Recommendation:** accept.

### 13.2 D8: α from the Drude model or from QM

**D8 is not a new choice** (added 2026-12-27 after review):

- D1 of [delegated-2026-12-03.md](../decisions/delegated-2026-12-03.md) already chose the route
  under the author's delegation. Item 2 takes route B, per-molecule QM α and ∂α/∂x (Psi4,
  `tools/qm`) in the Eckart frame, and says "Drude (route C) is not needed for this". Item 3
  takes the level, ωB97X-D/aug-cc-pVDZ with the EC aug-cc-pVTZ check.
- The approved plan [polarizability.md](polarizability.md) (Part B, 2026-12-09) reopened the
  source of α as gate D8 when the polarizable model came. The author's review of 2026-12-14
  parked the assembly until D8.
- So D8 asks one thing: should the Drude α overrule D1? The evidence below says no. What D8
  needs from the author is a confirmation that D1 stands, or an overrule.
- The QM CPU stays behind the author's own rule of 2026-12-14 ("no CPU should go to the QM
  derivatives" before a force field whose bands sit right and shift on Li⁺ binding), that is,
  behind G3's condition. D8 does not lift that rule.

**What each route needs, and what exists today:**

| | Drude route: α of the polarizable model | QM route: M-lin of §2–§4 |
|---|---|---|
| α(t) | the linear response of the spec §5.4 energy at fixed cores: Thole point dipoles, α_mol per molecule, or α_sys with the intermolecular Thole terms and a periodic dipole sum | α₀ + ∂α/∂x per molecule type, rotated per frame (§2 eq. (1)) |
| parameters in the project | R0: OPLS&Pol atomic α and Thole a = 2.6, transcribed (`docs/research/opls-pol/parameters.json`). R1: `r1_params.json` not yet written (POL-D6 still needs the r_CoM run, the Li⁺ override fit and the author's review) | no ∂α/∂x anywhere. QM α₀ at the minima and the full α tensor at 10 liquid snapshots per species exist at M06-2X/aug-cc-pVTZ (POL-R1, `tools/qm/results/r1_*`) |
| code | none: no module evaluates the Drude response, and trajectories hold cores only (spec §5.4) | three α routines in `tools/qm`: `polarizability.py` (finite field, host-tested), `raman_alpha.py` (CPKS, smoke test only, G3), `pol_r1_monomer.finite_field_alpha` (F = ±0.001 a.u., ran in production; its finite field was checked against CPKS for B3LYP5 in the VC `--checks`). Reader and assembly in ucmd-analysis `raman_model` |
| Psi4 runs | none for α. A10.2's physics check (§4 item 5) still needs one harmonic Raman job per molecule | per species 6N displaced α (EC 60, EMC 90, PF₆⁻ 42; DMC 72 and VC 48 for the Gruber mix), one optimization, one harmonic Raman job; the EC basis check (D1 item 3) and the step halving (§4 item 3) |
| QM level to confirm | — | D1: ωB97X-D/aug-cc-pVDZ, EC checked at aug-cc-pVTZ (§11 decision 1). Alternative: M06-2X/aug-cc-pVTZ, the level of POL-R1's α (#76) |
| compute | analysis only. α_mol is an 18×18 solve per EC and frame; α_sys needs an Ewald dipole sum (not estimated) | from POL-R1's wall times (one α = 7 finite-field SCFs + MBIS, 12 threads: EC 933 s, EMC 1874 s, PF₆⁻ 368 s): at M06-2X/aTZ, EC + EMC + PF₆⁻ ≈ 67 h, plus the EC step halving ≈ 16 h. At D1's aDZ, scaling by (basis functions)³ (EC 174 against 368, EMC 233 against 506, PF₆⁻ 165 against 326) [mine]: ≈ 7 h, plus the EC aTZ check ≈ 16 h and the halving ≈ 2 h. That is about 1 CPU day (D1) if EC passes D1's 5 % basis check; if it does not, TZ becomes the level for every molecule and EMC and PF₆⁻ at aug-cc-pVTZ add about 51 h (90 × 1874 s + 42 × 368 s), about 3 CPU days in all. 3.5 CPU days at the POL-R1 level. All of these times are M06-2X wall times; ωB97X-D, a range-separated hybrid, is probably slower per SCF [not measured], so the numbers are lower bounds, and P0 of polarizability-property.md §5 measures the real time per geometry in minutes. The CPU queue is free from about 12-25 apart from the LRZ and R1 jobs (STATUS) |
| trajectory | α as a property runs on any trajectory, but D8's premise is α from the model that ran: no polarizable trajectory exists yet (C0 is queued into January, C1 has not run) | any segment with 2 fs positions. G2's (Gruber mix, M1) exists locally; no EC:EMC 1 M segment exists |
| intermolecular α | included through the Thole coupling within 1.2 nm, if α_sys is built | not included (§2, neglected effect 1) |

**Evidence measured today, from QM data in git** (`A10/alpha_snapshots.py`):

1. **The Drude α does not follow the QM α across liquid geometries.** R0's Drude α_mol against
   the QM α at the same 10 snapshots per species, both rotated into the frame of the minimum:

   | species | ᾱ QM / Drude (Å³) | rms δα QM / Drude (Å³) | corr. of δα (6 components) | corr. of δᾱ | dᾱ/dΣr_heavy QM / Drude (Å², ± SE of the fit) |
   |---|---|---|---|---|---|
   | EC | 6.58 / 6.53 | 0.097 / 0.087 | 0.05 | 0.14 | 0.86 ± 0.42 / 0.02 ± 0.12 |
   | DMC | 7.48 / 8.14 | 0.127 / 0.138 | 0.07 | 0.05 | 1.53 ± 0.35 / −0.12 ± 0.23 |
   | PF₆⁻ | 4.71 / 4.95 | 0.050 / 0.041 | −0.19 | −1.00 | 0.94 ± 0.01 / −0.11 ± < 0.01 |

   - **Uncertainty** (added 2026-12-27 after review): the correlations of EC and DMC rest on
     10 snapshots, and their 95 % intervals run from about −0.6 to 0.7 (Fisher z), so on their
     own they show nothing. The argument rests on PF₆⁻ (correlation −1.00, a slope of the wrong
     sign) and on the slopes: DMC's QM and Drude slopes differ by about 4 combined SE, EC's by
     about 2 (suggestive only).
   - The Drude α fluctuates by a similar amount; whether it follows QM's fluctuation is
     resolved only for PF₆⁻, where it does not.
   - QM's isotropic α grows with the bond lengths (correlation with the summed heavy-atom bond
     length 0.59, 0.84, 1.00); the Drude ᾱ does not (0.06, −0.19, −1.00). For PF₆⁻ the slope is
     +5.6 Å² per Å of P–F in QM and −0.7 Å² in the Drude model.
   - The Raman intensity of a totally symmetric stretch scales with (∂ᾱ/∂Q)², so PF₆⁻ ν₁
     would get about (0.11/0.94)² ≈ 1.4 % of the QM intensity, from a derivative of the wrong
     sign. For DMC the summed bond length, a breathing-like coordinate, shows the same pattern
     beyond its error, for EC within about 2 SE; so their ring and O–CH₃ stretches should fare
     no better [mine], with EC the less certain case. These are the bands of A10.3.
   - Reason [mine]: the atomic α are constants in this form; α_mol depends on geometry only
     through the Thole coupling T_ij(r), which moves α∥ and α⊥ in opposite directions and
     leaves ᾱ nearly unchanged. QM's ᾱ grows because a stretched bond's electrons are more
     polarizable, a term the model lacks. R1 changes the numbers, not the form, so the
     conclusion should carry over (checkable with the script once `r1_params.json` exists).
   - Limits: 10 snapshots per species; R0 only; point-dipole limit (the second-order term of a
     Drude charge in the permanent field's gradient is neglected); EMC not checked (its R0
     labels for the two ester O and the three C do not follow from the bond graph).
2. **Review item 2's criterion cannot discriminate as written.** The rigid α₀ of the minimum
   already lies within 2.5 % (EC), 3.2 % (DMC), 2.6 % (VC) and 3.6 % (PF₆⁻) relative RMS of the
   QM α at the liquid snapshots (EMC 6.9 %, from conformers other than the lowest). The proposed
   held-out criterion "relative RMS error of α_mol ≤ 5 %" (polarizability-property.md §3) is
   therefore passed by ∂α/∂x = 0, a model without any vibrational band. When item 2 is
   un-parked, the criterion should be on the fluctuation, e.g. RMS(α_QM − α_M-lin) relative to
   RMS(α_QM − ⟨α_QM⟩); the threshold is the author's. The 10 snapshots are a free held-out set
   only at their own level (M06-2X/aTZ); at D1's level they cost about 1 h of CPU to redo
   [scaling mine].

**Which tests each route makes possible:**

- **A10.2** (pipeline: isolated EC and PF₆⁻ against the same force field's Hessian modes): both
  routes can write a model file (the Drude one by finite differences of α_mol), so the pipeline
  part runs either way. The physics part, the gas-phase activities against Psi4 (§4 item 5),
  needs Psi4 in both, and by item 1 above the Drude file would fail it for ν₁.
- **A10.3** (liquid, bound/free areas against Morita 1998, Uchida 2021, Phelan 2025): both need
  a 2 fs segment of EC:EMC 1 M that does not exist. With the Drude α the isotropic ring and ν₁
  intensities are not trustworthy, so A10.3 would test nothing. With the QM α it tests the bound
  share of each band's area. Bound molecules keep gas-phase derivatives (§2), so that share
  differs from the bound share of the molecules only through geometry and dynamics.
- **Neither route** repairs what G2 found: the force field's bands sit 20–60 cm⁻¹ off and do
  not shift on Li⁺ binding. Both come from the bonded terms, which the polarizable model keeps
  (OPLS-AA bonded, polarizability.md §3). G3 made the QM run conditional on "a force field or a
  machine-learned potential whose vibrations respond to Li⁺". Whether R0's or R1's Drude forces
  produce a shift is not known. A G2-type VDOS of bound and free molecules on a polarizable
  segment with Li⁺ answers it without any α (60 ps, positions and velocities every 2 fs, about
  9 GB).

**Recommendation.**

1. **D8: D1 stands, the QM route; drop the Drude route for Raman intensities.** Item 1 above shows the
   Drude α misses the isotropic derivatives of exactly the bands A10 is for. The Drude model
   stays the force field; Raman takes ∂α/∂x from QM. That is also what R5/R6 §4 assumed
   ("the Raman intensities use R1's QM ∂α/∂x, not the Drude model").
2. **Level:** confirm D1 (ωB97X-D/aug-cc-pVDZ with the EC aTZ check): about 1 CPU day if EC
   passes the 5 % check, about 3 if not (from M06-2X wall times; probably more for ωB97X-D, see
   the table). Choose
   M06-2X/aug-cc-pVTZ instead (about 3.5 CPU days) only if the consistency with R1's α and the
   free held-out set are worth the factor of three.
3. **One QM script (review item 3):** build the derivative job on
   `pol_r1_monomer.finite_field_alpha`, the routine that has run in production (its finite field
   checked against CPKS for B3LYP5). Keep `polarizability.py`'s host-tested displacement, assembly and model-file
   functions. Retire `raman_alpha.py`.
4. **Order:** queue no derivatives until G3's condition is checked. Store a 60 ps segment of
   the first polarizable 1 M run (C1; C0 is salt-free) with positions and velocities every 2 fs,
   and run G2's bound/free VDOS on it, with a pass criterion fixed by the author before the
   run. If the shift appears, queue the QM job (point 2). If not, Raman stays where G3 left it.
   *2026-12-27:* review items 2 and 3 are software and cost no CPU. They need only D8's
   confirmation of D1 and the approval of item 2's method (§14.3), not G3's condition. #10 could then close with the core and the assembly
   merged, and the intensity run would go to a new issue gated on such a model; whether to do
   that is the author's choice.

**What still blocks #10:** the D8 decision; G3's condition (a model whose vibrations respond to
Li⁺), unchecked; Psi4 runs at a confirmed level; review items 2 and 3 (parked); a 2 fs liquid
segment of EC:EMC 1 M (none exists); the author's acceptance of points 1–4 above.

*Restated 2026-12-27* (§14.1):

- The issue named two blockers. The A9 module is merged, and #9 closed on 2026-12-27. The QM
  level is D1 item 3's (§11 decision 1: "not an open choice").
- What is left: the author's confirmation that D1 stands (D8), which un-parks the software
  (review items 2 and 3, A10.2's pipeline part); and G3's condition, which gates the Psi4 runs
  and A10.3, with the missing 2 fs segment.

## 14. The path to closing #10 (2026-12-27)

Prepared by Claude Opus 5.5 (`claude-opus-5-5`), the author's agent, for ucmd-analysis#10.
Nothing decided, no run started, no parameter chosen. Numbers from
[A10/alpha_snapshots.py](A10/alpha_snapshots.py) (data in git, seconds of CPU).

### 14.1 Where #10 stands

The route has been decided since 2026-12-03 (D1 items 2 and 3, under delegation; §13.2). D8 is
the author's confirmation of it. The issue's first blocker, A9, is gone: merged, and #9 closed
on 2026-12-27.

| part | state | waits for |
|---|---|---|
| spectral core, A10.1 | merged; accepted 2026-12-14 | — |
| assembly: model reader, α(t), bound/free per block, CLI | merged (ucmd-analysis #13, #19); parked until D8 (author, 2026-12-14) | D8 = D1 confirmed |
| open points 1–4 of §5 | opt-in code in ucmd-analysis#23 (draft); §13.1 | the author: take or drop each |
| A10.2 reference: normal modes, ∂α/∂Q, S, ρ, expected band areas | built 2026-12-27, ucmd-analysis `bcbad47` (opt-in; §14.4) | — |
| review item 2: permutations, conformers, held-out check | evidence, a proposed criterion and method (§14.3) | D8; the author approves criterion and method |
| review item 3: one QM script | recommendation in §13.2 item 3 | D8 |
| A10.2 runs (isolated EC, PF₆⁻) | no oracle Hessian, no run (§14.4) | D8 (the assembly is parked) |
| QM ∂α/∂x (Psi4) | not run; about 1 CPU day at D1's level if EC passes the 5 % check, about 3 if not (M06-2X wall times, probably more for ωB97X-D; §13.2) | G3's condition (the author's rule of 2026-12-14) |
| A10.3 (liquid 1 M) | no segment | a polarizable 1 M segment with 2 fs frames, G3's condition, the QM ∂α/∂x |

So #10 is blocked in two separate ways:

- **the software** (review items 2 and 3, A10.2) only by D8, a confirmation;
- **the compute and A10.3** by G3's condition (§14.2).

### 14.2 G3's condition is neither met nor scheduled

G3 ([delegated-2026-12-08-gruber.md](../decisions/delegated-2026-12-08-gruber.md)) runs the QM
intensities only for "a force field or a machine-learned potential whose vibrations respond to
Li⁺". The author's review of 2026-12-14 says the same: no CPU for the QM derivatives before
then. §13.2 proposes to check it with a G2-type bound/free VDOS on the first polarizable 1 M
segment. State on 2026-12-27:

- **The first polarizable 1 M run is C1** (POL-D5, R0), which comes after C0 (POL-D4)
  (`docs/tasks.toml`; [polarizability.md](polarizability.md) §6–§7).
- **C0 is stopped.** Arm L ended on 2026-12-23 after 11 h 13 min with exit 0, but its run
  `dmc_200/T25C` is marked failed (queue mail of that day). The five C0 jobs behind it wait:
  the arm-L gate, stage 1, the density gate, the stage-2 packages, stage 2. The cause is in the
  workstation's logs and was not looked at here.
- **C1 has no study README.** Its row in polarizability.md §6 asks for T1, T2, T3, T6 and the
  Li⁺ shell. No document asks for a 2 fs segment with positions and velocities, and none fixes
  G3's pass rule.
- [forcefield-iteration.md](forcefield-iteration.md) F3 runs R1 on neat EMC and DMC before its
  electrolyte point, so C1 with R0 stays the first polarizable 1 M run.
- The GPU runs the M1 control A1 at priority −1 (7.5–12.8 GPU days from 2026-12-22). Nothing
  here asks for GPU time.

**Consequence.** The QM derivative job and A10.3 cannot start before three things happen: C0
is repaired and passes, C1 is planned with a spectral segment, and that segment's VDOS check
passes. That is weeks away at best. R0 keeps the OPLS-AA bonded terms, and on M1 those gave
bound/free shifts of at most 6.6 cm⁻¹ (G2), so for R0 the check may never pass.

**What the check needs once C1 is planned** (for its README; proposed, not approved):

- one replica: after its NVT, 60 ps more with positions and velocities every 2 fs (G2's
  protocol, about 9 GB);
- G2's analysis (`studies/2026-12-08_gruber-vc-spectra/analyze.py`, `peaks.py`), adapted to
  EC, EMC and PF₆⁻ (it hard-codes the Gruber species);
- a pass rule the author fixes before the run. It has to name the bands, the size of the
  shift and its error. A candidate: EC's ring band (893 → 904 cm⁻¹ free → bound, D1 sources)
  shifts by at least half the experimental shift, beyond 2 SE of the window-to-window scatter;
- knowing which EC template C1 uses: task RV-14 (R0 and R1 take EC from the base set without
  a pin). EC's ring bands depend on it.

### 14.3 Review item 2: evidence, a restated criterion, a proposed method

**The criterion as written cannot tell a model from no model.** Held-out tensors are the 10
POL-R1 liquid snapshots per species (M06-2X/aug-cc-pVTZ). Both tensors are rotated into the
frame of the minimum.

| species | old: rel. RMS of α_mol, rigid α₀ / R0 Drude / R0 Drude with QM's mean | restated E_iso, E_aniso: rigid α₀ | R0 Drude (16–84 % bootstrap) |
|---|---|---|---|
| EC | 2.6 % / 12.6 % / 2.9 % | 1, 1 | 0.99 (0.84–1.05), 1.50 (1.36–1.63) |
| DMC | 3.2 % / 23.2 % / 3.7 % | 1, 1 | 1.05 (0.94–1.14), 1.70 (1.41–2.05) |
| PF₆⁻ | 3.7 % / 5.4 % / 2.2 % | 1, 1 | 1.12 (1.12–1.13), 1.54 (1.40–1.64) |

- **Old criterion** (≤ 5 %, [polarizability-property.md](polarizability-property.md) §3):
  - the model without any band (rigid α₀) passes it;
  - the R0 Drude α fails it only through its static offset (DMC: ᾱ 8.14 against 7.48 Å³). With
    the offset removed it passes at 2.2–3.7 %. An offset moves no band.
- **Restated criterion, proposed and not approved.** Over held-out geometries s, in the frame of
  the reference, with δ the deviation from the set mean of the same model:

  > E_iso = √(Σ_s (δᾱ_QM − δᾱ_M)² / Σ_s δᾱ_QM²), E_aniso = √(Σ_s ‖δβ_QM − δβ_M‖² / Σ_s ‖δβ_QM‖²)

  - pass: E_iso ≤ E* and E_aniso ≤ E*. E_iso goes with I_iso, E_aniso with I_VH;
  - a model with no band scores 1, QM itself 0; the R0 Drude α scores 1 or more on both parts;
  - E* is the author's, fixed before the QM job. A candidate is E* = 0.3: the model then
    carries at least 1 − E*² ≈ 91 % of QM's fluctuation variance, comparable with A10.2's
    ±10 % on areas [mine];
  - the held-out set has to be at the derivatives' own level. At D1's level that means redoing
    the 10 snapshots, about 1 h CPU (§13.2 scaling; it runs with the derivative job, behind
    G3). With 10 snapshots E is uncertain by about ±0.1–0.3 (table above). Taking more
    snapshots is the author's choice.

**Permutations and conformers.** In the table, "best" means relabelled within groups of
equivalent atoms to the smallest mass-weighted RMSD after Kabsch (`best_labels`).

| species | equivalent groups | snapshots relabelled | max displacement from the lowest conformer, stored / best labels (Å) | median of the per-snapshot max: best / from the nearest conformer (Å) | nearest conformer |
|---|---|---|---|---|---|
| EC | 2 × CH₂ | 0 of 10 | 0.75 / 0.75 | 0.45 / 0.45 | — |
| EMC | CH₃, CH₂, CH₃ | 10 of 10 | 3.17 / 2.96 | 2.05 / 0.62 | cc-t in 10 (lowest: cc-g) |
| DMC | 2 × CH₃ | 10 of 10 | 2.38 / 1.12 | 0.68 / 0.68 | cis-cis in 10 |
| VC | none | 0 of 10 | 0.33 / 0.33 | 0.17 / 0.17 | — |
| PF₆⁻ | 6 F | 0 of 10 | 0.11 / 0.11 | 0.09 / 0.09 | — |

- **Methyls.** With the labels as stored, every DMC and EMC snapshot has a methyl turned by a
  multiple of 120° against the reference. M-lin would read that as displacements of 2–3 Å, so
  relabelling is required.
- **EMC conformers.** All ten EMC snapshots lie nearest cc-t, not the QM-lowest cc-g. In
  `r1_minima_EMC.json` the two are 0.16 kJ/mol apart. A single reference chosen by QM energy
  would be the wrong one.
- **Large-amplitude motion.** After relabelling, H atoms still move 0.45–0.68 Å (median of the
  largest displacement): methyl libration and ring twisting, risk 1 of §10. Only the held-out
  check can say whether this matters for α.

**Proposed method (not approved; to decide with D8):**

1. **Permutations:**
   - per molecule and frame, relabel within groups of bond-graph-equivalent atoms (H on one
     heavy atom, F on P) to the smallest mass-weighted RMSD after Kabsch, iterated (the
     script's `best_labels`; PF₆⁻ has 720 permutations, or use an assignment solver);
   - then apply the unchanged ∂α/∂x;
   - symmetrising ∂α/∂x over the group is not proposed, because the references are not exactly
     symmetric.
2. **Conformers:**
   - one reference (model file) per conformer the liquid visits, chosen from a count over a
     liquid segment, not from QM energies (EMC at least cc-t and cc-g, DMC cis-cis);
   - per molecule and frame, use the nearest reference after relabelling;
   - a key `conformer` in the model file is a change of the §3 format, which needs the author's
     approval;
   - cost: 6N displaced α per extra reference (EMC 90);
   - risk: a switch of reference inside a block is a step in α (spurious low-frequency
     intensity). The number of switches per block goes into the header, like the mixed count
     of §5.
3. **Held-out check:** the restated criterion on the relabelled snapshots, each with its
   nearest reference, at the derivatives' level, before any liquid run.

Steps 1 and 2 are software and can be built test-first with synthetic models as soon as D8 and
this method are approved. Step 3 needs the QM derivatives, so it waits for G3.

### 14.4 A10.2's reference is built; what A10.2 still needs

- **Built (ucmd-analysis `bcbad47`, tests first):**
  - `raman_model.normal_modes`: mass-weighted Hessian with translations and rotations projected
    out; an eigenvalue ≤ 0 is refused;
  - `raman_model.mode_raman`, per mode:
    - ∂α/∂Q_k by central differences of the pipeline's own `molecule_alpha`, Kabsch frame
      included; this equals the chain rule at the reference;
    - ᾱ′, γ′², S = 45ᾱ′² + 7γ′² (also in Å⁴ amu⁻¹ for §4 item 5) and ρ;
    - the classical band areas `raman.band` should find: ᾱ′² k_BT/ω² (iso), γ′² k_BT/(15ω²) (VH);
  - end to end on a slowly rotating synthetic molecule with one mode excited, the pipeline gives
    these areas within 0.4 % (criterion 2 %, as A10.1).
  - Both D8 routes would need it (§13.2, "Which tests each route makes possible").
- **Still needed for A10.2:**
  1. a Hessian of one molecule at the force field's minimum. tools/oracle has single points
     and forces (`evaluate`) but no minimiser and no Hessian: about 6N force calls by
     differences;
  2. the isolated-molecule MD of §8 (0.25 fs, frames every 2 fs; a second run at the
     production timestep);
  3. a model file.
- **Proposed, not approved: run A10.2's pipeline part with a synthetic model file** (random
  symmetric ∂α/∂x, as in the tests).
  - §8 calls A10.2 "independent of QM quality", and the same file enters both sides.
  - This takes A10.2 off G3's critical path.
  - The physics part (§4 item 5, against Psi4's activities) stays with the QM job.

### 14.5 For the author

1. **D8: D1 stands** (the QM route, D1 item 2; §13.2). Recommended. This is a confirmation, not
   a new choice, and it un-parks the software.
2. **How #10 closes.** Recommended: re-scope.
   - #10 closes when the analysis side is complete and validated:
     - #23 taken (or its points dropped);
     - review items 2 and 3 built and tested;
     - A10.2's pipeline part passed with a synthetic model file (§14.4).
   - The production intensities (QM ∂α/∂x, the held-out check, A10.3) move to a new issue,
     gated on G3's condition checked on C1 (§14.2).
   - Reason: that condition is weeks away and may never hold for R0; the software does not
     depend on it; and #10 has been blocked since 2026-12-05.
   - The alternative: #10 stays open until A10.3.
3. **The restated held-out criterion** and E* (§14.3; candidate 0.3).
4. **Review item 2's method** (§14.3), including the model-file key `conformer`.
5. **QM level:** D1 item 3 stands unless overruled (§11 decision 1). Nothing to decide unless
   the author wants M06-2X/aug-cc-pVTZ for consistency with POL-R1 (§13.2).
6. **The G3 check in C1's README** (segment, analysis, pass rule; §14.2). No document has a
   place for it yet.
7. **§13.1, points 1–4:** the recommendations are unchanged.

On the workstation nothing has to be queued for #10 now. The C0 failure decides when C1 can
come; `ucmd_queue.py failed` and `triage` record it (tools/queue/docs/agents.md).
