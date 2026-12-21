# A8–A10, B2e design — Stefan–Maxwell diffusivities, IR and Raman spectra, shown in the GUI

- **State:** draft for the author's approval. **Update 2026-12-04:** the five questions of §8 are answered under delegation (`docs/decisions/delegated-2026-12-04.md`, second set); A8 items 1–3 are implemented and merged in `ucmd-analysis` (`fa58967`); the rest is not. Supersedes the "nothing implemented" status of
  `raman.md` (its route choice stands, see §5).
- **Request (2026-12-04):** "the engine should be able to compute Stefan–Maxwell coefficients and Raman spectra (as well as
  IR) and also display them in the GUI in ucmd-builder."
- **Items marked "mine"** are my own derivations or estimates, not printed equations. Each has a test in §7.

## 1. Where it lives (one deviation from the wording of the request)

CLAUDE.md, "The one rule": the engine owns the dynamics, analysis owns the interpretation. All three quantities are
interpretations of a trajectory, so:

| Piece | Home | Why |
|---|---|---|
| Stefan–Maxwell Đ_ij, IR, VDOS, Raman | `ucmd-analysis` (CLI `ucmd-analyze`) | needs only the H5MD file and the system package; the engine stays free of spectroscopy |
| the run that produces the data | `ucmd` (unchanged) + `run.toml` | positions/velocities every 2 fs is already an H5MD output option; no engine change is needed |
| display | `ucmd-builder` GUI | draws `# ucmd-table 1` files that the analysis writes (B2c §3.5, approved: no spec change); never imports analysis code (invariant 2) |

So the user sees one workflow ("run, then analyse, then look"), but no component crosses a line. If you want the
computation *inside* the `ucmd` binary, that needs an ADR (invariant 1 and the one rule); I recommend against it.

## 2. A8 — Stefan–Maxwell diffusivities from the Onsager matrix

**What exists:** `transport()` and `onsager_green_kubo()` give L₊₊, L₋₋, L₊₋ (barycentric frame, Einstein and
Green–Kubo, with block errors). The solvent is not a species there. Nothing computes Đ_ij.

**Definitions (mine, standard).** Species i = 0…n−1 with molar mass M_i and concentration c_i, c_T = Σc_i. Stefan–Maxwell:
−c_i∇μ_i = Σ_{j≠i} K_ij (v_i − v_j), K_ij = K_ji = R T c_i c_j / (c_T Đ_ij). Onsager, barycentric frame, constant T and p:
J_i = c_i(v_i − v) = −Σ_j L_ij ∇μ_j, with Σ_i M_i J_i = 0 (so Σ_i M_i L_ij = 0) and Gibbs–Duhem Σ_i c_i ∇μ_i = 0.

1. **Resolved Onsager matrix.** Generalise the displacement sums to every species (each molecule type, optionally
   lumped groups): L_ij = 1/(6 k_B T V) d/dt ⟨ΔR_i·ΔR_j⟩ with ΔR_i = Σ_{mol∈i} Δr_mol − N_i ΔR_bary. Same code path as
   today; the Green–Kubo form from `species_current` is the cross-check.
2. **Map L → Đ.** The forward map Đ → L is closed-form linear algebra (build the friction matrix K, restrict to the
   barycentric subspace, invert). It is bijective: n(n−1)/2 Đ_ij against n(n−1)/2 independent L_ij after the mass
   constraint. Implementation solves the inverse; it is **tested by round trip**, not trusted from a formula (§7).
3. **Two reportings.** (a) Solvent as one species (n = 3: Đ₀₊, Đ₀₋, Đ₊₋): well conditioned, what the literature compares.
   (b) Solvent resolved (EC, DMC, EMC, VC, Li⁺, PF₆⁻: n = 6, 15 Đ_ij): reported, but the solvent–solvent entries will be
   noisy. Lumping defines c₀ M₀ = Σ c_k M_k and the flux as the summed mass flux over M₀; stated in the output header.
4. **Errors.** The map is nonlinear, so errors come from block resampling of the *whole* L matrix through the map, not
   from propagating the L errors linearly. Report median and 16–84 % interval; flag any block whose L has a non-positive-
   definite symmetric part.
5. **Inputs that are not in the trajectory:** none new. Concentrations and masses come from the system package and the
   mean volume. No thermodynamic factor is needed (Đ_ij is defined against ∇μ); the TDF (`tdf`) is only needed to
   convert to a Fickian Đ_{+−} for comparison with experiment. The frame (COM/SOL/VOL) does not change Đ_ij.

Output: `sm.tsv` as a ucmd-table (matrix rows: i, j, Đ_ij, lo, hi, N_blocks) plus the L_ij table it came from.

## 3. A9 — Vibrational spectra: VDOS and IR

**VDOS (diagnostic, cheap).** Per atom type and per molecule type, from the velocity autocorrelation. Needed to *assign*
bands in both spectra; gives the force-field frequencies without any model beyond MD.

**IR absorption (mine, standard).** With the model's own (possibly ζ-scaled) charges, the cell dipole M(t) = Σ q_a r_a
is ill-defined for ions in a periodic box, but its time derivative is not: J(t) = Σ q_a v_a. Using ω²⟨M M⟩(ω) = ⟨J J⟩(ω):

> α(ω) n(ω) ∝ β/(3 c ε₀ V) · ∫ ⟨J(0)·J(t)⟩ cos(ωt) dt × Q(ω)

- Needs velocities (H5MD velocities, already read by `read_h5md(velocities=True)`); no unwrapping.
- Low-frequency end contains the ionic conduction (σ(ω → 0)), which is the physical Drude part; the molecular bands sit
  on top of it. Both are shown; the neutral-only dipole (`dielectric.total_dipole`) is offered as `--neutral-only`.
- Q(ω) is the quantum correction factor, **chosen explicitly** (none / harmonic β ħω/(1−e^{−βħω}); the author picks the
  default). *Superseded for the IR on 2026-12-19: without Q the relation already is the harmonic result, so the IR has one
  column (A9 §2, UnitcellMD#82).* Window function and block count are in the output header.
- **Limits, printed in the header:** fixed charges have no charge flux and no electronic polarization. Band positions are
  the force field's harmonic-plus-anharmonic frequencies (not DFT); intensities are those of a fixed-charge model and
  are semi-quantitative at best. `n(ω)` is taken constant unless a table is supplied.
- Resolution: 100 ps gives 0.3 cm⁻¹ nominal; averaging ~10 windows of ~10 ps gives ~3 cm⁻¹ with a usable error bar.

## 4. Data requirements for A9 and A10 (the same segment)

| | Value | Reason |
|---|---|---|
| Segment | separate 100 ps, after the NPT; NVE (or weakly coupled NVT) from an equilibrated frame | a strong thermostat damps and broadens the bands (D1 allows NVE or NVT) |
| Sampling | positions and velocities every **2 fs** (50 000 frames) | Nyquist ≈ 8300 cm⁻¹; C–H stretch (≈ 3000) has ~5 samples per period |
| Constraints | **no constraints on bonds whose bands are wanted**; flexible X–H as in ADR 0020 (1 fs) | a constrained C–H gives no C–H band |
| Size | ≈ 8 GB positions + 8 GB velocities (float32, 12.9 k atoms) | open question Q4 |
| Analysis | chunked reading; never the whole array in memory | 31 GB RAM |

## 5. A10 — Raman (route chosen under delegation, D1; details in `raman.md`)

Unchanged from `docs/decisions/delegated-2026-12-03.md` D1: route B (per-molecule QM α and ∂α/∂x_i in the Eckart frame,
ωB97X-D/aug-cc-pVDZ, EC checked against aug-cc-pVTZ), route A only as a cross-check with cited parameters; outputs
I_VV, I_VH, I_iso = I_VV − (4/3) I_VH, per species and per shell state, in the three windows of D1.

What this design adds:

1. **Spectrum formula (mine, standard).** α(t) = Σ_mol R(t) α_mol(x(t)) with α_mol to first order in the displacements.
   Split into the isotropic part ᾱ(t) = Tr α/3 and the traceless part β(t). I_iso(ω) = FT⟨δᾱ(0) δᾱ(t)⟩;
   I_VH(ω) = FT⟨β_xy(0) β_xy(t)⟩, averaged over the off-diagonal components (and, in an isotropic liquid, equal for all
   five traceless ones, which gives a free consistency check); I_VV = I_iso + (4/3) I_VH, the relation used in D1.
   The prefactors, the Raman frequency factor (ω₀−ω)⁴/ω and the thermal factor are written in the module docstring and
   tested on a single harmonic mode (§7).
2. **Model file.** The QM output (α, ∂α/∂x per molecule type, reference geometry, level, code version, hash) is a file
   written by `tools/qm`, read by the analysis. It is analysis input, **not a spec file** (no change to `spec/`). If a
   second consumer appears it moves into the spec as an additive minor version (Q3).
3. **Validation in two levels, so that a failure can be located:**
   - *Pipeline:* an isolated molecule in the force field itself, low T. Compare the MD spectrum with the harmonic
     spectrum of the **same force field's** Hessian (OpenMM oracle) with the same α derivatives. This tests FT, windows,
     α(t) construction, orientation handling — independent of QM quality and of OPLS-vs-DFT frequency differences.
   - *Physics:* gas-phase Psi4 Raman activities (activity pattern, not frequencies), then the liquid: band areas and
     bound/free fractions against the sources in D1. No claim on absolute positions.

## 6. B2e — GUI

The GUI already draws ucmd-tables on a notebook page (`gui/notebook.py`, `table_file.py`). New:

1. **Analysis page** in the run/project area: pick a run (H5MD) and an analysis (Stefan–Maxwell, VDOS/IR, Raman),
   set the few parameters (temperature, window, quantum factor, cation/anion), show the command. It runs
   `ucmd-analyze` from an absolute path in the machine profile (like `ucmd`), as a subprocess for short jobs and
   through the queue for long ones (invariant 11; the GUI never imports `ucmd_analysis`, `test_architecture` keeps it so).
2. **Spectrum view** (notebook plot options, in the table's `plot:` line): x-range zoom, y-offset stacking of groups
   (species, bound/free), optional reversed axis, vertical marks from a reference table (experimental bands from
   `li-shell-experiments.md`). Today's plot takes one x, one y and a group column, which is already enough for long-format spectra.
3. **Stefan–Maxwell page:** the Đ matrix with intervals (plain table), and a bar/point plot with error bars.
4. The GUI draws only what is in the file: no fitting, averaging or resampling in the GUI (B2c §3.5).

## 7. Acceptance tests (test-first)

| ID | Test | Pass |
|---|---|---|
| A8.1 | Round trip: random positive Đ_ij (n = 3, 6) → L → Đ | recovers Đ to 1e-10 relative; L symmetric, Σ M_i L_ij = 0 |
| A8.2 | Synthetic trajectory: Brownian species with prescribed friction (known Đ) | Đ within 3 block errors |
| A8.3 | Einstein vs Green–Kubo for all species (as A1.5 for ions) | agree within the A1.5 criterion |
| A8.4 | Existing 1 M run: Đ(n = 3) next to the published Lehnert/Fong values if available | reported with numbers; no pass/fail until the reference is checked |
| A9.1 | Charged harmonic oscillator and a harmonic diatomic: one line at the right ω, correct area | position ±1 cm⁻¹, area within 2 % |
| A9.2 | Isolated molecule, harmonic force field, small amplitude: IR lines vs the Hessian normal modes | positions ±2 cm⁻¹, relative areas ±10 % |
| A9.3 | Neutral-only and full IR agree at high ω for a neutral solvent | max deviation stated |
| A10.1 | One harmonic mode with a known ∂α/∂Q: I_iso, I_VH, ratio (depolarization) from the model | analytic ratio within 2 % |
| A10.2 | Pipeline validation of §5.3 on EC and PF₆⁻ | bands match the Hessian modes ±2 cm⁻¹; areas ±10 % |
| A10.3 | Liquid EC:EMC at 1 M: bound/free ring band areas | reported with errors against the D1 sources |
| B2e.1 | Headless GUI test: a stored ucmd-table with spectrum columns loads, zooms, stacks groups | screenshot in `validation/b2e/` |
| B2e.2 | `tests/test_architecture.py` still passes (no analysis import); the profile path is probed at start | green |

Order: A8 → A9 (VDOS, IR) → B2e (shows A8 and A9) → A10 (needs the Psi4 runs). A8 and A9 need no new dependency
(NumPy, SciPy FFT; the analysis already depends on h5py). A10 needs the Psi4 Docker image (`tools/qm`, validation only,
already approved there) but nothing new in the analysis package.

## 8. Open questions for the author

1. **Placement:** analysis, not the `ucmd` binary (§1). Agreed?
2. **Quantum correction default** for IR and Raman: none, harmonic, or both columns in the table?
3. **Model file** for α derivatives: analysis-private for now, or `spec/` v0.2 additive (needs your approval; no change
   proposed here)?
4. **Disk:** 16 GB for the 100 ps segment (positions + velocities). Acceptable, or shorten to 50 ps (resolution is not the
   limit, statistics are)?
5. **Stefan–Maxwell reference:** which published Đ_ij (Lehnert/Fong set) do we compare against? I have the SI notes, not
   the Đ values; I will not quote any number I have not read.
6. **Raman level of theory** (D1 item 3) stands unless you overrule it; the Psi4 Docker image is the only compute need.
7. **Polarizability in the force field** is not part of this design: IR/Raman here are fixed-charge or QM-derivative
   analyses, and ζ still stands in for electronic screening. A Drude force field (strategy M4) would change IR
   (charge flux) and would be its own phase with an ADR.
