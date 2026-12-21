# A9: VDOS and IR spectrum (design note for ucmd-analysis#9; draft, 2026-12-05, Jo)

- **State:** **changes requested** (author review, 2026-12-14, UnitcellMD#82). The formulas
  stand. Open: (1) the IR harmonic column applies the quantum correction twice: β ω²⟨MM⟩_cl
  already is the harmonic-corrected result (§2, §3, §6); for Raman the factor is right;
  (2) no block-mean subtraction of J, which halves σ(ν̃ → 0) and so fails the σ(0) = κ check
  (§3; subtract nothing or only the system COM velocity); (3) the VDOS path must keep the note's
  < 4 GB (§8); (4) state that for Drude packages (spec 0.2.0: cores-only trajectories with q′)
  the IR is a fixed-charge IR; (5) tests and API to one record (A9.2 and A9.3 as merged in
  ucmd-analysis#13 are not the tests of §9); (6) ledger the IR relation (§2, decision 9).
  **Decided for (1) (Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19, under PyProgMo's delegation of that day; open to
  overrule): the IR has one intensity column, classical = harmonic-corrected.** The separate "harmonic" column is
  dropped, because it would repeat the same numbers. Raman keeps both columns. This refines item 2 of
  delegated-2026-12-04.md for the IR. It changes if IR intensities are compared with an experiment: then a sourced
  correction may come back as its own column.
  Jo's ucmd-analysis#14 (merged 2026-12-14) addresses (2), (4) in the code and part of (3); this
  note is not yet updated. Originally: draft of 2026-12-05, step 1 of
  mines-of-morja/ucmd-analysis#9; the code is in ucmd-analysis#13 (`ir_vdos.py`).
- **Not reopened** (docs/decisions/delegated-2026-12-04.md, second set): placement in
  `ucmd-analysis`; the table carries both quantum-correction columns with the classical one as
  headline *(for the IR refined 2026-12-19, see (1))*; the first segment is 50 ps with positions and velocities every 2 fs.
- **Builds on:** the shared spectral core `ucmd_analysis.spectra` (`autocorrelation`, `taper`,
  `cosine_spectrum`, `harmonic_correction`, per-block mean/SEM via `uncertainty`). This note does
  not redefine it. Raman (`ucmd_analysis.raman`) is A10's business, not this note's.
- Items marked "mine" are my own derivations or estimates, not printed equations.

## 1. Scope

In scope: (a) the mass-weighted vibrational density of states (VDOS) per atom group, from the
velocity autocorrelation; (b) the IR absorption spectrum from the charge-current autocorrelation;
(c) the CLI `ucmd-analyze spectra` writing ucmd-tables the GUI draws; (d) tests A9.1–A9.3 and a
units test. Not in scope: Raman (A10), Stefan–Maxwell (A8, merged), polarizable force fields
(A8 §8 item 7), any engine or spec change.

## 2. Physics and equations

**VDOS (mine, standard).** For a set of atoms g, the mass-weighted velocity autocorrelation
C_g(k) = Σ_{a∈g} m_a ⟨v_a(0)·v_a(k)⟩ is cosine-transformed by the core into the two-sided
S_g(ν̃) = ∫_{−∞}^{∞} C_g e^{−iωt} dt. Reported is g_g(ν̃) = 2c·S_g(ν̃)/(k_B T), so that by the
core's sum rule (2c·∫₀^∞ S dν̃ = C(0)) and equipartition (C_g(0) = Σ m_a⟨v_a²⟩ = 3 n_g k_B T):

> ∫ g_g(ν̃) dν̃ = 3 n_g  (the classical degrees-of-freedom count; tested in A9.1)

**IR (design A8 §3, "mine, standard" there).** The cell dipole M(t) = Σ q_a r_a is ill-defined for
ions in a periodic box, but its derivative is not: the charge current J(t) = Σ_a q_a v_a, summed
over all atoms with the model's own (possibly ζ-scaled) partial charges from `io.System.charges`.
With ω²⟨MM⟩(ω) = ⟨JJ⟩(ω), which follows from dM/dt = J by integration by parts of the dipole ACF,
and the core's two-sided S_J(ν̃):

> α(ν̃)·n(ν̃) = β·S_J(ν̃)/(6 c ε₀ V) · Q(ν̃)
>           = β/(3 c ε₀ V) · ∫₀^∞ ⟨J(0)·J(t)⟩ cos(ωt) dt · Q(ν̃)      (design A8 §3)

A literature reference for this relation is **to be ledgered before implementation**; no equation
number is quoted here [eq. no. to be checked]. Q(ν̃) is the harmonic quantum correction
βħω/(1−e^{−βħω}) from the core (written with ħω = hcν̃, so the code uses h, never ħ); the table
carries the classical column (Q = 1, headline) and the corrected one. n(ω) is taken constant, so
the reported quantity is α·n, not α (limit, §8).

**Units.** J in e·nm/ps; SI conversion via `constants` (J_SI per J_spec = ELEMENTARY_CHARGE_C ×
NM_IN_M / PS_IN_S). V in m³ from the mean box. α·n is reported in cm⁻¹. Derived alongside:
σ(ν̃) = β·S_J(ν̃)/(6V) in SI S/m, i.e. α·n = σ/(c ε₀); its low-frequency end is the ionic
conduction (§5).

**Drift and Drude packages (status 2026-12-14).** The VDOS subtracts the per-block mean of sqrt(m)*v
before the ACF; the current J does not (a block mean of J is part of the sigma(0) weight). A package
with Drude particles (spec 0.2.0) holds cores only with the charges q'; the IR of such a run is the
fixed-charge IR of those charges, not an IR that includes the Drude motion.

**Constants.** All constants the core needs already exist in `constants.py` (added on
jo/10-raman-core): `SPEED_OF_LIGHT_M_PER_S`, `PLANCK_CONSTANT_J_S`, `CM_IN_M` and
`SPEED_OF_LIGHT_CM_PER_PS`. Nothing to add.

## 3. API

Two public functions in a new module `ucmd_analysis/ir_vdos.py` (name asked in §10):

```python
def vdos(traj, *, groups=None, window="hann", pad=4, max_lag_ps=None, n_blocks=5) -> dict
def ir_spectrum(traj, temperature_K, *, neutral_only=False, window="hann", pad=4,
                max_lag_ps=None, n_blocks=5) -> dict
```

Names follow the core: `cosine_spectrum(..., window=...)` and `raman_spectrum(..., n_blocks=...)`;
only the core's lag-window function keeps its name `taper(n, kind)`. `max_lag_ps=None` defaults to
half the block length (§4).

- `groups`: list of group specs in the MOLECULE:ELEMENT[:BONDS] syntax parsed by `cli._group`,
  which calls `io.System.atoms_where(molecule, element, bonded=...)` (e.g. `EC:O:1` for carbonyl
  O), or the name of a molecule species for all its atoms. Default (`None`): one group `all` plus
  one per molecule species.
- `traj` must carry velocities (`read_h5md(..., velocities=True)`); both functions raise the
  existing `ValueError` otherwise. Positions are not used: J needs no unwrapping, the VDOS none
  either. Per-block mean velocity is subtracted before the ACF (thermostat barycentre drift).
- `vdos` returns `{"wavenumber_cm": [...], "groups": {name: {"vdos_per_cm": [...],
  "vdos_per_cm_sem": [...], "n_atoms": int}}, "meta": {...}}`; the normalization of §2 applies, so
  the area of each group spectrum is 3·n_atoms.
- `ir_spectrum` returns `{"wavenumber_cm": [...], "full": series, "species_self": {species:
  series}, "cross": series, "neutral_only": series | None, "meta": {...}}` where each series is
  `{"alpha_n_classical_per_cm": [...], "alpha_n_harmonic_per_cm": [...],
  "alpha_n_classical_per_cm_sem": [...], "sigma_S_per_m": [...]}` (SEM of the classical column;
  the corrected one shares it pointwise through the deterministic factor Q). Key names carry their
  units and match the table columns of §6. `meta` holds temperature_K, volume_nm3, ensemble,
  window, pad, max_lag_ps, n_blocks, block_ps, dt_ps, frames, and the limits text of §8.

## 4. Window, padding, max-lag, resolution

Facts (mine, arithmetic): the 50 ps segment at 2 fs has 25 001 frames. Nyquist is
1/(2·c·dt) = 8339.1 cm⁻¹ (c = 2.99792458e-2 cm/ps); C–H stretch (~3000 cm⁻¹) has ~5 samples per
period (A8 §4). With the default 5 blocks of 10 ps, the nominal grid spacing is
1/(c·10 ps) = 3.336 cm⁻¹. Choices:

1. **Blocks of 10 ps (default `n_blocks=5`).** Statistics, not resolution, are the limit
   (delegated-2026-12-04 item 4): 5 blocks give a per-point SEM; one 50 ps block would give
   0.67 cm⁻¹ nominal but no error bar. Consequence to state in the output: with the default max
   lag of half a block (5 ps, item 4) the nominal grid is 6.7 cm⁻¹ and the Hann window broadens
   the main lobe to ~2/(c·max_lag) ≈ 13 cm⁻¹ full width (mine). Bands narrower than that are not
   resolved.
2. **Window: one-sided Hann in the lag domain (core default `window="hann"`).** Reason: the ACF at
   long lags is noise; without a window its truncation rings (sinc wiggles) around every strong
   band. Hann costs a factor ~2 in resolution. `"none"` stays available for the synthetic tests,
   where the signal is noise-free.
3. **Padding: factor 4 (core default), display interpolation only.** It places points at
   ~0.83 cm⁻¹ spacing for plotting and peak reading; it adds no information. Never quoted as
   resolution.
4. **Max lag: half the block length (default `max_lag_ps=None` → 5 ps at 10 ps blocks).** The core
   refuses max lag ≥ block length (n_lag = round(max_lag/dt)+1 must be ≤ block frames), and the
   ACF tail beyond half a block is noise: `green_kubo.py` uses blocks ≥ 4× max lag for the same
   reason. The Hann main lobe is ~2/(c·max_lag), ≈ 13 cm⁻¹ full width at 5 ps (mine) — this, not
   the block grid, sets the effective resolution (item 1). Settable for the resolution study
   (risk 5).

## 5. Molecule-resolved parts and the ionic low-frequency end

- **VDOS** is per atom group by construction (Σ_{a∈g}); no cross terms exist.
- **IR self and cross terms.** With J = Σ_s J_s over molecule species, ⟨JJ⟩ = Σ_s⟨J_sJ_s⟩ +
  Σ_{s≠t}⟨J_sJ_t⟩. The per-species self spectra are reported individually; the sum of all cross
  terms is reported as one `cross` series. **Cross terms are reported, not dropped**: they can be
  negative, and dropping them silently would make the species spectra fail to sum to `full` (a
  free check: `full = Σ self + cross` holds exactly, per block).
- **Ions.** The ionic charge current contains σ(ω→0): the DC conductivity lives at the
  low-frequency end of the `full` spectrum, underneath the molecular bands. Two consequences:
  1. **Free consistency check:** the low-ν̃ limit of the σ(ν̃) column of `full` is the Green–Kubo
     κ of `green_kubo.py` (`onsager_green_kubo`, scaled charges) computed from the same data.
     Agreement is expected by construction and the Drude width (~1/(2πcτ), τ of order ps, mine) is
     of the order of the resolution, so the check is neither independent nor sharp — same caveat
     as A1.5 §1.
  2. `neutral_only=True` replaces `full` by the current of the neutral molecule types only
     (`dielectric.neutral_types`): J_neutral = Σ_mol Σ_{a∈mol} q_a v_a, origin-independent per
     molecule. For a pure neutral solvent it equals the full spectrum at high ω (test A9.3).

## 6. Output files for the GUI (ucmd-table)

`ucmd-analyze spectra` writes two files, `<prefix>-ir.tsv` and `<prefix>-vdos.tsv`, and prints the
usual JSON to stdout. The format is `ucmd-builder/gui/table_file.py`, which requires, quoted:

- first line exactly `# ucmd-table 1`; then comment lines `# title:`, `# note:` (any number,
  shown above the table), `# plot: x=<col> y=<col> group=<col>` (`# plot:` is optional in
  table_file.py; it is used here);
- tab-separated; a header row of unique column names; every row with the same number of cells;
- an empty cell or `nan` has no value: it is shown as a dash and never plotted;
- plot roles are only `x`, `y`, `group`; the named columns must exist, `x` and `y` numeric;
- "The GUI draws what is in the file; it fits and averages nothing."

Hence long format (design A8 §6: one x, one y, one group column). `<prefix>-ir.tsv`:

```
# ucmd-table 1
# title: IR spectrum, <system>, <T> K
# note: window=hann pad=4 n_blocks=5 block=10ps max_lag=5ps; nominal resolution 6.7 cm-1, ~13 cm-1 with Hann
# note: ensemble=<ensemble>; constraints: none on bonds whose bands are wanted (ADR 0020)
# note: classical column is the headline; harmonic = x/(1-exp(-x)) quantum correction
# note: fixed charges, n(w) constant: band positions are the force field's, intensities semi-quantitative
# plot: x=wavenumber_cm y=alpha_n_classical_per_cm group=series
wavenumber_cm	series	alpha_n_classical_per_cm	alpha_n_classical_per_cm_sem	alpha_n_harmonic_per_cm	sigma_S_per_m
0.83	full	1.234	0.041	1.236	0.567
0.83	self:EC	1.102	0.038	1.104	0.512
0.83	cross	-0.214	0.019	-0.214	0.055
0.83	neutral_only	0.891	0.044	0.893	nan
```

`sigma_S_per_m` is filled for `full`, `self:*` and `cross` rows, `nan` for `neutral_only` (a
neutral-molecule current is not conduction). Column names match the dict keys of §3, units
included; every row has exactly one cell per column, an empty or `nan` cell meaning "no value".
`<prefix>-vdos.tsv` analogously with columns `wavenumber_cm, group, vdos_per_cm, vdos_per_cm_sem`
and `# plot: x=wavenumber_cm y=vdos_per_cm group=group`. Series names: `full`, `self:<species>`,
`cross`, `neutral_only`; group names are the group specs. Numbers with enough digits for the GUI
(`%.6g`, mine).

## 7. CLI

```
ucmd-analyze spectra TRAJ.h5 --temperature-K 298.15 [--skip-ps 0] [--n-blocks 5]
    [--max-lag-ps 5] [--window hann|none] [--pad 4] [--neutral-only]
    [--vdos-group EC:O:1 ...] [--out-prefix spectra]
```

`--out-prefix` is required (the tables are the deliverable; JSON stdout keeps the repo's
convention). Reads velocities through the chunked reader of §8. No new dependency: NumPy/SciPy
FFT only, h5py already present.

## 8. Memory: chunked reading

A8 §4 requires chunked reading, never the whole segment in memory. Facts (mine): one 10 ps block
is 5000 frames × ~12.9 k atoms × 3 × 8 B ≈ 1.6 GB float64 for velocities; the whole segment would
be ~7.7 GB per array, and positions are not needed at all (§3). Proposal:

```python
def read_h5md_chunks(path, *, chunk_frames=5000, start=0, stop=None,
                     velocities=True) -> Iterator[tuple[System, np.ndarray, np.ndarray | None]]
```

a new optional generator in `io.py` yielding `(system, times_ps, velocities_nm_per_ps)` per chunk
(positions never opened when only velocities are asked). `read_h5md` stays unchanged; no spec
change (chunking is a reading detail). Processing: IR reduces every frame immediately to J(t) and
the per-species J_s(t) (frames×3 floats, tiny); VDOS accumulates the mass-weighted VACF per block
and group with the core's unbiased `autocorrelation` (a whole-block periodogram Σ m|FFT(v)|² is
the biased estimator and is not used). RAM budget: one block of velocities plus FFT workspace,
peak < 4 GB of the 31 GB workstation.

**As built (2026-12-14).** `spectra_from_h5md` reads the file twice. Pass 1 keeps J(t) per species and the
block means of sqrt(m)*v per group. Pass 2 builds each block's unbiased VDOS ACF from the chunks
(`_StreamingAcf`): per group it holds only the last n_lag - 1 frames of the running block, and the
cross terms of a chunk with its past are one FFT cross-correlation summed over columns in batches of
256. The result equals `autocorrelation(x - mean)` of every block (test for chunk sizes that split
blocks and n_lag from 1 to the block length). With the default max lag of half a block the held
frames are about one tenth of the series per group; the peak is not measured on a production file.

## 9. Tests (test-first; A9.1–A9.3 of the issue, plus units)

All synthetic tests build `Trajectory` objects in memory (no H5MD needed), stored every
dt = 0.002 ps, window `"none"` unless stated, one 50 ps block where the signal is deterministic
(grid 0.67 cm⁻¹). Velocity Verlet shifts frequencies: ω̃ = (2/Δt)·arcsin(ωΔt/2) for the harmonic
oscillator (standard result [eq. no. to be checked]), +10 % for O–H at 2 fs, ≈ +31 cm⁻¹ at
1700 cm⁻¹ — far beyond the tolerances below. The fixtures are therefore integrated at 0.25 fs (or
moved analytically) and stored every 2 fs.

- **A9.1 — charged harmonic oscillator and harmonic diatomic** (one line at the right ω, right
  area, ±1 cm⁻¹, area ±2 %). (a) One particle, q = +0.5 e, m = 12 amu, on a spring with
  ω₀ = 1700 cm⁻¹ (period 19.6 fs, ~10 samples per period); v(t) analytic along x. J = qv: one IR
  line at 1700 ± 1 cm⁻¹ (peak by parabolic interpolation of the padded grid); the classical line
  area equals the prediction from C_J(0) = q²k_BT/m through the core's sum rule, ±2 %. (b) A
  diatomic, m = 12/16 amu, q = ±0.3 e, k chosen for ω₀ = √(k/μ) = 1000 cm⁻¹: same checks.
  (c) VDOS of both: these 1-D fixtures have C(0) = k_B T per atom, not 3 k_B T, so the
  mass-weighted area is the number of moving Cartesian degrees of freedom per group (n_atoms
  here; 3 n_atoms for the 3-D case of §2), ±2 %.
- **A9.2 — isolated molecule, harmonic force field, small amplitude** (lines vs Hessian normal
  modes, ±2 cm⁻¹, relative areas ±10 %). One SPC/Fw water molecule (pre-approved fixture,
  CLAUDE.md): harmonic bond and angle springs, partial charges of the fixture. Velocity-Verlet
  at 0.25 fs, stored every 2 fs (residual shift +4 cm⁻¹ at 3600 cm⁻¹, mine), T low enough for the
  harmonic limit (equipartition amplitude ≪ bond length). Reference: mass-weighted Hessian
  eigenproblem of the same force field → ω_i and eigenvectors e_i, with ω_i Verlet-shifted by the
  same formula at the 0.25 fs integration step; the harmonic fixed-charge mode intensity is
  ∝ |Σ_a q_a e_{a,i}|² (mine, standard: the dipole derivative of a normal mode). MD spectrum vs
  the three modes: positions ±2 cm⁻¹, areas relative to the strongest mode ±10 %.
- **A9.3 — neutral-only vs full IR for a neutral solvent** (agree at high ω). Synthetic liquid:
  100 neutral diatomics (±0.3 e, internal mode at 1000 cm⁻¹) plus 4 monatomic cations and
  4 anions, free diffusion, weak coupling, 5 blocks. Pass: for ν̃ ≥ 500 cm⁻¹, |full −
  neutral_only| ≤ 2× the combined SEM at every point; the maximum deviation is stated in the test
  report (design A8 §7: "max deviation stated"). Below that, the ionic Drude part separates the
  two series — that is the point of the test, not a failure.
- **Units test.** From the constants module only: c = 2.99792458e-2 cm/ps; Nyquist at dt =
  0.002 ps is 8339.1 cm⁻¹; grid spacing of a 10 ps block is 3.336 cm⁻¹;
  `harmonic_correction(1000, 298.15)` = 4.865 by hand (hc/k = 1.4387769 cm·K), and → 1 as
  ν̃ → 0. The SI conversion of a known synthetic C_J(0) into α·n reproduces a hand-computed
  cm⁻¹ value. Any change to a constant breaks this test.

**Tests as merged (2026-12-14), against the list above.** A9.1 and the units test are as written.
A9.2 is a bent harmonic triatomic with analytic velocities (lines against the mass-weighted Hessian
within 2 cm-1, relative areas within 10 %), not an integrated SPC/Fw molecule. A9.3 as merged is the
exact identity full = sum of self + cross per block; the neutral-only against full comparison above
is not implemented. Added: the zero-frequency weight of J is kept (no mean subtraction), and the
streaming ACF equals the in-memory one. The note's test list is the intended one; the merged one is
the record until the differences are decided.

## 10. Risks and limits

| # | Risk / limit | Handling |
|---|---|---|
| 1 | Fixed charges: no charge flux, no electronic polarization; intensities semi-quantitative at best; band positions are the force field's, not DFT | printed in the table notes (A8 §3); no intensity claims beyond A9.2-style relative areas |
| 2 | n(ω) constant; the reported quantity is α·n | stated in output and header; a table of n(ω) is future work, not A9 |
| 3 | Constrained bonds give no bands (A8 §4: no constraints on bonds whose bands are wanted; flexible X–H per ADR 0020) | the run protocol owns this; the note repeats it in the table header |
| 4 | Thermostat broadening: a strong thermostat damps and widens bands (A8 §4, D1) | recommend NVE, or a weakly coupled NVT, for the segment; the segment's ensemble goes into `meta` and the header |
| 5 | Resolution set by the 5 ps max lag (~13 cm⁻¹ full width with Hann); narrow bands unresolved; above ~1500 cm⁻¹ the production lines carry the Verlet shift (+7 cm⁻¹ at 1700 cm⁻¹ at 1 fs, mine) | stated; the production protocol is 1 fs flexible (ADR 0020); a longer segment is the delegated-2026-12-04 item-4 decision, not this note's |
| 6 | Cross terms noisy and possibly negative | reported, never dropped; the identity full = Σ self + cross is a per-block check |
| 7 | σ(ω→0) check vs `green_kubo` κ is coarse (Drude width ~ resolution) and not independent (same current) | reported as consistency, with the A1.5 §1 caveat |
| 8 | Padding mistaken for resolution | the header prints the nominal block resolution, never the padded grid |
| 9 | Reference for ω²⟨MM⟩ = ⟨JJ⟩ not yet ledgered | no equation number quoted; ledger entry before implementation (decision 9) |

## 11. Decisions asked of the author

1. **VDOS normalization** ∫ g_g dν̃ = 3 n_atoms per group (§2). Recommended: yes.
2. **Default VDOS groups:** `all` plus one per molecule species; finer MOLECULE:ELEMENT[:BONDS]
   groups only via `--vdos-group`. Recommended: yes.
3. **Max lag = half the block length** (5 ps at the default 5 blocks of 10 ps), window Hann,
   pad 4 (§4). Recommended: yes.
4. **Reported IR quantity:** α(ν̃)·n(ν̃) in cm⁻¹, classical as headline, harmonic-corrected as the
   second column, plus σ(ν̃) in S/m for the current series (§2, §6). Recommended: yes.
5. **Cross terms** aggregated into one `cross` series, not per species pair (§5). Recommended:
   yes; per-pair only if a later question needs it.
6. **`neutral_only`** off by default, added by `--neutral-only` (for electrolytes the ions are
   part of the point). Recommended: yes.
7. **Chunked reader** `read_h5md_chunks` as a new optional function in `io.py`, no spec change
   (§8). Recommended: yes.
8. **Module and CLI names:** module `ucmd_analysis/ir_vdos.py`, CLI `ucmd-analyze spectra`
   writing `<prefix>-ir.tsv` / `<prefix>-vdos.tsv`, JSON on stdout (§6, §7). Recommended: yes.
9. **Ledger first:** the literature source for the current–dipole relation (§2) goes into
   `docs/research/summary/literature.json` before the implementation PR; until then the code
   docstring cites design A8 §3. Recommended: yes.
