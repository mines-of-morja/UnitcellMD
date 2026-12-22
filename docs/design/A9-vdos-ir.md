# A9: VDOS and IR spectrum (design note for ucmd-analysis#9; draft, 2026-12-05, Jo)

- **State:** **changes made; every review point done or decided** (author review, 2026-12-14, UnitcellMD#82; the
  formulas stand). The open points were decided on 2026-12-22 under the author's delegation (below) and built in
  ucmd-analysis#17. The note follows the merged code (ucmd-analysis `main` at `e63e779`: #13, #14, #16) and, once
  ucmd-analysis#17 is merged, that pull request. Jo's answer is welcome. Where each review point stands:

  | # | Review point | State 2026-12-22 |
  |---|---|---|
  | 1 | the IR harmonic column applied the quantum correction twice | **done**: one column, classical = harmonic-corrected (decision below; ucmd-analysis#16, §2) |
  | 2 | no block-mean subtraction of the current J | **done** (ucmd-analysis#14, §3). The κ check of §5 is **automated** since 2026-12-22 (ucmd-analysis#20, §5 item 1; until then "not automated"). The same for the VDOS velocities: **decided** 2026-12-22, (2) below |
  | 3 | VDOS within < 4 GB | **done**: streamed (ucmd-analysis#14, #16); about 2.7 GB for 12.9 k atoms, extrapolated (§8) |
  | 4 | IR of a Drude package is a fixed-charge IR | **done**: stated in §2 and in the module |
  | 5 | tests and API to one record | **API done**: §3, §6 and §7 describe the code. **Tests decided** 2026-12-22, (5) below: A9.1(b) and A9.3 added, the note follows A9.2 as merged (§9) |
  | 6 | ledger the IR relation | **done**: `joll2024_eq9_ir_absorption`, `chen2008_eq1_ir_harmonic_approximation` (§2) |

  **Decided for (2), the VDOS: no mean is subtracted from the velocities either.** Decided 2026-12-22 by Claude Opus
  5.5 (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to overrule.
  - Reason: an atom's block-mean velocity is its displacement over the block divided by the block length, which is
    the diffusive signal, not drift. Subtracting it lowered g(ν̃ → 0) to 0.49–0.51 of the right value with the default
    window (Ornstein–Uhlenbeck test, ucmd-analysis#17), the same loss the review found for σ(0). A drift of the whole
    system is the barycentre's: 3 of the 3N degrees of freedom. The engine removes the total momentum at the start
    (spec run-config.md, `remove_com_every`), and momentum-conserving thermostats (Nosé–Hoover chain, CSVR) keep it
    at zero.
  - Rejected: the per-atom block mean (biases g(0)); subtracting the system's centre-of-mass velocity per frame. That
    is right as well, but under momentum-conserving dynamics it removes nothing, it changes the sum rule of §2 to
    3N − 3, and it would need the fixture of A9.1 changed. Instead `meta["barycentre_kinetic_fraction"]` reports the
    barycentre's share of the kinetic energy.
  - What would change it: a production trajectory whose barycentre share is well above the thermal 1/N (e.g. Langevin
    dynamics without `remove_com_every`). Then subtract the per-frame centre-of-mass velocity.

  **Decided for (5), the tests (§9).** Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's
  delegation of 2026-12-21; open to overrule.
  - A9.1(b), the diatomic, is **added**: ucmd-analysis#9 and A8 §7 name it. It also tests what the single-particle
    case does not: the current of a neutral molecule, q·v_r, weighted by the reduced mass. The note's (c) is corrected:
    the 1-D diatomic has one vibrational degree of freedom, so its VDOS area is 1, not n_atoms.
  - A9.3 is **added** with the draft's synthetic liquid; A8 §7 asks for "max deviation stated". The draft's pass rule,
    "within 2 combined SE at every point", is **not** used. The ionic Drude tail above 500 cm⁻¹ is a real, systematic
    difference: on a correct implementation it exceeds 2 SE at 97 % or more of the points. The pass rule is a delegated
    threshold from the data instead: max |full − neutral-only| above 500 cm⁻¹ ≤ 1 % of the neutral-only peak
    (measured 0.12–0.19 % on three seeds, 0.19 % in the test), and band areas within 2 % (A9.1's area tolerance).
    For the real electrolyte the two do not agree at high ω: PF₆⁻ has IR-active internal modes.
  - A9.2 stays as merged; the note follows it. A bent harmonic triatomic with analytic normal-mode velocities meets
    A8 §7's criterion (positions ±2 cm⁻¹, relative areas ±10 %) exactly. Integrating SPC/Fw would test an integrator
    inside the analysis tests and need the Verlet-shift correction the draft describes.
  - What would change it: a production run where the analysis and a separate integrator disagree on band positions.
    Then an integrated molecule belongs in the validation of that run, not in the unit tests.

  **Built with these (2026-12-22, ucmd-analysis#17): the ensemble and the resolution** in `meta` and both table headers
  (§6; §10 rows 4 and 8). The ensemble comes from the trajectory's `run_config_toml` (spec trajectory-h5md.md §1);
  the resolution is the full width of the lag window's main lobe, zero to zero.

  **Decided for (1) (Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19, under PyProgMo's delegation of that day; open to
  overrule): the IR has one intensity column, classical = harmonic-corrected.** The separate "harmonic" column is
  dropped, because it would repeat the same numbers. Raman keeps both columns. This refines item 2 of
  delegated-2026-12-04.md for the IR. It changes if IR intensities are compared with an experiment: then a sourced
  correction may come back as its own column.

  Originally: draft of 2026-12-05, step 1 of mines-of-morja/ucmd-analysis#9.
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

> α(ν̃)·n(ν̃) = β·S_J(ν̃)/(6 c ε₀ V)
>           = β/(3 c ε₀ V) · ∫₀^∞ ⟨J(0)·J(t)⟩ cos(ωt) dt      (design A8 §3, without its factor Q)

**Sources (ledgered 2026-12-21).** Joll et al. 2024, Eq. (9), is this relation, with Ṁ from atomic polar tensors
(ledger `joll2024_eq9_ir_absorption`); for fixed charges Ṁ = J. Chen et al. 2008, Eq. (1), arXiv version
(`chen2008_eq1_ir_harmonic_approximation`), is the same expression written with ω²⟨MM⟩_cl in Gaussian units. Both
agree with `ir_from_velocities` to rounding on a synthetic series.

**Quantum correction.** Chen et al. obtain their Eq. (1) by replacing the Kubo-transformed quantum correlation function
with the classical one, the harmonic approximation. So the expression above already is harmonic-corrected. The draft's
extra factor Q = βħω/(1−e^{−βħω}) counted it twice (4.9 at 1000 cm⁻¹ and 298 K) and is gone. n(ω) is taken constant,
so the reported quantity is α·n, not α (limit, §10).

**Units.** J in e·nm/ps; SI conversion via `constants` (J_SI per J_spec = ELEMENTARY_CHARGE_C ×
NM_IN_M / PS_IN_S). V in m³ from the mean box. α·n is reported in cm⁻¹. Derived alongside:
σ(ν̃) = β·S_J(ν̃)/(6V) in SI S/m, i.e. α·n = σ/(c ε₀); its low-frequency end is the ionic
conduction (§5).

**Drift and Drude packages (status 2026-12-22).** No mean is subtracted, neither from J nor from √m·v: a block mean
holds part of the σ(0) and of the g(0) weight (decided above). `spectra_from_h5md` reports the barycentre's share of
the kinetic energy. The trajectory of a package with Drude particles (spec 0.2.0) holds the cores only, with the
charges q′. The IR of such a run is the fixed-charge IR of those charges, not an IR that includes the Drude motion.

**Constants.** All constants the core needs already exist in `constants.py` (added on
jo/10-raman-core): `SPEED_OF_LIGHT_M_PER_S`, `PLANCK_CONSTANT_J_S`, `CM_IN_M` and
`SPEED_OF_LIGHT_CM_PER_PS`. Nothing to add.

## 3. API (as merged, ucmd-analysis `e63e779`)

Module `ucmd_analysis/ir_vdos.py`:

```python
def vdos_from_velocities(v_nm_per_ps, masses_amu, dt_ps, temperature_K, *, max_lag_ps,
                         n_blocks=5, window="hann", pad=4) -> dict
def ir_from_velocities(v_nm_per_ps, charges_e, dt_ps, temperature_K, volume_nm3, *,
                       species_atoms=None, max_lag_ps, n_blocks=5, window="hann", pad=4) -> dict
def spectra_from_h5md(path, temperature_K, *, vdos_groups=None, neutral_only=False,
                      max_lag_ps=None, n_blocks=5, window="hann", pad=4, chunk_frames=1000) -> dict
def write_tables(prefix, result) -> list[Path]
```

The first two work on arrays of shape (frames, atoms, 3); `spectra_from_h5md` reads a trajectory in chunks (§8) and
gives the same numbers.

- `max_lag_ps=None` is half the block length (§4). The array functions have no default for it.
- `vdos_groups`: a species name, or MOLECULE:ELEMENT[:BONDS] (e.g. `EC:O:1` for the carbonyl O). Default: `all` plus
  one group per molecule species.
- A trajectory without velocities raises `ValueError`. J and the VDOS need no positions and no unwrapping.
- **Mean subtraction:** none, for J and for the VDOS (§2; decided 2026-12-22).
- `vdos_from_velocities` returns `wavenumber_cm`, `vdos_per_cm` (`mean`, `sem`), `blocks`, `settings`, `notes`. The area
  is 3·n_atoms (§2).
- `ir_from_velocities` returns `wavenumber_cm`, `classical` ({series: `sigma_S_per_m`, `alpha_n_per_cm`, each with `mean`
  and `sem`}), `blocks`, `settings`, `notes`. The series are `full`, one per species, and `cross`.
- `spectra_from_h5md` returns `ir`, `vdos` ({group: ...}) and `meta`. Since 2026-12-22 `meta` also holds `ensemble`,
  `resolution_cm` and `barycentre_kinetic_fraction`, and the `settings` of both hold `resolution_cm`; since
  ucmd-analysis#20 also `kappa_check` (§5 item 1).
- `neutral_only=True` restricts the current to the neutral molecule types: `full` then *is* the neutral-only spectrum.
  The draft had it as an extra series beside `full`; comparing the two takes two calls.

**Built 2026-12-22** (ucmd-analysis#17): the ensemble and the resolution in `meta` and the table headers (§6; risks
4, 8). Not built: the system name of the draft header.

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
  1. **Free consistency check (automated since 2026-12-22; until then "not automated; compare by
     hand"):** the low-ν̃ limit of the σ(ν̃) column of `full` is the Green–Kubo κ of `green_kubo.py`
     (`onsager_green_kubo`, scaled charges) computed from the same data.
     Agreement is expected by construction and the Drude width (~1/(2πcτ), τ of order ps, mine) is
     of the order of the resolution, so the check is neither independent nor sharp — same caveat
     as A1.5 §1.

     **Automated 2026-12-22** by Claude Opus 5.5 (`claude-opus-5-5`), the author's agent
     (ucmd-analysis#20). `spectra_from_h5md` reports `meta["kappa_check"]`: σ(ν̃ = 0) of `full`; κ
     of the ionic centre-of-mass currents (`green_kubo.species_current`, scaled charges, green_kubo's
     unit chain and per-block volume); σ(0) − κ paired by block; and the ratio of the block means
     with a first-order error from the paired blocks. All use the spectrum's blocks. The IR header
     has one `# note: kappa check:` line (§6) and the CLI's JSON holds it under `meta`. There is no
     pass/fail. With `neutral_only`, or without charged species, the check says why it does not
     apply.
     - The κ integral is cut with the spectrum's own lag window, so the two are the same estimator:
       σ(0) = β/(3V)·dt·[C₀/2 + Σ_{k≥1} w_k C_k]. In the continuum this is the Green–Kubo running
       integral averaged over 0..max lag with the weight −dw/dt, (π/2L)·sin(πt/L) for Hann (mine).
       Padding does not change σ(0). `onsager_green_kubo`'s own κ is not used: its flat plateau
       window is fixed before a comparison, it wants blocks of at least 4× the lag, and it holds
       positions in memory.
     - Synthetic test (independent Ornstein–Uhlenbeck ions, ±0.8 e, next to vibrating neutral
       diatomics): κ = 5.87 ± 0.55 S/m against the exact windowed Nernst–Einstein value 5.24 S/m;
       ratio 0.9994 ± 0.0007. For monatomic ions alone the ratio is 1 to rounding.
     - **Found 2026-12-22: agreement by construction needs a long lag window** (mine). J_full − J_q is
       the time derivative of the molecular dipoles about their centres of mass. Dipoles M relaxing
       exponentially with τ ≫ max lag add about β⟨M²⟩/(3Vτ) to σ(0). Synthetic check with τ = 20 ps
       at max lag 1 ps: σ(0) − κ = 0.54 ± 0.17 S/m against 0.62 S/m predicted, ratio 1.10 ± 0.03.
       So for a polar solvent that relaxes slower than the max lag the ratio is above 1. It then
       gives the solvent's share of σ(0); it is not an error. No size is estimated for the
       electrolyte: no dielectric relaxation time is in the ledger.
  2. `neutral_only=True` replaces `full` by the current of the neutral molecule types only
     (net charge below 10⁻⁶ e): J_neutral = Σ_mol Σ_{a∈mol} q_a v_a, origin-independent per
     molecule. For a pure neutral solvent it equals the full spectrum. With ions the two should
     agree at high ω; that test is A9.3, implemented since 2026-12-22 (ucmd-analysis#17; pass rule
     in the state lines, (5), and §9). *Until 2026-12-22 this line said "that test (A9.3 of the
     draft) is not implemented (§9)"; corrected 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`),
     the author's agent.*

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
# title: IR spectrum, <T> K
# note: window=hann pad=4 n_blocks=5 block=10ps max_lag=5ps
# note: ensemble: NVT (nose-hoover-chain, tau_ps = 0.2)
# note: resolution 13.3 cm-1 (main lobe of the hann lag window, zero to zero); point spacing 0.834 cm-1 (pad 4: padding interpolates, it adds no resolution)
# note: one intensity, classical = harmonic-corrected: beta*w^2*<MM>_cl already is the quantum result in the harmonic approximation; do not multiply by x/(1-exp(-x))
# note: fixed charges, no electronic polarization: band positions are the force field's, intensities semi-quantitative
# note: constrained bonds give no bands; a strong thermostat broadens bands
# note: kappa check: sigma(0) of full <s> +/- <sem> S/m, Green-Kubo kappa <k> +/- <sem> S/m (ionic centre-of-mass currents, scaled charges, same blocks and lag window), ratio <r> +/- <sem>; same velocities, not an independent estimate; a difference comes from molecular dipoles that relax slower than the max lag
# plot: x=wavenumber_cm y=alpha_n_classical_per_cm group=series
wavenumber_cm	series	alpha_n_classical_per_cm	alpha_n_classical_per_cm_sem	sigma_S_per_m	sigma_S_per_m_sem
```

This is the header since 2026-12-22 (the ensemble line is read from the trajectory; "not recorded in the trajectory"
without a run configuration; the kappa-check line since ucmd-analysis#20, "kappa check: not applicable: ..." with
`neutral_only` or without ions). The draft also had the system name in it, and a column `alpha_n_harmonic_per_cm`,
dropped on 2026-12-19. Every row has one cell per column; `nan` means "no value" (the
sem with one block).
`<prefix>-vdos.tsv` analogously with columns `wavenumber_cm, group, vdos_per_cm, vdos_per_cm_sem`
and `# plot: x=wavenumber_cm y=vdos_per_cm group=group`. Series names: `full`, `self:<species>`,
`cross`; group names are the group specs. Numbers with enough digits for the GUI
(`%.6g`, mine).

## 7. CLI

```
ucmd-analyze spectra TRAJ.h5 --temperature-K 298.15 [--n-blocks 5]
    [--max-lag-ps 5] [--window hann|none] [--neutral-only]
    [--vdos-group EC:O:1 ...] [--chunk-frames 1000] [--out-prefix spectra]
```

As merged: `--out-prefix` is optional; without it only the JSON summary is printed (settings, series and group names,
no spectra). The draft's `--skip-ps` and `--pad` do not exist, so a segment that needs equilibration cut off must be
written as its own file. Reads velocities through the chunked reader of §8. No new dependency: NumPy/SciPy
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

**As built (2026-12-14, ucmd-analysis#14; batches and one reused tail since #16).** `spectra_from_h5md` reads the
file twice, `chunk_frames` = 1000 frames at a time. `read_h5md_chunks` yields `Trajectory` objects, so positions are
read too. Pass 1 keeps J(t) per species and (since 2026-12-22, instead of block means of √m·v) the barycentre's kinetic
energy against the total. Pass 2 builds each block's unbiased VDOS ACF from the chunks (`_StreamingAcf`, with zero
means since 2026-12-22): per group it holds only the last n_lag − 1 frames of the running block, in one
array reused from block to block, and the cross terms of a chunk with its past are one FFT cross-correlation, summed over
columns in batches of 256. The result equals `autocorrelation(x − mean)` of every block (tested for chunk sizes that
split blocks and n_lag from 1 to the block length). With the default max lag of half a block and 5 blocks the held
frames are one tenth of the series per group.

**Peak memory (2026-12-21).** Synthetic files of 25 001 frames, default settings, groups `all` and two species, peak
resident memory of the process: 201 MB with 400 atoms, 363 MB with 1200 atoms, i.e. 0.20 MB per atom. Extrapolated
linearly to 12.9 k atoms: about 2.7 GB, inside the 4 GB. Not measured on a production file. More or larger
`vdos_groups` cost at least 60 kB per atom and group (the tail).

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
  (c) VDOS of both: these 1-D fixtures have C(0) = k_B T per degree of freedom, so the
  mass-weighted area is the number of moving degrees of freedom per group, ±2 %: 1 for the
  oscillator, and 1 for the diatomic with its centre of mass at rest (one vibration; the draft
  said n_atoms, corrected 2026-12-22); 3 n_atoms for the 3-D case of §2.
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

**Tests, the record since 2026-12-22** (`tests/test_ir_vdos.py`; the differences from the list above are decided in
the state lines, (5)):

| Test | As built | Against the list above |
|---|---|---|
| A9.1 | VDOS of 8 atoms at 1000 cm⁻¹: ±1 cm⁻¹, area 3·n_atoms ±2 %; IR of one charged oscillator at 1700 cm⁻¹: ±1 cm⁻¹, area ±2 %; **diatomic** 12/16 amu, ±0.3 e, 1000 cm⁻¹: IR line ±1 cm⁻¹ and area from C_J(0) = q²k_BT/μ ±2 %, VDOS line ±1 cm⁻¹ and area 1 ±2 % (added 2026-12-22) | as listed; (c) corrected |
| A9.2 | bent harmonic triatomic with analytic velocities, against its mass-weighted Hessian: ±2 cm⁻¹, relative areas ±10 % | analytic velocities instead of an integrated SPC/Fw molecule (decided) |
| A9.3 | exact identity full = Σ self + cross per block; `neutral_only` equals a run on the neutral atoms alone; **the draft's synthetic liquid** (added 2026-12-22): max deviation above 500 cm⁻¹ stated (0.19 % of the neutral-only peak), ≤ 1 %, band areas within 2 %, ions dominant at ν̃ → 0 | pass rule changed (decided) |
| Units | σ and α·n of a known series from the constants; Nyquist and `harmonic_correction` in `tests/test_spectra.py` | none that matters |

Added since: the zero-frequency weight of J is kept; one IR column, equal to the harmonic quantum line shape; the
streamed ACF equals the in-memory one and holds one tail; g(0) of Ornstein–Uhlenbeck velocities within 5 % of the
exact ACF's (no mean subtracted); the barycentre share; the ensemble from the run configuration; the resolution in
`meta` and both headers.

## 10. Risks and limits

| # | Risk / limit | Handling |
|---|---|---|
| 1 | Fixed charges: no charge flux, no electronic polarization; intensities semi-quantitative at best; band positions are the force field's, not DFT | printed in the table notes (A8 §3); no intensity claims beyond A9.2-style relative areas |
| 2 | n(ω) constant; the reported quantity is α·n | stated in output and header; a table of n(ω) is future work, not A9 |
| 3 | Constrained bonds give no bands (A8 §4: no constraints on bonds whose bands are wanted; flexible X–H per ADR 0020) | the run protocol owns this; the note repeats it in the table header |
| 4 | Thermostat broadening: a strong thermostat damps and widens bands (A8 §4, D1) | recommend NVE, or a weakly coupled NVT, for the segment; the ensemble with the thermostat kind and coupling (τ or friction) is in `meta` and the headers since 2026-12-22 |
| 5 | Resolution set by the 5 ps max lag (~13 cm⁻¹ full width with Hann); narrow bands unresolved; above ~1500 cm⁻¹ the production lines carry the Verlet shift (+7 cm⁻¹ at 1700 cm⁻¹ at 1 fs, mine) | stated; the production protocol is 1 fs flexible (ADR 0020); a longer segment is the delegated-2026-12-04 item-4 decision, not this note's |
| 6 | Cross terms noisy and possibly negative | reported, never dropped; the identity full = Σ self + cross is a per-block check |
| 7 | σ(ω→0) check vs `green_kubo` κ is coarse (Drude width ~ resolution) and not independent (same current); since 2026-12-22 also known: dipoles relaxing slower than the max lag add to σ(0) (§5 item 1) | reported as consistency, with the A1.5 §1 caveat; **automated** 2026-12-22 (ucmd-analysis#20): `meta["kappa_check"]` and one IR header line, ratio and paired difference with block errors, no pass/fail (until then compared by hand) |
| 8 | Padding mistaken for resolution | the header prints block length, max lag and, since 2026-12-22, the resolution (lag-window main lobe, zero to zero) next to the padded point spacing, named as interpolation |
| 9 | Reference for the IR relation | ledgered 2026-12-21 (§2); Chen 2008 was read as arXiv version, not the version of record |

## 11. Decisions asked of the author

1. **VDOS normalization** ∫ g_g dν̃ = 3 n_atoms per group (§2). Recommended: yes.
2. **Default VDOS groups:** `all` plus one per molecule species; finer MOLECULE:ELEMENT[:BONDS]
   groups only via `--vdos-group`. Recommended: yes.
3. **Max lag = half the block length** (5 ps at the default 5 blocks of 10 ps), window Hann,
   pad 4 (§4). Recommended: yes.
4. **Reported IR quantity:** α(ν̃)·n(ν̃) in cm⁻¹, one column, classical = harmonic-corrected (decided
   2026-12-19; the draft asked for two), plus σ(ν̃) in S/m for the current series (§2, §6). Recommended: yes.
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
   docstring cites design A8 §3. Recommended: yes. *Done late: the code was merged 2026-12-12, the entries
   were added 2026-12-21.*
