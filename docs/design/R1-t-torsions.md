# R1-t: QM torsions for EMC and DMC, and the diagnostic M1-t (design)

- **Status:** proposal, 2026-12-30. Tools only: no scan has run beyond a smoke test, no torsion value is fitted, no
  template or package is changed. Every QM level, grid, weight and band below is **proposed, pending the author**; the
  defaults sit in two config files that say so (`tools/qm/torsion_scans.toml`, `tools/ffcheck/torsion_fit.toml`).
- **Why:** M1 misses the QM conformer gaps of EMC and DMC by 6–16 kJ/mol, mostly through the C–O–C–O torsion
  (`studies/2026-12-21_m1-conformers-qm`, reading B). F2 of [forcefield-iteration.md §7](forcefield-iteration.md) adds R1-t
  only if R1 fails the same check; §8 lists "a torsion-scan tool" as missing. M1-t (M1 with QM torsions) is a diagnostic
  beside the frozen M1, proposed by proposal E of 2026-12-22 (written by an agent; this design checks its claims against
  the repo). Running M1-t before R1's conformer check is outside F2's order and needs the author's yes.
- **No ADR, no spec change:** ADR 0027 a) allows QM-derived parameters. `spec/system-package.md` §5.3 has `opls-fourier`,
  and several terms on the same atoms add up.

## 1. Which dihedrals

Heavy-atom dihedrals of the rotatable bonds, as `tools/qm/pol_r1_common.carbonate_dihedrals` returns them (atom names of
the builder templates and of `tools/qm/results/r1_minima_*.json`):

| scan | atoms | background (QM-lowest) | values in the background |
|---|---|---|---|
| `EMC-phi_me` | O02–C00–O03–C04 | cc-g | φ_Me −0.2°, φ_Et 1.6°, χ 81.4° |
| `EMC-phi_et` | O02–C00–O01–C05 | cc-g | |
| `EMC-chi` | C00–O01–C05–C06 | cc-g (both sides cis) | |
| `DMC-phi` | O02–C00–O03–C04 | cis-cis | −0.1°, 0.1° |
| `EMC-rotor` (check, not fitted) | H07–C06–C05–O01 | cc-g | |

DMC's other side (O02–C00–O01–C05) is topologically equivalent; the scan tool checks this and scans one side only.

**Refitted terms** (the fit's removal rule): every template dihedral whose central bond is the central bond of a
refitted quadruple and whose two end atoms are heavy. For EMC these are the 5 terms C04–O03–C00–O01, C04–O03–C00–O02,
C05–O01–C00–O02, C05–O01–C00–O03 (LigParGen's two terms per C–O bond) and C06–C05–O01–C00 (χ); for DMC the 4 terms of
its two C–O bonds. The H-ended terms on the same bonds (H–C–O–C) stay, as do H–C–C–O and H–C–C–H.

## 2. QM levels and the scan protocol (`tools/qm/torsion_scan.py`)

- **Levels: exactly r1_minima's** (`pol_r1_monomer.py`, POL-R1 Q1). Geometry B3LYP5-D3(BJ)/def2-SVP; energy
  M06-2X/aug-cc-pVTZ, (99, 590) grid, `SCF_TIGHT`. The backend reuses `pol_r1_monomer`'s functions, so the end points of a
  scan must reproduce r1_minima's gaps: a built-in check (§2.4).
- **Relaxed scans:** the scanned dihedral is held with optking's `frozen_dihedral` (optking 0.5.0 in
  `ucmd-psi4:1.9.1-d3`; checked 2026-12-22); everything else is optimized. A rigid scan would put bond and angle strain into
  the barrier. After each optimization the tool checks that the dihedral stayed at its grid value (0.05°) and stops
  otherwise.
- **Grid:** 0–180° in 15° steps, 13 points (proposal E). −φ is the mirror image of φ only if every other heavy-atom
  dihedral of the background is planar (0° or 180°). The tool records this per scan (`mirror`): it holds for
  `DMC-phi` and `EMC-chi`, **not for `EMC-phi_me` and `EMC-phi_et` on cc-g** (χ = 81°): there, +φ and −φ are different
  conformers. Q2 asks for the full circle or another background; a grid of −165…180° is one config change.
- **Chains:** the primary chains start at the grid point nearest the background's own value and go outwards (up to the
  end of the grid, then down to its start). Each point starts from the previous optimized geometry, turned to the next
  grid value with `set_dihedral`.
- **Hysteresis (χ, per config):** every point is visited again from the other side: from the upper end down, and from
  the lower end up, each chain starting from the primary chain's end geometry. The two are compared at the geometry
  level (B3LYP); a difference above 1 kJ/mol, or a heavy-atom dihedral that differs by more than 30° (conformers.py's
  "lost" rule), flags a jump into another basin. Single points on the check chain are off by default (Q2).
- **Methyl rotor:** one check scan, 0–120°, 9 points, reported only.
- **Resume and provenance:** one JSON per scan, saved after every optimization and every single point; a rerun skips what
  is stored and refuses a file whose scan definition (atoms, grid, levels, background and its file hash) differs. Each run
  appends provenance as `pol_r1_monomer.py` does (Psi4 version, image and image ID, git head and dirty state, threads,
  host, argv, start time, wall time). Level overrides (`--geom-level`, `--energy-level`) mark the file `smoke`.

### 2.4 Report (host)

`torsion_scan.py report FILE…` prints the profile at both levels relative to the background minimum of r1_minima, the
hysteresis per point, and the **end-point check**: a scan point whose heavy-atom dihedrals all lie within 5° of an r1_minima
conformer must reproduce that conformer's gap within 0.5 kJ/mol (proposal E, step 2; proposed band). With the grid above
these are DMC cis-trans (φ = 180°), EMC ct-methyl-trans-g, cc-t and, 2.4° off its minimum, tc-ethyl-trans-g.

### 2.5 Cost (estimate, from r1_minima's timings on 12 threads)

Constrained optimization about 1 min per point (r1_minima: 49–63 s per free optimization). M06-2X/aug-cc-pVTZ single point
2.5–3.5 min on DMC and 4–6 min on EMC (one seventh of the descriptor step: 1054–1171 s and 1781–2142 s for 7 SCFs and MBIS).
- DMC step 1 (geometry level only, 13 points): about 15 min.
- DMC with single points: about 1 h. EMC: 3 × 13 points with single points, 13 check optimizations, 9 rotor points:
  about 5 h. **All: about 6 h wall, about 70 core-h,** CPU queue.

## 3. The fit (`tools/ffcheck/torsion_fit.py`)

- **Target:** E_QM − E_rest, with E_rest the **target model's** full MM energy with the refitted terms removed: bonds,
  angles, impropers, the kept torsions, LJ and Coulomb 1-4 with the model's scales (0.5/0.5 for M1 and R1), 1-5 and beyond
  in full, and the model's charges (M1: 1.14·CM1A-LBCC; R1: RESP q′ plus Drudes relaxed at each geometry).
- **Form:** per parameter set, `opls-fourier` V1–V3 (V4 = 0), summed over the quadruples of the set; one offset per scan.
  Weighted linear least squares. Defaults (proposed): one set per refitted bond (EMC φ_Me, φ_Et, χ; DMC one set for both
  sides); weight 1 up to 25 kJ/mol above the lowest QM point of the molecule, 0.5 above. A set name shared by two molecules
  makes a joint fit (Q3: EMC's methyl side with DMC).
- **MM geometries:** E_rest is taken at MM-relaxed geometries, not at the raw QM ones (there, the MM's own r₀ and θ₀ ≠
  B3LYP would enter the residual). Each QM point is relaxed in the model *rest + current fitted terms*, with a harmonic
  restraint (k = 10⁵ kJ mol⁻¹ rad⁻², numerical) on one heavy-atom dihedral per rotatable bond, at the QM value; the
  restraint energy is not part of E_rest. Relaxation and fit alternate from V = 0 until no V_n changes by more than
  0.01 kJ/mol (proposal E). Restraining one quadruple per bond, not every heavy-atom dihedral, leaves the planarity of
  the carbonate C to the MM (a choice of mine; `restrain = "all-heavy"` gives E's literal reading).
- **Output:** one JSON per molecule set and target model: atom-name quadruples, form, V_n; the removed terms; the offsets;
  RMSE (all points, and below 25 kJ/mol) and the per-point residuals; the iterations; the sha256 of every scan file and of
  the target's `system.json`; the charge source, the 1-4 scales, weights, restraint and tolerance; OpenMM version and git
  head. **Fitted values are run data: they are written outside git, never into templates.**
- **Tests (proposal E):** (1) a synthetic profile, E_rest plus known V_n, is recovered to 10⁻⁶ kJ/mol, at fixed and at
  relaxed geometries; (2) a constant shift of E_QM, also a different one per scan, leaves the V_n unchanged; (3) after a
  change of the 1-4 scales or the charges, the fit recovers the known V_n only with the changed package as target and
  misses them with the unchanged one, which proves that the target's own 1-4 terms are subtracted; (4) DMC fitted with
  one set per side comes out symmetric. Further: the removal rule on EMC and DMC; the opls-fourier basis against OpenMM;
  the applied package's energy equals E_rest plus the fitted terms.
- **R1 (Drude) hook:** the fit sees the model only through a `RestModel` (energy at a geometry; relaxation under dihedral
  restraints with extra torsion terms). `FixedChargeRest` implements it with `tools/oracle`. A package with
  `forcefield.drude` is refused with a pointer to the Drude gas-phase evaluator being built on branch
  `claude/fix-cohesion-step0`; plugging that evaluator in is one class. The R1-t fit also waits for R1's `params.json`.

## 4. Gate 1 and M1-t packages

- **Gate 1:** `torsion_fit.py apply` writes the target package with the refitted terms replaced (§5's transform); then
  `studies/2026-12-21_m1-conformers-qm/conformers.py` on it gives the 7 gaps. Pass: every gap within 4.2 kJ/mol (scorecard
  band, decided) and every conformer kept; profile RMSE ≤ 1 kJ/mol below 25 kJ/mol (proposed). EMC ct-methyl-trans-t and
  tc-ethyl-trans-t are held out (two dihedrals away from every scan background); they test the φ–χ coupling that 1D scans
  miss.
- **M1-t packages as a study transform,** like SC-7's `make_packages.py`: a study script calls
  `torsion_fit.apply_torsions(system_doc, fit)` on the M1 package (e.g. SC-7's `emc_e100` liquid and its gas copy). It
  drops the removed terms of that molecule type, adds the fitted `opls-fourier` terms by atom name, and appends to
  `provenance.transforms` a record with the fit file's sha256, the target package hash and the list of replaced terms.
  The builder and its templates stay unchanged. R1-t would instead get an optional `dihedrals` section in the `qm-pol`
  parameter file (builder work, later, with its own tests).

## 5. Questions for the author (from proposal E §5, plus Q2's grid)

1. **M1-t now, or after R1's conformer check (F2)?** Recommended: the QM scans now (CPU only; R1-t and AI-2 stage b reuse
   them), M1-t on the GPU in a gap (about 3 GPU h, up to 8 with η).
2. **QM level and grid:** r1_minima's levels as above? Add DF-MP2/aug-cc-pVTZ at the minima and barrier tops (cost not
   measured)? φ_Me and φ_Et on cc-g are not mirror-symmetric: scan −165…180° (+12 points each, about +2 h), use cc-t as
   their background (planar, 0.16 kJ/mol above cc-g), or keep 0–180°? Single points on the χ check chain (+13, about 1 h)?
3. **Fit choices:** one V1–V3 set per C–O bond replacing both LigParGen terms; EMC's methyl side shared with DMC or not
   (default: not); weights (full to 25 kJ/mol, half above); the MM-relaxed iteration; one restraint per bond or all
   heavy-atom dihedrals.
4. **Bands:** profile RMSE ≤ 1 kJ/mol below 25 kJ/mol beside the 4.2 kJ/mol gap band; the end-point band 0.5 kJ/mol.
5. **cis/trans in the liquid:** keep the start box all-cis (proposed), or seed it with QM's fraction?
6. **Methyl rotor:** check only (proposed), or fit it too?
