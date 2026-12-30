# Force-field checks against quantum chemistry (layer 0)

Validation only, like `tools/oracle`, whose OpenMM translation of a package it uses. Nothing in
the components imports it. Plan: [forcefield-strategy.md](../../docs/research/forcefield-strategy.md),
layer 0.

```sh
tools/ffcheck/build_packages.sh OUTDIR                     # Li⁺ + PF₆⁻ + one solvent, M0 and M1
cd OUTDIR && ../tools/oracle/.venv/bin/python ../tools/ffcheck/li_binding.py *.ucsys > binding.json
tools/oracle/.venv/bin/python -m pytest tools/ffcheck      # tests (oracle venv: OpenMM, numpy, scipy, pytest)
```

## `li_binding.py`: gas-phase Li⁺–solvent binding energies

- **Definition:** E_bind = E(Li⁺·S, minimized) − E(S, minimized), with Li⁺ and S in vacuum and
  flexible. No cutoff, OpenMM Reference platform. The PF₆⁻ in the package is only there for
  neutrality; its charges and LJ ε are set to zero. For the reference energy, Li⁺ is decoupled the
  same way, so the minimizer cannot drift it.
- **Starts:** 0.2 nm out from every O along its bonds, and between pairs of ether O. The lowest
  minimum is reported, plus the lowest with the carbonyl O nearest.
- **Tests** (`test_li_binding.py`):
  - Coulomb constant against spec/units.md;
  - two unit charges at 1 nm;
  - an ion pair with LJ against the exact 1D minimum (energy to 1e-4 kJ/mol);
  - decoupled atoms change nothing;
  - the Li-charge override.

## Result, 2026-11-20

Reference: Olguin, Borodin, Ganesh, Kent, Allen, Henderson, *Phys. Chem. Chem. Phys.* 18, 164
(2016), doi:10.1039/C5CP05121E, Table 1. Numbers read from the DOE public-access manuscript
(OSTI 1238740); check them against the published table before citing them in a paper. The paper
covers EC and DMC, not EMC or PC. All values are kcal/mol, Li⁺ bound to the carbonyl O, with DMC
in its cis-cis conformer (also ours).

| | Li⁺–EC | Li⁺–DMC | Li⁺–EMC | Li⁺–PC | ΔE(EC − DMC) | ΔE(EC − EMC) |
|---|---|---|---|---|---|---|
| G4 (Olguin Table 1) | −48.1 | −41.9 | — | — | **−6.2** | — |
| range of the 11 QM methods in Table 1 | | | | | −5.5 … −7.2 | — |
| MP2/aug-cc-pVTZ, ours (`../qm`, 2026-11-21) | −48.15 | −41.27 | −41.92 | −49.86 | −6.89 | **−6.24** |
| **M0** (LigParGen EC), q_Li = 1 | −29.76 | −29.86 | −30.60 | −30.72 | **+0.10** | +0.84 |
| **M1** (OPLS-AA EC), q_Li = 1 | −31.84 | −29.86 (M0) | −30.60 (M0) | — | **−1.99** | −1.24 |
| M0, q_Li = 0.75 | −21.54 | −21.24 | −21.78 | −22.24 | −0.31 | +0.24 |
| M1, q_Li = 0.75 | −22.97 | −21.24 (M0) | −21.78 (M0) | — | −1.73 | −1.19 |

Li–O distances are 0.194–0.204 nm in all force-field cases (`results/li_binding_2026-11-20.json`);
MP2/aug-cc-pVTZ gives 0.175–0.176 nm.

**Reading:**
1. **Every fixed-charge model under-binds Li⁺ by 12–18 kcal/mol in vacuum.** This is the
   induction energy that a non-polarizable model lacks. It is common to all solvents. In the
   liquid, much of it is a many-body effect that ζ and the fitted charges are meant to absorb, so
   the absolute numbers are not the target.
2. **The difference between solvents decides the preference.** All QM methods put EC 5.5–7.2
   kcal/mol below DMC. M0 has no difference at all (+0.1); its EC is even slightly weaker than
   EMC. This is the gas-phase counterpart of the EC depletion in A4.
3. **M1 gets the sign right but recovers only about a third** (−2.0 of −6.2 kcal/mol). Against
   EMC, the cosolvent of the target electrolyte, it is a fifth: −1.24 of −6.24 kcal/mol (our
   MP2/aug-cc-pVTZ; EMC is not in Olguin's table, so this QM number is ours, at the level that
   reproduces Olguin for EC and DMC to 0.35 kcal/mol). Changing
   the EC charges alone is therefore probably not enough. The rest has to come from terms a
   fixed-charge model lacks (induction, charge transfer), or from a pair-specific Li⁺–O term
   fitted to these curves.
4. **The gas phase overstates the preference.** In Olguin's implicit-solvent calculations, the
   DMC-containing solvates gain relative to the EC ones, more so at high ε. In their BOMD at low
   salt concentration, the condensed-phase result is only a slight EC preference. This test
   checks the potential, not the shell composition. Whether M1's −2 kcal/mol is enough in the
   liquid, the M1 run of `studies/2026-11-20_li-preference-m1` shows.

## `li_binding_drude.py`: the Drude diagnostic (M4-0, 2026-12-04)

Design and acceptance, fixed before the run: [docs/design/M4-drude-diagnostic.md](../../docs/design/M4-drude-diagnostic.md).
A diagnostic of the transcribed OPLS&Pol model (Wang & Wu, npj Comput. Mater. 12, 248 (2026), SI Tables 7–10 and
Fig. 2, `docs/research/opls-pol/`), not a model for any study. Bonded terms are our package's; charges q', polarizabilities,
Drude set-up (K_D, Thole a = 2.6 on all Drude pairs, Tang–Toennies for Li⁺) and the LJ table are the paper's.

```sh
tools/ffcheck/build_packages.sh OUT                                   # as for li_binding.py
tools/oracle/.venv/bin/python tools/ffcheck/li_binding_drude.py OUT/m1_EC.ucsys OUT/m0_EMC.ucsys OUT/m0_DMC.ucsys \
    [--no-drude] [--lj paper|li|package] [--charges paper|package] [--q-li Q] [--exclusion exclude|screened] [--no-tt]
FFCHECK_PACKAGES=OUT tools/oracle/.venv/bin/python -m pytest tools/ffcheck   # the last test needs the packages
```

Tests (22 with the old ones): printed equations (SI 15, 17, 20–24) against the implementation; the undamped limit is
plain Coulomb of the split charges; one Drude atom's induction energy against −½ k_e α q²/R⁴ (this fixes the unit of
q_D); the spring against OpenMM's `DrudeForce`; finite-difference forces of the assembled system (both exclusion readings);
the graph labels; and the fixed-charge path against `li_binding.py` (identical to 2e-3 kcal/mol).

### Result (all kcal/mol, Li⁺ on the carbonyl O, relaxed complexes and molecules, OpenMM Reference, results in
`results/li_binding_drude_2026-12-06.json`)

*Corrected 2026-12-06* (second reading of the SI, `docs/research/opls-pol/second-reading.md`): SI Fig. 1 labels EMC's
O-CH₃ hydrogens H43 and the ethyl CH₃ hydrogens H42; `label_atoms` had them the other way round. Only the EMC rows with
the paper's charges q' change (lines 3–6). The first run is `results/li_binding_drude_2026-12-04.json`; its EMC values
were −40.56, −44.40, −46.62 and −6.3 × 10⁶, and every other value is reproduced to the printed digit.

| | EC | EMC | DMC | EC − EMC | Li–O (Å) |
|---|---|---|---|---|---|
| MP2/aug-cc-pVTZ, ours (`../qm`) | −48.15 | −41.92 | −41.27 | −6.24 | 1.76 |
| paper, M06-2X/def2-TZVP (SI Fig. 5) | −50.85 | −45.42 | −44.75 | −5.43 | 1.72 |
| paper, fixed charge RESP (DFT + SI Fig. 6b) | −53.17 | −41.74 | −39.21 | −11.43 | |
| (1) our M0/M1 charges and LJ, no Drude (= `li_binding.py`) | −31.84 | −30.60 | −29.86 | −1.24 | 1.94–1.97 |
| (2) our charges, **paper LJ** (Li⁺ σ 1.506 Å, ε 0.165) | −38.04 | −37.86 | −37.03 | −0.18 | 1.75–1.77 |
| (3) **paper q'**, paper LJ, no Drude | −53.13 | −40.36 | −37.80 | −12.76 | 1.73–1.74 |
| (4) (3) + Drude, literal Eq. 19–24 (`exclude`) | **−56.67** | **−44.23** | **−41.73** | **−12.44** | 1.73–1.74 |
| (5) (3) + Drude, Thole on excluded pairs too (`screened`) | −59.47 | −46.46 | −43.86 | −13.01 | 1.74–1.75 |
| (6) (4) without the Tang–Toennies term | −83.7 | −1.1 × 10⁵ | −2.4 × 10⁴ | | collapse |

**Reading:**
1. **Reproduction (publication rule 4):** line (3) is the paper's own fixed-charge RESP model, and it reproduces the paper's
   numbers to 0.04 (EC), 1.4 (EMC) and 1.4 (DMC) kcal/mol. Our assembly (charges, atom mapping, LJ table, our bonded terms) therefore
   matches theirs. The SI shows no gas-phase E_bind of OPLS&Pol itself, so lines (4) and (5) have no published number to meet.
2. **The Drude layer adds 3.5, 3.9, 3.9 kcal/mol (literal reading) or 6.3, 6.1, 6.1 (Thole on excluded pairs)**, nearly the
   same for the three solvents. Polarization as parametrized here does not separate EC from EMC.
3. **Where the 12–18 kcal/mol gap of our fixed-charge models goes:** about 6 from the Li⁺ LJ alone (1 → 2), 15 more for EC but only
   2.5 for EMC and 1 for DMC from the RESP charges (2 → 3), and 3.5–6 from the Drude oscillators (3 → 4/5). The solvent
   discrimination (EC − EMC: −0.2 → −12.8) comes with the **charges**, not with the Drude particles.
4. **Against the acceptance of the design (§6, fixed before the run):** EMC (+2.3) and DMC (+0.5) are within 5 kcal/mol of our MP2;
   EC is 8.5 too strong, and EC − EMC is −12.4 against −6.24 (limit ±2). So **not a pass**; by the design's wording this is
   "partial": the under-binding is gone and the model overshoots for EC. The gas phase overstates the EC preference (Olguin 2016),
   which the paper compensates in the liquid with the pair-specific K_LJ; none of that is tested here.
5. **Tang–Toennies is needed:** without it the Li⁺ polarization collapses onto an O (line 6).

**Limits:** bonded terms are LigParGen/Caleman OPLS-AA, not the paper's (its SI shows them as images only); the EMC
atom mapping (O42/O43, C42/C43/C44, H41–H43) follows SI Fig. 1 (it does not change LJ: equal types). With it, the
fixed-charge EMC dipole of the relaxed molecule is 0.63 D, against 0.92 D with the old H labels and 0.98 ± 0.29 D in SI
Table 9 (a mean over structures, not this conformer); see the second-reading note. The LJ values were read by eye from an
image (SI Fig. 2), twice and independently (2026-12-04, 2026-12-06); the SI does not say whether LAMMPS applies Thole to
1-2/1-3 pairs, hence lines (4) and (5); Li–O distances are 0.01 Å longer than the paper's DFT (1.72) and 0.02 Å shorter than our MP2 (1.76).
One minimum per start set (as `li_binding.py`), conformers of EMC/DMC as in the packages. The Reference platform only; the GPU
check of `docs/research/polarizable-sources.md` §4 is not done. A combination of our charges with the paper's
Drude set-up (also run: EC −42.3, EMC −49.5, DMC −42.0) is not meaningful: q' of the Drude model is a different partition of the charge.

**Li⁺ LJ alone (2026-12-05, `--charges package --no-drude --lj li`, our charges and solvent LJ, only the Li⁺ σ, ε replaced by the paper's):**

| | EC | EMC | DMC | EC − EMC | Li–O EC / EMC (Å) |
|---|---|---|---|---|---|
| q_Li = 1, package Li⁺ LJ | −31.84 | −30.60 | −29.86 | −1.24 | 1.97 / 1.94 |
| q_Li = 1, paper Li⁺ LJ | −38.07 | −37.86 | −37.03 | −0.21 | 1.77 / 1.75 |
| q_Li = 0.75, package Li⁺ LJ | −22.97 | −21.78 | −21.24 | −1.19 | 2.02 / 1.99 |
| q_Li = 0.75, paper Li⁺ LJ | −27.70 | −27.27 | −26.66 | −0.43 | 1.81 / 1.79 |

The Li⁺ LJ moves the distance to the QM value (1.76 Å) and adds 5–6 kcal/mol; it does not help the EC − EMC difference. See `docs/design/IM-A0-li-lj-and-charges.md`.

## `li_pair_fit.py` (A0.1 map, R4 fits; ADR 0027 draft)

> **2026-12-22:** [ADR 0027](../../docs/decisions/0027-ab-initio-first.md) is no longer a draft: it was accepted as
> amended on 2026-12-19. Its R4 is now AB-4. R1's Li⁺ pair terms are fitted in
> [POL-R1](../../docs/design/POL-R1-qm-inputs.md) §3 to the five QM curves, and `li_pair_fit.py` stays a fixed-charge
> diagnostic (ADR 0027, roadmap). The text below is unchanged.

The A0.1 Li⁺ LJ sensitivity map of [IM-A0](../../docs/design/IM-A0-li-lj-and-charges.md) §4 and the two R4 fits of ADR
0027 (ab-initio-first, draft): (A) one Li⁺ (σ, ε) for all solvents, (B) one Li⁺–O(carbonyl) (σ, ε) pair per solvent,
applied as an ADR 0015 pair override. Targets are the MP2/aug-cc-pVTZ binding energies and Li–O distances of `tools/qm`,
q_Li = 1, Li⁺ on the carbonyl O. Weights (our choice, not from the literature): 1 kcal/mol of binding energy counts as
0.02 Å of Li–O. Results: `results/li_pair_fit.json` (provenance paths repo-relative, packages identified by hash).

```sh
cd tools/ffcheck
../oracle/.venv/bin/python li_pair_fit.py out/m0_EC.ucsys out/m0_EMC.ucsys out/m0_DMC.ucsys out/m0_PC.ucsys \
    [--qm ../qm/results/li_binding_mp2_aug-cc-pvtz.json] [--map-only] --out results/li_pair_fit.json
```

**Packing deviation:** the packages in `out/` were built with the builder's insertion packer
(`[packing] method = "insertion"`, tolerance 0.2 nm), not with packmol as `build_packages.sh` does it. At the package's
Jensen–Jorgensen point the map reproduces the M0 binding energies of the table above to 0.001 kcal/mol (EC −29.757,
EMC −30.601, DMC −29.856, PC −30.717), so the packer is immaterial for these one-molecule gas-phase systems. `out/` is
git-ignored.

### A0.1 map (223 (σ, ε) points per solvent and q_Li: a 17 × 13 grid plus the two cited Li⁺ LJ points)

"In band" = Li–O at the QM distance ± 0.02 Å. EC − EMC on the points where EC or EMC is in band:

| q_Li | EC | EMC | DMC | PC | common points | EC − EMC on band points (kcal/mol) | QM |
|---|---|---|---|---|---|---|---|
| 1.00 | 10/223 | 12/223 | 11/223 | 9/223 | none | +2.37 … +3.17 | −6.24 |
| 0.75 | 10/223 | 10/223 | 9/223 | 9/223 | none | +1.66 … +2.25 | −6.24 |

### Fit A: one Li⁺ (σ, ε) for all solvents (ε bounded to the map range, ≤ 2 kJ/mol)

σ = 0.1284 nm, ε = 1.9986 kJ/mol (0.478 kcal/mol), weighted cost 139.09. E_bind in kcal/mol, Li–O in Å:

| | E_bind | QM | ΔE | Li–O | QM | Δr |
|---|---|---|---|---|---|---|
| EC | −37.75 | −48.15 | +10.40 | 1.713 | 1.762 | −0.049 |
| EMC | −41.28 | −41.92 | +0.64 | 1.671 | 1.754 | −0.084 |
| DMC | −40.41 | −41.27 | +0.86 | 1.672 | 1.758 | −0.086 |
| PC | −38.86 | −49.86 | +11.00 | 1.710 | 1.758 | −0.048 |
| EC − EMC | +3.53 | −6.24 | | | | |

### Fit B: one Li⁺–O(carbonyl) pair per solvent (ADR 0015 override; ε open to 100 kJ/mol)

| | σ (nm) | ε (kJ/mol) | ε (kcal/mol) | override types |
|---|---|---|---|---|
| EC | 0.1646 | 41.50 | 9.92 | Li.Li – EC.opls_801 |
| EMC | 0.1765 | 11.35 | 2.71 | Li.Li – EMC.opls_802 |
| DMC | 0.1760 | 12.20 | 2.92 | Li.Li – DMC.opls_802 |
| PC | 0.1641 | 43.68 | 10.44 | Li.Li – PC.opls_805 |

All residuals are 0 by construction: two parameters meet two targets per solvent. It interpolates; it does not transfer.

**Reading:**
1. **No single Li⁺ LJ puts all four solvents on the QM distance at once** (no common band point at either q_Li), and
   wherever the distance is right, EC − EMC is +1.7 to +3.2 kcal/mol against QM −6.24 — the wrong sign. The Li⁺ LJ alone
   cannot create the EC preference. This is the M4-0 finding again: the discrimination sits in the solvent charges.
2. **Fit A has no interior optimum.** The cost falls monotonically with ε; the fit stops at the ε ceiling of the map
   range (1.9986 of 2.0 kJ/mol). Even there it meets only EMC and DMC; EC and PC stay 10–11 kcal/mol too weak, all
   distances are 0.05–0.09 Å too short, and EC − EMC keeps the wrong sign (+3.53).
3. **Fit B's ε is not physical.** The cyclic carbonates need ε ≈ 41–44 kJ/mol (≈ 10 kcal/mol), about 60× the largest
   cited Li⁺ ε (Wang & Wu 0.69 kJ/mol). A pair term that strong is not a dispersion correction; it absorbs the induction
   energy the fixed charges miss. Under ADR 0027 this points to polarization (R6), not to pair overrides.

Tests (`test_li_pair_fit.py`): the fit recovers a known (σ, ε); an override set to the combination rule changes nothing,
also with a decoupled atom present; the override's minimum is the exact 1D pair minimum; the weights and units; the QM
file parsing.

## `li_lj_map.py`: the Li⁺ (σ, ε) sensitivity map (A0.1, 2026-12-05)

Step A0.1 of [docs/design/IM-A0-li-lj-and-charges.md](../../docs/design/IM-A0-li-lj-and-charges.md) (issue #25). **A map, not a
fit: no parameter is chosen.** Same model as the "Li⁺ LJ alone" table above: our charges, solvent LJ and bonded terms, fixed
charges; only the Li⁺ σ and ε change (geometric mixing as in the package). Grid: σ 0.12–0.30 nm in steps of 0.01, ε 0.002–0.8
kJ/mol in 16 logarithmic steps, q_Li = 1 and 0.75, for EC (M1), EMC and DMC (M0): 1824 points, plus the two cited sets.

```sh
tools/ffcheck/build_packages.sh OUT
nice tools/oracle/.venv/bin/python tools/ffcheck/li_lj_map.py OUT/m1_EC.ucsys OUT/m0_EMC.ucsys OUT/m0_DMC.ucsys \
    --out tools/ffcheck/results/li_lj_map_2026-12-05.json --jobs 4                      # 4 min on 4 cores
ucmd-builder/.venv/bin/python tools/ffcheck/li_lj_map_plot.py tools/ffcheck/results/li_lj_map_2026-12-05.{json,png}
FFCHECK_PACKAGES=OUT tools/oracle/.venv/bin/python -m pytest tools/ffcheck              # 33 tests
```

Tests (`test_li_lj_map.py`): the grid is the issue's; the crossing and band interpolation on a synthetic linear map with a
known answer; the four cited corners against the table above to 0.01 kcal/mol (they agree to the printed digit); a grid point
at the package's own Li⁺ LJ against the package run (1e-6). Results: `results/li_lj_map_2026-12-05.json` (per point E_bind and
Li–O with Li⁺ on the carbonyl O; for all 1824 points that is also the lowest minimum of all starts), figure
`results/li_lj_map_2026-12-05.png`.

![Li⁺ LJ sensitivity map](results/li_lj_map_2026-12-05.png)

**Along the line where Li–O(EC) = 1.76 Å** (σ interpolated at each ε; kcal/mol):

| q_Li | σ at ε = 0.002 → 0.8 kJ/mol | E_bind EC | E_bind EMC | E_bind DMC | EC − EMC | EC − DMC | Li–O EMC, DMC (Å) |
|---|---|---|---|---|---|---|---|
| 1 | 0.236 → 0.147 nm | −37.5 … −38.4 | −37.3 … −38.3 | −36.5 … −37.5 | −0.14 … −0.15 | −0.98 | 1.73–1.74 |
| 0.75 | 0.225 → 0.141 nm | −28.1 … −29.0 | −27.9 … −28.8 | −27.3 … −28.1 | −0.19 … −0.21 | −0.83 | 1.73–1.74 |
| MP2/aug-cc-pVTZ | | −48.15 | −41.92 | −41.27 | −6.24 | −6.89 | 1.75–1.76 |

**Reading:**
1. **The region that puts Li–O at 1.76 ± 0.02 Å is a narrow line, not an area.** At fixed ε the band is 0.006–0.010 nm wide in
   σ. Along it, √ε_Li σ_Li⁶ changes by a factor of 1.2 at most while ε changes 400-fold: at this distance Li–O is set by the Li–O repulsion
   coefficient (with geometric mixing C₁₂ ∝ √ε_Li σ_Li⁶). The gas-phase distance therefore fixes one combination of the two
   numbers, not both. The paper's Li⁺ (σ 1.506 Å, ε 0.165 kcal/mol) lies on the line (EC 1.77 Å); the package's JJ06 (σ 0.287 nm,
   ε 0.0021 kJ/mol) is far off it (1.97 Å).
2. **No point on the line moves EC − EMC.** It stays at −0.14 … −0.15 kcal/mol (q_Li = 1) and −0.19 … −0.21 (0.75), against
   −6.24 from MP2. E_bind changes by only 1 kcal/mol along the line, the same for all three solvents.
3. **Over the whole grid, EC − EMC follows the Li–O distance, and it has the wrong trend.** It spans −3.0 … +5.2 kcal/mol
   (q_Li = 1), but in 0.1 Å bins of Li–O(EC) it spreads by at most 1 kcal/mol, most of it the slope within the bin. EC is preferred more only when Li⁺ sits further out (−3.0 at
   Li–O ≈ 2.6 Å); at the QM distance the difference is near zero. No point on the grid reaches −6.24. With our fixed charges, the
   Li⁺ LJ cannot supply the EC/EMC discrimination; this supports the design's statement that it is a property of the charges
   (M4-0 line 3: the RESP charges give it).
4. **Limits:** gas phase, one Li⁺ and one solvent molecule; the solvent LJ is the package's (the paper's solvent LJ, line (2) of the
   M4-0 table, gives the same picture at the paper corner: EC − EMC −0.18); the liquid Li–O and coordination are A0.3's question.
   The MP2 numbers are ours (`../qm`); EMC is not in Olguin 2016.

## `param_origin.py`: where the parameters come from (AI-0)

Step AI-0 of [ab-initio-direction.md](../../docs/research/ab-initio-direction.md). The script classifies every component and
energy term (charges, LJ, bonded) of a package as qm, experiment, mixed, transport-fitted, formal or open. It reads the
package's provenance (`forcefield_sources`, `transforms`) and follows `derived_from`, both as a path and as embedded
provenance. Each class claim comes from the table `param_origin.json`, with a citation and a `checked` flag: a claim not
read in its source stays `checked: false` until it is. An unknown source or transform is reported as `unknown` (exit code
2), never guessed. Standard library only; tests in `test_param_origin.py`.

**M1 baseline, 1 M LiPF₆ in EC:EMC** (`results/param_origin_m1_1M.md`, 2026-12-05): **QM share 0 % of 11 component
terms.**
- Experiment: 5 terms (all LJ, and the EC charges).
- Mixed: 3 (the EMC charges, the EC and EMC bonded terms).
- Transport-fitted: 2 (the Li⁺ and PF₆⁻ charges, through ζ = 0.75 fitted to κ).
- Open: 1 (PF₆⁻ bonded).

Nine of the eleven claims are not yet checked against their sources. The ab initio route (R1) is measured by this share.

## `fixed_structure.py`: energies at fixed structure (cohesion step 0, 2026-12-30)

Intermolecular energy per molecule on stored liquid frames, and one molecule in the gas phase (single point and
local minimum), for fixed-charge and Drude packages (spec 0.1 and 0.2). It generalizes D2's method
(`studies/2026-12-21_m1-emc-cohesion-terms`) to polarizable packages and to variant models on the same frames.

```sh
tools/oracle/.venv/bin/python tools/ffcheck/fixed_structure.py terms MODEL.ucsys FRAMES.npz --composition REF.ucsys \
    [--box package|frames] [--scf-platform CPU] --out terms.json
tools/oracle/.venv/bin/python tools/ffcheck/fixed_structure.py gas MODEL.ucsys [--positions X.npy] [--minimize] --out gas.json
```

- **Split.** E_inter,T = E_liquid,T − Σ E_molecule-alone,T per term, each molecule alone in its liquid conformation.
  For Drude packages, `coulomb` is the permanent part (the q′ package, equal to every Drude particle on its core) and
  `induction` = E_SCF − E_permanent (all electrostatics plus springs); its intermolecular part is the liquid's minus
  the molecules' own. LJ includes the tail of the frame's box.
- **Variants:** `--composition` puts MODEL's molecule types and force field on REF's frames, after checking atom
  names, elements, masses and bonds.
- **Whole molecules:** each molecule alone is evaluated at its stored coordinates, so a frame with a bond longer than
  half the cell's narrowest width (a molecule split by the boundary) is refused.
- **SCF:** d ← d + F_D/k with Anderson mixing to max |F_D| < 1 kJ mol⁻¹ nm⁻¹ (energy error < 1.2·10⁻⁶ kJ/mol per
  Drude particle); `--scf-platform CPU` relaxes on OpenMM's CPU platform to 10 kJ mol⁻¹ nm⁻¹ first (its
  single-precision floor is about 1.6), then the Reference platform finishes. Every energy is the Reference platform's.
  No convergence is an error.
- **Gas phase:** `gas_phase()` also takes extra OpenMM forces (restraints for torsion scans), reported apart.
- **Why here and not in `tools/oracle`:** the oracle translates a package into OpenMM and is checked against NumPy and
  the engine; this is a force-field check built on that translation, like `li_binding*.py`. The spec 0.2 translation
  (Drude particles, K_LJ) went into the oracle, so every user shares it.

**Tests** (`test_fixed_structure.py`; numbers of 2026-12-30, OpenMM 8.6.1 Reference):

| check | result | required |
|---|---|---|
| two point charges: Coulomb and LJ against the closed form | passes | 1e-12 |
| a charge and a Drude atom: induction against the exact 1-D minimum of U(d), r = 0.3, 0.5, 1 nm | passes | 1e-9 |
| the same, far field: tends to −½ α E²/k_e | deviation falls with r, < 1 % at 1 nm | — |
| two Drude atoms with Thole: induction against a NumPy minimization of the spec's site formula | passes | 1e-7 |
| EMC dimer with placeholder Drude particles, damping and K_LJ: PME in a 6 nm box against the cluster | passes | 0.1 kJ/mol (D2's) |
| D2's frames (`D2_FRAMES`, `V1_PACKAGE`): frames 0 and 10 of `emc_s1a` | Coulomb, LJ, tail identical to D2's `terms.json` (relative difference 0) | 1e-9 |
| SCF state of a periodic Drude fixture (3 EMC, PME, tail) given to `ucmd singlepoint` eb50e42 (`UCMD_DRUDE_ENGINE`) | energy 3.9·10⁻¹³ relative; the engine sees max \|F_D\| = 0.446, the tool's own value | 1e-6; below the SCF tolerance |
| gas phase: reference EMC single point against its stored terms; the minimum is stationary; Drude self-induction < 0; a restraint stays out of the terms | passes | 1e-12; RMS force < 0.01 |
| non-converging SCF raises | passes | |
| a frame with a molecule split across the box (one atom shifted by a box vector) is refused | raises | |

**Cost** (one 500-EMC frame, 7500 atoms, 16 threads): fixed charge 8 s; R1 Drude 35 s with `--scf-platform CPU`
(7 CPU and 3 Reference iterations; 204 s on the Reference platform alone).

## `torsion_fit.py`: torsions from relaxed QM scans (R1-t, the diagnostic M1-t)

Design: [R1-t-torsions.md](../../docs/design/R1-t-torsions.md) §3–4. Defaults: `torsion_fit.toml`, **proposed, pending
the author** (form, weights, bands, restraint, tolerance). Input: the scan files of `../qm/torsion_scan.py`.

```sh
tools/oracle/.venv/bin/python tools/ffcheck/torsion_fit.py fit --target EMC=GAS_EMC.ucsys \
    --scans tools/qm/results/torsion_scan_EMC-*.json --out RUNDIR/fit_EMC_M1.json
tools/oracle/.venv/bin/python tools/ffcheck/torsion_fit.py apply --fit RUNDIR/fit_EMC_M1.json \
    --package GAS_EMC.ucsys --out RUNDIR/EMC_M1t.ucsys          # then conformers.py on it (gate 1)
tools/oracle/.venv/bin/python -m pytest tools/ffcheck/test_torsion_fit.py   # 17 tests, about 30 s
```

- **Subtracted:** E_rest, the target model's own energy with the refitted terms removed (every dihedral term on the
  central bond of a refitted quadruple whose end atoms are heavy). Its 1-4 scales and charges are the package's.
- **Geometries:** each QM point is relaxed in the MM model under stiff restraints on the refitted dihedrals at their QM
  values; relaxation and fit alternate until the V_n change by less than 0.01 kJ/mol.
- **Output** (run data, never committed, never copied into a template): V_n per set with atom-name quadruples, the
  removed terms, offsets, RMSE and residuals, iterations, the sha256 of every scan file and of the target package, the
  charge source, the 1-4 scales, the config, OpenMM version and git state. `apply` replaces the terms in any package
  holding the molecule type and appends a record to `provenance.transforms` (the M1-t study transform).
- **R1:** Drude packages are refused with a pointer to the Drude gas-phase evaluator (branch
  `claude/fix-cohesion-step0`); it plugs in as one more `RestModel` class.
- **Tests** (synthetic data from the true model at the protocol's own geometries; the V_n are test numbers): recovery
  to 10⁻⁶ kJ/mol at fixed and at relaxed geometries; a constant shift of E_QM leaves the V_n unchanged (10⁻⁹ at fixed
  geometries, 10⁻⁶ with relaxation, where the minimizer's path makes the last digits differ); data from a package with
  changed 1-4 Coulomb or LJ scale or charges are recovered only with that package as target; DMC fitted with one set per
  side comes out symmetric; the removal rule; the applied package's energy is E_rest plus the fitted terms (10⁻⁹);
  refusals (Drude target, an under-determined set, a rotatable bond without restraint, wrong atoms, smoke scans).
- **Fixture:** `fixtures/DMC/` is one M1 DMC molecule (built by ucmd-builder from
  `studies/2026-12-21_m1-conformers-qm/DMC.toml`, without periodicity, positions at r1_minima's cis-cis). EMC uses
  `../oracle/reference/molecules/EMC`, the same M1 parameters.
