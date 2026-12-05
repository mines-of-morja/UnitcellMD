# Force-field checks against quantum chemistry (layer 0)

Validation only, like `tools/oracle`, whose OpenMM translation of a package it uses. Nothing in
the components imports it. Plan: [forcefield-strategy.md](../../docs/research/forcefield-strategy.md),
layer 0.

```sh
tools/ffcheck/build_packages.sh OUTDIR                     # Li⁺ + PF₆⁻ + one solvent, M0 and M1
cd OUTDIR && ../tools/oracle/.venv/bin/python ../tools/ffcheck/li_binding.py *.ucsys > binding.json
tools/oracle/.venv/bin/python -m pytest tools/ffcheck      # tests (oracle venv: OpenMM, numpy, pytest)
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
`results/li_binding_drude_2026-12-04.json`)

| | EC | EMC | DMC | EC − EMC | Li–O (Å) |
|---|---|---|---|---|---|
| MP2/aug-cc-pVTZ, ours (`../qm`) | −48.15 | −41.92 | −41.27 | −6.24 | 1.76 |
| paper, M06-2X/def2-TZVP (SI Fig. 5) | −50.85 | −45.42 | −44.75 | −5.43 | 1.72 |
| paper, fixed charge RESP (DFT + SI Fig. 6b) | −53.17 | −41.74 | −39.21 | −11.43 | |
| (1) our M0/M1 charges and LJ, no Drude (= `li_binding.py`) | −31.84 | −30.60 | −29.86 | −1.24 | 1.94–1.97 |
| (2) our charges, **paper LJ** (Li⁺ σ 1.506 Å, ε 0.165) | −38.04 | −37.86 | −37.03 | −0.18 | 1.75–1.77 |
| (3) **paper q'**, paper LJ, no Drude | −53.13 | −40.56 | −37.80 | −12.57 | 1.73–1.74 |
| (4) (3) + Drude, literal Eq. 19–24 (`exclude`) | **−56.67** | **−44.40** | **−41.73** | **−12.27** | 1.73–1.74 |
| (5) (3) + Drude, Thole on excluded pairs too (`screened`) | −59.47 | −46.62 | −43.86 | −12.85 | 1.74–1.75 |
| (6) (4) without the Tang–Toennies term | −83.7 | −6.3 × 10⁶ | −2.4 × 10⁴ | | collapse |

**Reading:**
1. **Reproduction (publication rule 4):** line (3) is the paper's own fixed-charge RESP model, and it reproduces the paper's
   numbers to 0.04 (EC), 1.2 (EMC) and 1.4 (DMC) kcal/mol. Our assembly (charges, atom mapping, LJ table, our bonded terms) therefore
   matches theirs. The SI shows no gas-phase E_bind of OPLS&Pol itself, so lines (4) and (5) have no published number to meet.
2. **The Drude layer adds 3.5, 3.8, 3.9 kcal/mol (literal reading) or 6.3, 6.1, 6.1 (Thole on excluded pairs)**, nearly the
   same for the three solvents. Polarization as parametrized here does not separate EC from EMC.
3. **Where the 12–18 kcal/mol gap of our fixed-charge models goes:** about 6 from the Li⁺ LJ alone (1 → 2), 15 more for EC but only
   3 for EMC and 1 for DMC from the RESP charges (2 → 3), and 3.5–6 from the Drude oscillators (3 → 4/5). The solvent
   discrimination (EC − EMC: −0.2 → −12.6) comes with the **charges**, not with the Drude particles.
4. **Against the acceptance of the design (§6, fixed before the run):** EMC (+2.5) and DMC (+0.5) are within 5 kcal/mol of our MP2;
   EC is 8.5 too strong, and EC − EMC is −12.3 against −6.24 (limit ±2). So **not a pass**; by the design's wording this is
   "partial": the under-binding is gone and the model overshoots for EC. The gas phase overstates the EC preference (Olguin 2016),
   which the paper compensates in the liquid with the pair-specific K_LJ; none of that is tested here.
5. **Tang–Toennies is needed:** without it the Li⁺ polarization collapses onto an O (line 6).

**Limits:** bonded terms are LigParGen/Caleman OPLS-AA, not the paper's (its SI shows them as images only); the EMC
atom mapping (O42/O43, C42/C43/C44) is inferred from polarizabilities and group neutrality, and does not change LJ (equal types);
the LJ values were read by eye from an image (SI Fig. 2); the SI does not say whether LAMMPS applies Thole to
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

## `li_pair_fit.py` (A0.1 map, R4 fits; ADR 0024 draft)

The A0.1 Li⁺ LJ sensitivity map of [IM-A0](../../docs/design/IM-A0-li-lj-and-charges.md) §4 and the two R4 fits of ADR
0024 (ab-initio-first, draft): (A) one Li⁺ (σ, ε) for all solvents, (B) one Li⁺–O(carbonyl) (σ, ε) pair per solvent,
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
   energy the fixed charges miss. Under ADR 0024 this points to polarization (R6), not to pair overrides.

Tests (`test_li_pair_fit.py`): the fit recovers a known (σ, ε); an override set to the combination rule changes nothing,
also with a decoupled atom present; the override's minimum is the exact 1D pair minimum; the weights and units; the QM
file parsing.
