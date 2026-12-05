# Quantum-chemistry references (layer 0)

Validation only, like `tools/oracle` and `tools/ffcheck`. Nothing in the components uses it.
Plan: [forcefield-strategy.md](../../docs/research/forcefield-strategy.md), "QM method". The
author delegated the choice of method (2026-11-20).

## Image

Psi4 1.9.1 from conda-forge in Docker, so nothing is installed on the host:

```sh
docker build -t ucmd-psi4:1.9.1 tools/qm
```

The Dockerfile pins `libint=2.9.*` and `libxc-c=6.*`. With the solver's defaults (libint 2.14,
libxc 7), Psi4 1.9.1 does not import: it was built against libint 2.9 and needs functionals that
libxc 7 removed. Psi4 needs a user name, so runs pass `-e USER=psi4 -e HOME=/tmp` together with
`-u "$(id -u):$(id -g)"`.

## `li_binding_qm.py`: gas-phase Li⁺–solvent binding

```sh
tools/ffcheck/build_packages.sh PKG && cd PKG
../tools/oracle/.venv/bin/python ../tools/ffcheck/li_binding.py *.ucsys --q-li 1.0 --xyz start
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
    ucmd-psi4:1.9.1 python li_binding_qm.py start/*.xyz --out tz.json   # copy the script in first
```

- **Start:** the force-field minimum with Li⁺ at the carbonyl O, so QM and force field are
  compared for the same binding motif.
- **Definition:** E_bind = E(Li⁺·S) − E(S) − E(Li⁺), each at its own optimized geometry
  (DF-MP2, frozen core). The counterpoise interaction energy at the complex geometry is reported
  next to it.
- **Default level:** MP2/aug-cc-pVTZ, one of the levels of Olguin et al., PCCP 18, 164 (2016),
  Table 1. It lies within 0.6 kcal/mol of their G4 values for EC and DMC.

## Check against Olguin 2016, Table 1 (kcal/mol, no counterpoise)

| level | Li⁺–EC | Li⁺–DMC (cc) | EC − DMC |
|---|---|---|---|
| Olguin, MP2/6-31+G(d,p) | −47.7 | −40.8 | −6.9 |
| **here, MP2/6-31+G(d,p)** (2026-11-21) | **−48.3** | **−40.8** | **−7.5** |
| Olguin, MP2/aug-cc-pVTZ | −47.8 | −41.3 | −6.5 |
| **here, MP2/aug-cc-pVTZ** (2026-11-21) | **−48.15** | **−41.27** | **−6.89** |
| Olguin, G4 | −48.1 | −41.9 | −6.2 |

The default level agrees to 0.35 kcal/mol for EC and 0.03 for DMC; the EC − DMC difference to
0.4. The small-basis check agrees to 0.6 kcal/mol per complex. The remaining difference can come from
density fitting or the conformer found from our start. Counterpoise interaction energies at the
complex geometry, at this level: EC −49.7, DMC −42.0. They exclude the solvent's deformation
energy, so they are more negative than E_bind.

### Frozen core and bare Li⁺ (fixed 2026-11-21)

Psi4's `freeze_core = True` unfreezes the outermost core shell when freezing it would leave no
valence electrons. Bare Li⁺ was therefore correlated, while the Li 1s inside the complex stayed
frozen. That made E_bind too weak by the Li⁺ 1s² correlation energy: 0.3 kcal/mol at
6-31+G(d,p), which went unnoticed, and 6.9 kcal/mol at aug-cc-pVTZ (EC −41.3 instead of −48.2),
which the comparison with Olguin caught. The script now takes the SCF energy for any species
without active electrons, and does the counterpoise correction by hand so that Li⁺ in the dimer
basis is treated the same way. Rerun with the fix at 6-31+G(d,p): EC −48.30, DMC −40.85
kcal/mol, the same as the first run corrected by hand from its output. At aug-cc-pVTZ: EC
−48.15, DMC −41.27, again the same as the hand correction (−48.15, −41.27).

## Result at the default level, 2026-11-21 (`results/li_binding_mp2_aug-cc-pvtz.json`)

MP2/aug-cc-pVTZ, frozen core, Li⁺ at the carbonyl O, kcal/mol. EMC and PC are not in Olguin's
table; for them this is our own number, at the level checked above on EC and DMC.

| solvent | E_bind | CP interaction at the complex geometry | Li–O (Å) | wall time (s, 16 threads) |
|---|---|---|---|---|
| EC | −48.15 | −50.51 | 1.762 | 953 |
| PC | −49.86 | −51.78 | 1.758 | 4273 |
| EMC | −41.92 | −44.13 | 1.754 | 6442 |
| DMC (cis-cis) | −41.27 | −43.34 | 1.758 | 1443 |

- **EC − EMC: −6.24 kcal/mol** (CP: −6.38). The linear carbonate EMC binds like DMC
  (0.65 kcal/mol stronger), the cyclic ones bind 6–8 kcal/mol more strongly.
- **Li–O is 1.75–1.76 Å** in every complex. The force-field minima are at 1.94–2.04 Å
  (`../ffcheck/results/li_binding_2026-11-20.json`), so the fixed-charge models also put Li⁺
  about 0.2 Å too far from the carbonyl O. That is the distance ECC-R would adjust
  (forcefield-strategy.md, M3).
- Comparison with M0 and M1: `../ffcheck/README.md`.

## `polarizability.py`: static α and ∂α/∂x per molecule (ab-initio route, ADR 0024 draft)

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
    ucmd-psi4:1.9.1 python polarizability.py --molecule EC --xyz EC.xyz \
    --method wb97x-d --basis aug-cc-pvdz --step 0.005 --out EC.npz   # copy the script in first
```

Per molecule (A10 design note §4): optimize at ωB97X-D/aug-cc-pVDZ (frozen core, `scf_type df`,
`no_reorient no_com`), then the static polarizability α₀ and one α per displaced geometry, one
Cartesian coordinate ±h at a time (6N central differences, h = 0.005 Å [to be decided]). α is
taken by the finite-field route α_ij = ∂μ_i/∂F_j (options `perturb_h true`,
`perturb_with dipole`, `perturb_dipole [Fx,Fy,Fz]` [to be checked against the Psi4 1.9.1
manual: option names, dipole variable, sign convention]; field step 0.002 a.u. [to be decided;
mine]), which works for any SCF/DFT method without response keywords. Output: one NPZ model
file per molecule type (A10 §3 format: reference geometry in nm, masses, α₀ in bohr³,
∂α/∂x in bohr², level/basis/code, step, SHA-256 of the inputs) plus a provenance JSON, like the
other tools. PF₆⁻ runs with `--charge -1`.

**Cost [mine]:** one α = 6 field-perturbed SCFs (±F_x, ±F_y, ±F_z), one model =
(6N + 1) × 6 SCFs plus one optimization:

| molecule | atoms N | α jobs (6N+1) | field-perturbed SCFs (×6) |
|---|---|---|---|
| EC (C₃H₄O₃) | 10 | 61 | 366 |
| EMC (C₄H₈O₃) | 15 | 91 | 546 |
| DMC (C₃H₆O₃) | 12 | 73 | 438 |
| VC (C₃H₂O₃, `ucmd-builder/.../opls-aa-carbonates/VC.toml`) | 8 | 49 | 294 |
| PF₆⁻ | 7 | 43 | 258 |

## `zeta_ab_initio.py`: ECC ζ from the ab-initio α (trial T5 without measured n_D)

Runs on the host, no Psi4:

```sh
python zeta_ab_initio.py --volume-nm3 12.5 --model EC:60:EC.npz --model EMC:40:EMC.npz \
    --species Li:20:0.192 --species PF6:20:42.0
```

Lorentz–Lorenz/Clausius–Mossotti (n²−1)/(n²+2) = (4π/3) Σ_s N_s α_s with the model's own NPT
counts and box volume (no experimental density), α as polarizability volume
(1 bohr³ = 0.14818471 Å³, CODATA 2018); prints n, ε∞ = n², ζ = 1/√ε∞ = 1/n (Leontyev &
Stuchebrukhov, PCCP 13, 2613 (2011) [to be ledgered]) and the per-species contributions.
Limits (gas-phase α, Lorentz local field for a polar liquid, Li⁺ α tiny): in the module
docstring.

## `resp.py`: RESP charges per molecule (ADR 0024 draft, roadmap R3)

The ab-initio replacement for the LigParGen 1.14*CM1A-LBCC solvent charges:

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
    ucmd-psi4:1.9.1 python resp.py --molecule EC --xyz EC.xyz --toml EC.toml \
    --method wb97x-d --basis aug-cc-pvdz --charge 0 --out EC_resp.json   # copy script + TOML in first
```

Per molecule: the geometry is optimized at METHOD/BASIS (scf_type df, no_reorient no_com), the
Merz–Kollman/Singh–Kollman layered vdW surface is built (scales 1.4–2.0 × the Bondi radii,
1.0 point/Å², Fibonacci spirals; Singh & Kollman, J. Comput. Chem. 5, 437 (1984)
[to be ledgered]; Bondi, J. Phys. Chem. 68, 441 (1964) [to be ledgered]), one SCF plus one
oeprop GRID_ESP evaluation gives the ESP at the surface [to be checked against the Psi4 1.9.1
manual: OEProp call, "GRID_ESP" property, grid.dat/grid_esp.dat file names and units (bohr)],
and the charges are fitted with the two-stage RESP recipe (hyperbolic restraint
a·Σ(√(q²+b²)−b) on the non-H atoms, a = 0.0005 then 0.001 with b = 0.1, stage 2 refits only
the CH2/CH3 carbons and their hydrogens; Bayly et al., J. Phys. Chem. 97, 10269 (1993)
[to be ledgered]; solved by iterative reweighting). Equivalent atoms (Morgan-like
refinement over the bonds, from --toml or from covalent connectivity) are constrained to the
same charge, and the total charge is exact (Lagrange multiplier). With --toml the output
carries the builder's atom names in topology order (the XYZ must be in the same order), so the
builder can later take the charges without new parsing logic. The JSON holds charges, total
charge check, QM vs fitted dipole, RRMS, level, surface/fit parameters, provenance and the
SHA-256 of the inputs.

**Cost:** one geometry optimization, one SCF and one ESP evaluation per molecule and
conformer — negligible next to polarizability.py.

**Open questions (for the author):**

- **QM level.** Classic RESP is HF/6-31G*; the default here is the polarizability.py level
  wb97x-d/aug-cc-pvdz. Not decided (ADR 0024, decision c); both are CLI options.
- **Conformers of EMC** (and PC): the multi-conformer RESP averaging is not implemented; the
  fit is single-conformer.
- **Gas vs solution.** RESP2-style gas/PCM averaging (Schauperl et al., J. Chem. Theory
  Comput. 16, 5012 (2020) [to be ledgered]) is documented but not implemented;
  `--pcm-epsilon` is a reserved placeholder that errors out. Only the gas-phase path exists;
  the gas-phase-vs-condensed-phase double counting of polarization is ADR 0024's own risk.
- **RESP vs alternatives** (MBIS, DDEC [to be checked]): only if RESP fails its checks
  (ADR 0024, Q24.2).

The pure functions (surface, design matrix, fit, equivalences, dipole, RRMS) are unit-tested
on the host without Psi4: `python -m pytest tools/qm/test_resp.py`.

## `dimers.py`: rigid-monomer dimer scans (roadmap R5, ADR 0024 draft)

Route (c) of
[R5-R6-qm-nonbonded-and-drude.md](../../docs/design/R5-R6-qm-nonbonded-and-drude.md) §2: the
dimer interaction curves the LJ parameters are fitted to.

```sh
python dimers.py --xyz-a EC.xyz --xyz-b EMC.xyz --name-a EC --name-b EMC \
    --n-orient 8 --distances 2.8,3.2,3.6,4.0,4.5,5.0,5.5,6.0,7.0,8.0 --seed 1 \
    --geometry-only --out dimers_EC_EMC.json        # host: geometries only, no Psi4
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
    ucmd-psi4:1.9.1 python dimers.py --xyz-a EC.xyz --xyz-b EMC.xyz --name-a EC \
    --name-b EMC --n-orient 8 --distances 2.8,3.2,3.6,4.0,4.5,5.0,5.5,6.0,7.0,8.0 \
    --seed 1 --method wb97x-d --basis def2-tzvpd --out dimers_EC_EMC.json  # copy script + XYZs in
```

The host-written scan JSON is read back inside the image (the provenance hash must match) and
the counterpoise interaction energies are filled in, the file rewritten after every point, so a
crash keeps the work. Per orientation: one Haar-uniform rotation per monomer about its own
centre of mass (normalized 4-d Gaussian quaternions; Shoemake, Graphics Gems III, 1992
[to be ledgered]) and one uniform COM–COM direction; the monomers are rigid; geometries with
an interatomic distance below `--min-contact-scale` (default 0.7) × the sum of the Bondi radii
are rejected and counted. Energies via `psi4.energy(method, bsse_type="cp")` on the
two-fragment molecule [to be checked against the Psi4 1.9.1 manual: bsse_type values, the
"--" fragment syntax, interaction vs total energy]; `--bsse nocp|raw` are the alternatives.
Charges: `--charge-a/-b` (−1 for PF₆⁻).

## `lj_fit.py`: per-atom-type LJ (σ, ε) from the dimer curves

Host tool (numpy + **scipy**, a new host dependency: `pip install scipy`; the Psi4 image does
not need it), no Psi4:

```sh
python lj_fit.py --scan dimers_EC_EC.json --scan dimers_EC_EMC.json \
    --scan dimers_EMC_EMC.json --toml EC=EC.toml --toml EMC=EMC.toml \
    --resp EC=EC_resp.json --resp EMC=EMC_resp.json --kt-weight 5.0 --out lj_fit.json
```

Per-type (σ, ε) are fitted to E_QM − E_Coul, simultaneous over all dimer families with shared
atom types (single curves underdetermine the types, design note §2e). E_Coul uses the fixed
point charges (the R3 resp JSON via `--resp`, else the TOML charges) with k_e·e²·N_A =
332.0637 kcal mol⁻¹ Å⁻¹ e⁻² (CODATA 2018; exactly 1 in Hartree atomic units). Mixing is the
OPLS geometric rule of the builder force field (set.toml: σ_ij = √(σ_iσ_j),
ε_ij = √(ε_iε_j)). The fit runs in the log, so σ, ε stay positive; weights
w = min(1, exp(−E_QM/kT_w)) down-weight strongly repulsive points [mine, to be decided;
kT_w exposed as --kt-weight, default 5 kcal/mol]; `--fixed TYPE=SIGMA_ANG,EPS_KCAL` holds
types at given values. Uncertainties from the Jacobian at the solution
cov = s²(JᵀJ)⁻¹, s² = RSS/(n−p), delta method from the log parameters. The output JSON
(ucmd-lj-fit v1) carries σ/ε in Å and kcal/mol plus nm and kJ/mol for the builder, the RMSE
per dimer family, and the SHA-256 of every input. Intermolecular only: intramolecular LJ
(1-4 and beyond) is unchanged from the force field. The pure functions (Coulomb and LJ
energies, weights, the fit) are unit-tested on the host:
`python -m pytest tools/qm/test_dimers.py tools/qm/test_lj_fit.py`.

## R5 workflow (resp → dimers → lj_fit)

1. R3 charges per molecule (resp.py) — or the builder TOML charges for a first look.
2. One scan per pair (dimers.py): geometries on the host, energies inside the image, one scan
   JSON per pair.
3. The simultaneous fit over all pairs (lj_fit.py) → the ucmd-lj-fit JSON. Writing the result
   into a builder force field is not built yet.
4. SAPT on a few pairs as the cross-check once its cost is known (design note Q8.1).

**Cost** (design note §2e/§6): the first set (EC–EC, EMC–EMC, EC–EMC, PF₆⁻–EC, PF₆⁻–EMC,
PF₆⁻–PF₆⁻; the Li⁺ pairs exist from T6) is of order 10³ DFT-D single points at minutes each —
order one CPU week [estimate, to be measured on the first scan].

**Open questions (for the author):**

- **Functional** (Q8.1): the T6 stage-1 winner (ωB97X-D, ωB97M-V and M06-2X are run for the
  Li⁺–solvent dimers) is not decided; --method exposes it.
- **Counterpoise:** --bsse cp/nocp/raw; the default cp path is [to be checked against the
  Psi4 1.9.1 manual].
- **Dimer set** (Q8.3): which pairs, 6–10 orientations × 8–12 distances, and the monomer
  geometries/conformers — the CLI defaults are [proposal, to be fixed by the author].
- **Fit weights:** kT_w = 5 kcal/mol [mine, to be decided].
- **Intramolecular LJ is unchanged**: only intermolecular terms are fitted; 1-4 and bonded
  terms stay from the force field.
- **Fit band:** the band the fit must meet is fixed before the fit (design note §5); not set
  yet.
