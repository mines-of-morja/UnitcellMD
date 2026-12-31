# Quantum-chemistry references (layer 0)

Started as validation only, like `tools/oracle` and `tools/ffcheck`. With stage R1 it becomes a parameter source:
[ADR 0027](../../docs/decisions/0027-ab-initio-first.md) (accepted as amended on 2026-12-19, #80) puts parameter
generation here and in ucmd-builder (its decision d), and the `pol_r1_*.py` tools below produce the charges, α and Li⁺
pair terms of the polarizable model (POL-R1). No component imports this code: the parameters leave it only as
`results/r1_params.json`, which the builder's `qm-pol` source reads. CLAUDE.md still says "validation only"; changing
it is the author's.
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

## `polarizability.py`: static α and ∂α/∂x per molecule (ab-initio route, ADR 0027)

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

Or with the species counts of a built system package (V is the model's own mean NPT
volume, given by hand; the counts come from the package's system.json):

```sh
python zeta_ab_initio.py --system PKG/system.json --volume-nm3 79.1 \
    --model EC=EC.npz --model EMC=EMC.npz --alpha PF6=42.0
```

Every species of the package needs an α (`--model NAME=FILE.npz` or `--alpha
NAME=VALUE_AU`); a species without one is refused unless dropped with `--ignore NAME`. Li⁺
is the exception: without an α it is dropped with a printed note (its polarizability is
tiny against the molecular ones).

Lorentz–Lorenz/Clausius–Mossotti (n²−1)/(n²+2) = (4π/3) Σ_s N_s α_s with the model's own NPT
counts and box volume (no experimental density), α as polarizability volume
(1 bohr³ = 0.14818471 Å³, CODATA 2018); prints n, ε∞ = n², ζ = 1/√ε∞ = 1/n (Leontyev &
Stuchebrukhov, PCCP 13, 2613 (2011) [to be ledgered]) and the per-species contributions.
Limits (gas-phase α, Lorentz local field for a polar liquid, Li⁺ α tiny): in the module
docstring.

## `resp.py`: RESP charges per molecule (ADR 0027, roadmap R3)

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
  wb97x-d/aug-cc-pvdz; both are CLI options. Decided by ADR 0027 c) (2026-12-19): the model's
  charges come from POL-R1 (B3LYP5/def2-TZVP ESP with RESP); `resp.py` stays a cross-check.
- **Conformers of EMC** (and PC): the multi-conformer RESP averaging is not implemented; the
  fit is single-conformer.
- **Gas vs solution.** RESP2-style gas/PCM averaging (Schauperl et al., J. Chem. Theory
  Comput. 16, 5012 (2020) [to be ledgered]) is documented but not implemented;
  `--pcm-epsilon` is a reserved placeholder that errors out. Only the gas-phase path exists;
  the gas-phase-vs-condensed-phase double counting of polarization is ADR 0027's own risk.
- **RESP vs alternatives** (MBIS, DDEC [to be checked]): only if RESP fails its checks
  (ADR 0027, Q27.2).

The pure functions (surface, design matrix, fit, equivalences, dipole, RRMS) are unit-tested
on the host without Psi4: `python -m pytest tools/qm/test_resp.py`.

## `apply_charges.py`: RESP charges into a builder molecule TOML

Runs on the host, no Psi4:

```sh
python apply_charges.py --toml EC.toml --resp EC_resp.json --out EC_qm.toml
```

Writes a copy of the builder molecule TOML with the atom `charge` values replaced by the
RESP charges of the resp.py JSON. Text-level, no TOML writer: the atom names and their
order must match the JSON exactly and the total charge must hold to 1e-6, else it refuses;
everything else (bonded terms, LJ, units, citations, comments, formatting) stays
byte-for-byte identical. The builder repo is not modified — write to a new file, e.g.
`EC_qm.toml` next to the charge JSON.

## `dimers.py`: rigid-monomer dimer scans (roadmap R5, ADR 0027)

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

## AI-1: interaction-energy reference ladder (ab initio route)

Part of [ab-initio-direction.md](../../docs/research/ab-initio-direction.md), step AI-1. Written 2026-12-05,
before the queued runs. Question, systems, levels and pass criteria are fixed here. Decided under the author's delegation
([delegated-2026-12-05.md](../../docs/decisions/delegated-2026-12-05.md)).

**Question.** Which SAPT level is accurate enough to provide the fitting data of the QM-derived force field (route R1)?
It is judged against a supermolecular CCSD(T)/CBS estimate that has first reproduced a published benchmark (rule 4).

**Reference protocol `cbs`** (the S66 protocol: Řezáč, Riley, Hobza, *J. Chem. Theory Comput.* 7, 2427 (2011),
doi 10.1021/ct2002946, method section read 2026-12-05 in the PMC copy):
- E_int = E_HF(aug-cc-pVQZ) + E_corl,MP2(CBS, aug-cc-pVTZ/aug-cc-pVQZ, Helgaker X⁻³) + [CCSD(T) − MP2](aug-cc-pVDZ);
- every term counterpoise-corrected, at fixed geometries.
- Here: DF-HF and DF-MP2 for the aTZ and aQZ terms, conventional CCSD(T) (fnocc) for the aDZ correction, frozen core.
  Frozen core is not stated in S66's method section.
- Bare Li⁺ has no active electrons under frozen core, so it gets its SCF energy in every correlated method (the trap of
  §"Frozen core and bare Li⁺").

**SAPT levels:** SAPT0/jun-cc-pVDZ and sSAPT0 (same run), SAPT2+/aug-cc-pVDZ, SAPT2+(3)δMP2/aug-cc-pVTZ.

**Systems:**
- **S66 1, 4, 20, 44:** water dimer, water–N-methylacetamide, acetic acid dimer, ethene–pentane, at the S66 geometries in
  Psi4's `databases/S66.py`. They cover hydrogen bonds, a carbonyl acceptor and dispersion.
- **Li⁺–EC, –DMC, –EMC, –PC:** at the MP2/aug-cc-pVTZ complex minima of `results/li_binding_mp2_aug-cc-pvtz.json`.

**Pass criteria (`ai1_common.py`):**
- **Gate 1, reproduction.** Our `cbs` value of every S66 system lies within max(0.10 kcal/mol, 1 %) of the published
  value. Without gate 1 no level is chosen.
- **Gate 2, the fitting level.** A SAPT level passes when two conditions hold:
  - every system lies within max(0.5 kcal/mol, 2 %) of our `cbs` value;
  - the Li⁺ EC − DMC difference lies within 0.5 kcal/mol of `cbs`.

  The fitting level for AI-2 is the cheapest passing level, in the order SAPT0, sSAPT0, SAPT2+, SAPT2+(3)δMP2.
- **If no level passes:** AI-2 fits the force-field totals to `cbs`-level energies, and SAPT only splits them into terms.
  How that is done is AI-2's decision. Either way, the outcome is reported with the numbers.

**Ledger:**
- The S66 values are read at run time from Psi4 1.9.1's `S66.py` (`BIND`: water dimer −4.918 kcal/mol). That file cites
  Řezáč 2011.
- The paper's Table 2 was not read; the PMC page was truncated before it.
- The paper carries a 2014 correction (*J. Chem. Theory Comput.* 10, 1359 (2014)), not read. Both must be checked
  before any number from here is published.

**Smoke tests before the runs (2026-12-05, not the evidence):**
- S66 1, the water dimer: `cbs` −4.9184 against −4.918 published. SAPT0 −5.168, SAPT2+ −4.604. Total 51 s, 8 threads.
- A Li⁺–water test geometry (not a system of the set): ran through all paths.

**Run (queue, CPU):**

```sh
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --ids 1 4 20 44 --out tools/qm/results/ai1_s66.json
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py li --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json \
    --solvents EC DMC EMC PC --out tools/qm/results/ai1_li.json
python3 tools/qm/ai1_report.py tools/qm/results/ai1_s66.json tools/qm/results/ai1_li.json > tools/qm/results/ai1_REPORT.md
```

A requeued job resumes: it skips every system and level already in its JSON. Psi4 output goes to `tools/qm/out/`, which
git ignores. Tests: `tools/oracle/.venv/bin/python -m pytest tools/qm/test_ai1.py` (gates and report on synthetic data).

**S66 part, done 2026-12-06** (`results/ai1_s66.json`; the Li⁺ part is running, the full report follows):
- **Gate 1 passes:** S66 1, 4, 20 and 44 within 0.003 kcal/mol of the published values.
- **Gate 2 on S66 alone:** only SAPT2+(3)δMP2/aTZ is inside the band, with a largest deviation of −0.22 kcal/mol (S66-20).
  SAPT0, sSAPT0 and SAPT2+ miss it (S66-20 −1.92, −1.28; S66-4 +0.57). The Li⁺ systems can only remove a level, so
  AI-1 ends with SAPT2+(3)δMP2 or with none.
- **Cost:** that level took 1310 s (S66-4, 15 atoms), 3369 s (S66-20, 16 atoms) and 6201 s (S66-44, 23 atoms) on 16
  threads. The AI-2 dimer sets at this level would take months of the workstation's CPU
  ([AI-2 design](../../docs/design/AI-2-qm-derived-force-field.md) §3). This makes AI-1b the next step.

**Li⁺ part, done 2026-12-06** (`results/ai1_li.json`; report `results/ai1_REPORT.md`):
- **No level passes gate 2 as run.** SAPT2+(3)δMP2 overbinds all four Li⁺ complexes by 1.3–1.7 kcal/mol (about 3 %,
  against a band of 2 %). SAPT2+ is inside the band on Li⁺ (up to +0.93, Li–PC) and gets EC − DMC right to 0.01, but it
  fails S66-4. SAPT0 and sSAPT0 overbind Li⁺ by up to 4 kcal/mol and miss EC − DMC by 2.3.
- **AI-1 as run therefore ends with "no level passes".**
- Reading the outputs showed that the Li⁺ comparison was not like for like (AI-1c below). The decision is taken there.

## AI-1b: SAPT(DFT) as the fitting level

Written 2026-12-06, before the runs, after the S66 part of AI-1 and before its Li⁺ part. Planned in the
[AI-2 design](../../docs/design/AI-2-qm-derived-force-field.md) §2. Decided under the author's delegation.

**Question.** Does SAPT(DFT), the level Van Vleet, Misquitta & Schmidt fitted their model to, pass gate 2 at a lower
cost than AI-1's level?

**Method:** Psi4 1.9.1 `sapt(dft)` with its defaults: PBE0, δHF from a dimer HF calculation, hybrid exchange-correlation
kernel in the dispersion. Two runs, `saptdft-adz` (aug-cc-pVDZ) and `saptdft-atz` (aug-cc-pVTZ).

**Asymptotic correction (GRAC).**
- The shift of each monomer is IP + ε_HOMO:
  - the IP is the vertical one, at the monomer's geometry in the dimer, from DF-CCSD(T)/aug-cc-pVTZ (RHF neutral, UHF
    cation, `occ` module);
  - Li carries aug-cc-pwCVTZ in the IP calculation (added 2026-12-06, before any Li⁺ run, see AI-1c). In aug-cc-pVTZ
    the Li⁺ 1s pair is barely correlated: the IP of Li⁺ came out at 74.85 eV, against 75.48 eV with the core-valence
    set. Li²⁺ is close to exact in both, −4.4989 and −4.4999 hartree against −Z²/2 = −4.5. The shift changes by
    0.023 hartree, about 0.1 kcal/mol at the water dimer's sensitivity (below);
  - ε_HOMO is the HOMO of uncorrected PBE0 in the SAPT basis, for the monomer in its own basis.
- Frozen core, except for bare Li⁺, whose cation Li²⁺ has no valence electron; a one-electron cation gets its UHF
  energy, which is exact in the basis.
- No experimental IP is used (Q-AI.1). One IP per fragment geometry; Li⁺ is computed once.

**Two variants per run** (the same calculation, combined differently):
- `-disp`: exchange-dispersion scaled by Disp20/Disp20,u (Psi4's `DISP` scheme). It contains no fitted number.
- no suffix: Psi4's default, a fixed factor of 0.770. That factor was determined by others; its source is not yet read.
  Should this variant be chosen, it counts as a declared method calibration under Q-AI.1, and the source must be read
  and cited first.

**Systems and bands:** the eight systems of AI-1 (S66 1, 4, 20, 44; Li⁺–EC, –DMC, –EMC, –PC) against the same `cbs`
values, with gate 2's bands (`gate2b` in `ai1_common.py`).

**Rule:**
1. Among the passing SAPT(DFT) variants, take the one with the lowest measured wall time, summed over the eight systems.
   At equal time (the two variants of one run) the `-disp` variant comes first.
2. It replaces AI-1's level if its summed wall time is lower, or if AI-1 chose none.
3. Wall time is the SAPT(DFT) calculation alone. The IPs are a one-off cost per molecule, not per dimer configuration,
   and are reported separately.
4. If no variant passes, AI-1's outcome stands.

**Smoke tests (2026-12-06, 4 threads, not the evidence):**
- S66-1, the water dimer, aug-cc-pVDZ: IP of the two waters 12.674 and 12.679 eV (56 s each), shifts 0.1327 hartree.
  SAPT(DFT) −4.288 (fixed) and −4.295 (`-disp`) kcal/mol against `cbs` −4.918, in 14 s. The aug-cc-pVDZ variants are
  therefore unlikely to pass.
- **Sensitivity to the shift:** ±0.01 hartree changes the total by ∓0.054 kcal/mol (1.1 %), mostly through exchange.
  An IP error of 0.1 eV (0.004 hartree) thus moves the total by about 0.02 kcal/mol, far inside the bands.

**Run (queue, CPU; it adds levels to the AI-1 result files):**

```sh
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --ids 1 4 20 44 --levels saptdft-adz saptdft-atz \
    --out tools/qm/results/ai1_s66.json
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py li --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json \
    --solvents EC DMC EMC PC --levels saptdft-adz saptdft-atz --out tools/qm/results/ai1_li.json
```

The report (`ai1_report.py`, same command as AI-1) gets an AI-1b section once SAPT(DFT) results exist.

### Faster IPs: amendment of 2026-12-08 (author: "find smarter solutions … results in hours, not days")

**Why.** The IPs, not SAPT(DFT), set the cost of AI-1b. DF-CCSD(T)/aug-cc-pVTZ took 50 s for water, 1.9 h for acetic
acid and 10.8 h for N-methylacetamide: about (basis size)^7.7. Pentane would take about 8 days and the four Li⁺
solvents about a week more. The SAPT(DFT) calculations themselves took 2–9 min (S66-4). The IP needs nowhere near that
precision: 0.004 hartree (0.1 eV) moves E_int by about 0.02 kcal/mol (sensitivity above), against bands of 0.5 kcal/mol
or 2 %.

**Change.** New IPs are focal-point values. For the RHF neutral and the UHF cation, E = E_CCSD(T)/aug-cc-pVDZ +
[E_MP2/aug-cc-pVTZ − E_MP2/aug-cc-pVDZ], all DF, frozen core, Li in aug-cc-pwCVXZ. The CCSD(T) step runs in the small
basis and the basis-set increment comes from MP2, a standard composite. Expected cost: minutes per molecule, up to
about half an hour for pentane. Bare Li⁺ keeps the direct IP, which is two electrons and seconds. No experimental number
enters (Q-AI.1 unchanged).

**Check, fixed before it ran** (`ai1_common.IP_CHECK_TOL_HARTREE`, `ai1_ladder.py ip-check`):
- every fragment that already has a direct DF-CCSD(T)/aug-cc-pVTZ IP is recomputed as a focal point: S66-1 A and B
  (water), S66-4 A (water) and B (N-methylacetamide), S66-20 A (acetic acid);
- **pass if every |IP_fp − IP_direct| ≤ 0.004 hartree**. The production runs (`--ip fp`) refuse to start without a
  passing check file;
- **if it fails:** the direct IPs stay, and the cost question goes back to the author.
- Seen before the check: a smoke test of S66-1 only (2 threads; not the evidence): +0.00016 hartree for both waters,
  6 s each.

**What is kept.** IPs already computed directly stay in the result files; the method string of each IP says which
kind it is. Mixing them is covered by the check: by construction the two kinds agree within the bound.

**Run (queue, CPU, one job after the other; from the workspace root, in this repository's worktree):**

```sh
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py ip-check --ref tools/qm/results/ai1_s66.json \
    --out tools/qm/results/ai1b_ip_check.json
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --ids 1 4 20 44 --levels saptdft-adz saptdft-atz \
    --ip fp --ip-check-json tools/qm/results/ai1b_ip_check.json --out tools/qm/results/ai1_s66.json
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py li --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json \
    --solvents EC DMC EMC PC --levels saptdft-adz saptdft-atz \
    --ip fp --ip-check-json tools/qm/results/ai1b_ip_check.json --out tools/qm/results/ai1_li.json
```

They replace queue jobs `ee8a` (S66, direct IPs, running since 2026-12-07 20:45) and `7779` (Li⁺, direct IPs).
`ai1_s66.json` here is ee8a's file as of 2026-12-08 ~10:30, with the direct IP of S66-20 A.
Submitted 2026-12-08 at p2: `j20261208-090358-0e9d` (check), `…-62bd` (S66), `…-d8e5` (Li⁺), each after the one before.
`ee8a` and `7779` were cancelled at 2026-12-08 09:09Z.

**Check result (`results/ai1b_ip_check.json`, job 0e9d): pass.** Largest |IP_fp − IP_direct| 0.00092 hartree
(N-methylacetamide; the waters 0.00016, acetic acid 0.00015). Wall time 40 min against 10.8 h (N-methylacetamide) and
8 min against 1.9 h (acetic acid).

**Second variant, `fp-vdz` (planned after that result, before its own check).** The fp timings follow o³v⁴ of the
CCSD(T) step (acetic acid → N-methylacetamide predicted 4.1×, measured 5.0×). For the Li⁺ solvents that still gives
about 19 h (EMC about 9 h). `fp-vdz` runs the CCSD(T) step in cc-pVDZ and takes the diffuse functions and the basis
increment from MP2: E = E_CCSD(T)/cc-pVDZ + [E_MP2/aug-cc-pVTZ − E_MP2/cc-pVDZ]. Expected about 2 h for the four
solvents.
- **Same check, same bound** (0.004 hartree against every direct IP), run as its own job;
  `--ip fp-vdz` refuses a check file of another variant.
- Smoke test, water (not the evidence): +0.00080 hartree.
- **If it passes**, the Li⁺ part runs with `fp-vdz`. Job d8e5 (Li⁺ with `fp`) then finds every level done and ends at
  once. **If it fails**, the `fp-vdz` Li⁺ job never starts (its prerequisite is not done) and d8e5 runs as planned.
- S66 stays with `fp` (job 62bd was running when this was written).

**Check result (`results/ai1b_ip_check_vdz.json`, job 25d1): pass.** Largest |IP_fp-vdz − IP_direct| 0.0022 hartree
(N-methylacetamide; the others 0.0008). N-methylacetamide in 6.5 min against 10.8 h.

**Li⁺ job a557 (2026-12-08): stopped by an intermittent SVD failure, not by the IPs.**
- Li⁺ EC (both levels) and Li⁺ DMC (aug-cc-pVDZ) finished. Li⁺ DMC at aug-cc-pVTZ failed inside Psi4's SAPT(DFT)
  dispersion: `np.linalg.pinv` of monomer A's FDDS matrix raised "SVD did not converge".
- With bare Li⁺ as monomer A, every SAPT(DFT) run prints "Intel MKL ERROR: Parameter 2 was incorrect on entry to
  DORGQR"; no S66 run does. The hand rerun below computed no IP and printed it too, so it comes from SAPT(DFT) itself,
  not from the Li²⁺ UHF as the AI-1c smoke note supposed. That it comes from this `pinv` is likely, not shown. Five of
  six Li⁺ runs succeeded anyway. *(2026-12-22: it comes from the QR that feeds this `pinv`, and the runs that
  "succeeded" are not valid either; see "Plausibility check" below, issue #118.)*
- The same input, run again by hand with the stored GRAC shifts (2026-12-09, outside the queue, which was down),
  succeeded: −45.03 kcal/mol in 7 min. That number is not recorded as a result; the queued job recomputes it.
  *(2026-12-22: the queued job 22c0 stored −44.35 kcal/mol. No output file of the hand rerun was found, so the
  difference cannot be checked.)*
- **Change:** `saptdft_retry` runs a level once more after this one error and records `attempts: 2` and the first
  error in the result. Psi4 and its numerics are unchanged; a second failure stops the job as before.
- **Rerun:** a new Li⁺ job with `fp-vdz` at priority 3. It skips the finished levels and the stored IPs. The
  fallback job d8e5 (`fp`, priority 2) then finds every level done.

### Outcome (2026-12-09, corrected 2026-12-22): no SAPT(DFT) variant passes; the fitting level stays SAPT2+(3)δMP2

By the rule of 2026-12-06 (judged against `cbs-cv` for the Li⁺ systems, AI-1c). Deviations from the reference
(kcal/mol), fixed 0.770 / `-disp` variant; bold: outside the band:

| system | reference | band | aDZ | aTZ |
|---|---|---|---|---|
| S66-1 | −4.92 | 0.50 | **+0.63 / +0.62** | +0.25 / +0.25 |
| S66-4 | −8.11 | 0.50 | **+1.10 / +1.03** | +0.47 / +0.42 |
| S66-20 | −19.10 | 0.50 | **+2.83 / +2.57** | **+1.41 / +1.20** |
| S66-44 | −2.01 | 0.50 | +0.02 / −0.02 | −0.27 / −0.30 |
| Li⁺ EC | −52.64 | 1.05 | invalid | invalid |
| Li⁺ DMC | −45.52 | 0.91 | invalid | invalid |
| Li⁺ EMC | −46.35 | 0.93 | invalid | invalid |
| Li⁺ PC | −53.93 | 1.08 | invalid | invalid |

- **The Li⁺ rows are invalid** (issue #118, "Plausibility check" below): with bare Li⁺ as a monomer, Psi4's coupled
  dispersion collapses. Their values stay in `results/ai1_li.json`, marked `invalid`; `ai1_report.py` shows them
  marked and counts them as missing.
- **What the verdict rests on now:** the aDZ variants fail on S66-1, S66-4 and S66-20; the aTZ variants fail on S66-20
  alone (+1.41 / +1.20 against a band of 0.50). A variant must pass every system, so no Li⁺ result, valid or not, can
  change the verdict. The EC − DMC condition cannot be judged for SAPT(DFT) and is not needed. The S66-20 runs show
  no sign of the Li⁺ fault (Disp20/Disp20,u 0.69 and 0.71, no MKL message).
- **The IPs do not decide it.** The largest focal-point error found by the checks, 0.0022 hartree, moves a total by
  about 0.01 kcal/mol. The smallest failing margin is 0.12 kcal/mol (S66-1, aDZ, `-disp`); the aTZ variants miss by
  0.70 or more (S66-20).
- **Pattern:** SAPT(DFT) underbinds S66-1, S66-4 and S66-20, and the deviation shrinks by about half from aDZ to aTZ,
  as an incomplete basis would do it. S66-44 (ethene–pentane, bound by dispersion) does not follow it: within 0.02 at
  aDZ, and it overbinds at aTZ (−0.27 / −0.30). A larger basis or a basis-set extrapolation of SAPT(DFT) is not in the
  rule. It would be a new level with its own rule, and no longer cheaper than AI-1's (EC aTZ already took 5 min).
- **Fitting level for AI-2: SAPT2+(3)δMP2/aug-cc-pVTZ**, AI-1's level against the same reference. It is no longer
  provisional.
- *Corrected 2026-12-22 (#118). The first version had Li⁺ EC (aDZ +2.08 / +2.06, aTZ +1.18 / +1.13) and Li⁺ DMC aDZ
  (+1.93 / +1.91) as failures, and said that every variant fails on at least two systems and that SAPT(DFT)
  underbinds every system. Those statements rested on the Li⁺ rows, and S66-44 was still running. The verdict and
  the fitting level are unchanged.*

### Plausibility check: bare Li⁺ breaks the coupled dispersion (issue #118, 2026-12-22)

**Finding**, from the stored Psi4 outputs ("Time Integration" tables) and the queue's job logs:

| runs | Disp20/Disp20,u, totals | per frequency, three lowest | MKL "DORGQR" message |
|---|---|---|---|
| S66 1, 4, 20, 44, aDZ and aTZ (8) | 0.686–0.781 | 0.63–0.77; aDZ and aTZ of a system within 0.02 | none (3 job logs) |
| Li⁺–EC, DMC, EMC, PC, aDZ and aTZ (8) | 0.0055–0.056 | 0.0010–0.025; aDZ and aTZ of a system up to 3.5× apart | every run (9 of 9 attempts) |

- With the fixed scaling, the total dispersion of every Li⁺ run is repulsive (+0.005 to +0.055 kcal/mol). The SAPT
  levels of AI-1 give these complexes −0.29 (SAPT0) to −0.79 kcal/mol (SAPT2+(3)δMP2).
- The uncoupled frequency integral matches Psi4's analytic Disp20,u to 0.03–0.14 % in every run, Li⁺ included. The
  frequency grid is fine; the coupling step fails.
- **Mechanism, read in Psi4 1.9.1's source (not tested with a memory checker):** for the hybrid kernel,
  `FDDS_Dispersion::QR` (`libsapt_solver/fdds_disp.cc`) factorizes each monomer's (ar|Q) matrix, nocc·nvir rows by
  NAux columns, with DGEQRF, copies an NAux × NAux upper triangle as R, and calls DORGQR with M = nocc·nvir and
  N = NAux. DORGQR needs M ≥ N. Bare Li⁺ has one occupied orbital, so nocc·nvir = NBF − 1 lies below NAux in all 8
  runs (196 against 625 for Li⁺–EC/aDZ up to 551 against 1211 for Li⁺–EMC/aTZ). In every S66 run it lies above
  (closest: water in S66-1/aDZ, 385 against 236). With M < N, DORGQR rejects its second argument (the MKL message),
  and the rows of R beyond M are not part of the factorization: they are read from the neighbouring storage, the last
  ones from past the end of the array. R enters `np.linalg.pinv` in `sapt_mp2_terms.df_fdds_dispersion` and from there
  the coupled dispersion. That would explain the collapse, the SVD failure of job a557 and the poor reproducibility as
  one fault. Here only the shapes and the message are shown. The same fault is open upstream as
  [psi4/psi4#3681](https://github.com/psi4/psi4/issues/3681) (since 2026-11-30): there it is shown by rebuilding the
  hybrid-kernel matrices without the QR (He⋯Ar), with a proposed fix (an economy QR).
- **Small check** (2026-12-22, Li⁺–water at Li–O 1.85 Å, aug-cc-pVDZ, the Psi4 1.9.1 image, 2 threads): NBF 64,
  NAux 219, so nocc·nvir = 63 < NAux, and the MKL message appears. Disp20/Disp20,u = 0.770, which looks plausible. Two
  identical runs gave Disp20 = −0.38397 and −0.38389 mEh, with Disp20,u equal in every printed digit. Without the
  hybrid kernel (`sapt_dft_do_hybrid false`, no QR): 0.839. So the fault does not always collapse the dispersion.
- **Not evidence:** the hand rerun of Li⁺ DMC/aTZ ("Li⁺ job a557" above), whose output was not found.

**Decision: all 8 Li⁺ SAPT(DFT) results are invalid.** They keep their values in `results/ai1_li.json` and carry
`invalid` (the reason) and `disp_ratio_check`. Not affected: the fitting level SAPT2+(3)δMP2 (Psi4's SAPT module, no
FDDS), `cbs`, `cbs-cv`, the Li⁺ curves of `li_scan.py`, and every fit. No record outside this README and the report
used the Li⁺ SAPT(DFT) values (checked 2026-12-22: docs/research, docs/design, docs/decisions, docs/tasks.toml).
docs/STATUS.md's entry of 2026-12-09 repeats the old Li⁺ numbers and "underbinds throughout"; this section supersedes
it.

**Check in `ai1_ladder.py`.** *Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation
of 2026-12-21; open to overrule.*
- Every SAPT(DFT) result stores `disp_ratio_check`. Outside 0.5 ≤ Disp20/Disp20,u ≤ 1.0
  (`ai1_common.DISP_RATIO_RANGE`), the result is saved with `invalid` and its values, and the job stops with exit code
  1, so it lands on the queue's failed list instead of passing as good. A requeued job skips the flagged level. The
  retry of a crashed run stays; an implausible run is not retried, because all 8 Li⁺ runs collapsed.
- **Why this range:** coupling removed 22–31 % of the uncoupled dispersion in the 8 valid runs and 94–99.5 % in the
  Li⁺ runs. The range allows 0–50 %, about 20 points beyond the valid runs on either side, for system classes not
  run yet (anions, larger solvents). Its lower end lies 9× above the largest collapsed ratio. Above 1.0, coupling would
  increase the dispersion, which no run shows.
- **Rejected:** a narrow band around the issue's "about 0.7", which left out S66-1 and would reject the valid water
  dimer (0.76–0.78); a lower bound only, which would let a ratio above 1 through unseen; a retry, since the collapse
  is systematic; a flag without a stop, which nobody would see in the queue.
- **What would change it:** a SAPT(DFT) run outside the range that another test shows to be valid (for example its
  dispersion against the SAPT2+ family's), a published range of Disp20/Disp20,u for such systems, or a fixed Psi4.
- **Not a full guard:** a monomer with nocc·nvir < NAux goes through the faulty QR even when the ratio looks
  plausible (Li⁺–water above). Until Psi4 handles that case, SAPT(DFT) results with such a monomer (bare Li⁺) are not
  used. None is planned: AI-1b is decided.
- **Upstream:** no new report; psi4/psi4#3681 already covers it. A short comment with the Li⁺ numbers (a near-total
  collapse, not the 20 % error of the He⋯Ar case there) is drafted; posting it is the author's step. A Psi4 release
  with that fix would allow the Li⁺ runs to be judged again.

## AI-1c: a core-consistent reference for the Li⁺ systems

Written 2026-12-06, after the Li⁺ part of AI-1 and before any `cbs-cv` number. Decided under the author's delegation.

**Finding (from the Psi4 outputs, not from the energies):**
- Psi4's SAPT does not freeze the 1s of bare Li⁺: it has no valence shell (`FOCC A = 0` in every Li⁺ SAPT run). SAPT
  therefore contains the Li⁺ core correlation; its dispersion is −0.3 to −0.8 kcal/mol, and would be zero with the core
  frozen.
- The `cbs` reference freezes the Li 1s in the complex and gives Li⁺ alone its SCF energy, so it has none of it.
- The Li⁺ rows of gate 2 thus compared different quantities, against the "frozen core throughout" of the AI-1 protocol.
  The S66 rows are not affected.
- SAPT cannot be made consistent the other way. Psi4 does not freeze the only shell of Li⁺, and a frozen Li⁺ would have
  zero dispersion, which the force field cannot use (it needs a Li⁺ C6).

**Reference `cbs-cv`** (`ai1_ladder.py`, level `cbs-cv`):
- the S66 composite of `cbs`, step by step;
- Li in aug-cc-pwCVXZ (X = Q, T, D in the three steps), all other atoms in aug-cc-pVXZ;
- the Li 1s is correlated; the cores of all other atoms are frozen (`num_frozen_docc`), and each run checks that the
  frozen orbitals are exactly those below −5 hartree;
- counterpoise as before. Li⁺ alone is now correlated (two electrons).

**Rule (fixed now):**
1. Gate 2 and AI-1b are judged with `cbs-cv` on the four Li⁺ systems and `cbs` on S66, with unchanged bands. That
   judgment decides the fitting level (`reference(..., "cv")` in `ai1_common.py`).
2. The as-run outcome ("no level passes") stays in the report and here.
3. **Why:** gate 2 asks whether a SAPT level reproduces the best estimate of the interaction energy. A reference
   without the Li⁺ core correlation that SAPT contains is not that estimate.
4. **Caveat:** the rule was written after seeing the as-run Li⁺ numbers. The correction is likely to make the reference
   deeper (it did in the smoke test). That would shrink SAPT2+(3)δMP2's overbinding and enlarge SAPT2+'s underbinding,
   so it moves the levels in opposite directions and favours none of them by construction.

**Smoke tests (2026-12-06, 4 threads, not the evidence; Li⁺–water geometries, not systems of the set):**
- With the H atoms toward Li⁺: `cbs` +25.59 and `cbs-cv` +24.35 kcal/mol. The MP2 correlation part changed from −0.86 to
  −2.00; the frozen orbitals were 1 (complex), 0 (Li⁺) and 1 (water).
- O toward Li⁺ (Li–O 1.93 Å): `cbs` −33.02, `cbs-cv` −33.81 kcal/mol (−0.79). SAPT(DFT)/aug-cc-pVDZ −32.49 kcal/mol,
  with a Li⁺ GRAC shift of 0.38 hartree.
- The SAPT(DFT) path for bare Li⁺ ran through. MKL printed "Parameter 2 was incorrect on entry to DORGQR" once, which
  is probably the one-electron UHF of Li²⁺ (no β orbital). The energies were unaffected: Li²⁺ came out at −4.4999
  hartree against the exact −4.5. *(2026-12-09: not the UHF; it comes from SAPT(DFT) itself, see "Li⁺ job a557"
  in the AI-1b amendment.)*

**Run (queue, CPU; after the AI-1b Li⁺ job, which writes the same file):**

```sh
bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py li --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json \
    --solvents EC DMC EMC PC --levels cbs-cv --out tools/qm/results/ai1_li.json
```

**Result (2026-12-07, job `j20261207-142537-f011`, finished 19:41Z; 16 threads, Psi4 1.9.1):**

| system | `cbs` (Li 1s frozen) | `cbs-cv` | `cbs-cv` − `cbs` | wall (h) |
|---|---|---|---|---|
| Li-EC | −51.44 | −52.64 | −1.21 | 0.44 |
| Li-DMC | −44.26 | −45.52 | −1.26 | 0.69 |
| Li-EMC | −45.07 | −46.35 | −1.28 | 2.50 |
| Li-PC | −52.70 | −53.93 | −1.22 | 1.62 |

kcal/mol. The log has no warning; each row records its frozen orbitals.
- **The correction is uniform:** −1.21 to −1.28 kcal/mol, so it shifts EC − DMC by only 0.05.
- **Gate 2 with `cbs-cv` (rule 1 above):** SAPT2+(3)δMP2/aug-cc-pVTZ **passes**: largest deviation −0.46 kcal/mol
  (Li-PC, band 1.08), EC − DMC −0.37 (limit 0.5); its S66 rows are unchanged. SAPT0 and sSAPT0 still fail (−2.85,
  −2.72; EC − DMC −2.3). SAPT2+ now fails by more, +2.15 (Li-PC), as the caveat expected.
- **Not yet the fitting level:** by the AI-1b rule, the cheapest passing SAPT(DFT) variant replaces it if cheaper. The
  report says "pending" until both SAPT(DFT) runs exist for every system (`gate2b`, `ai1b_complete`).
  - Before 2026-12-08 the report named AI-1's level as soon as `cbs-cv` existed, even with AI-1b only partly run.
    That was a bug in `ai1_report.py`, fixed with a test.
  - The fitting level so far is SAPT2+(3)δMP2/aTZ. Its measured cost: 16 799 s over the eight systems.
- *(2026-12-09: AI-1b is decided, no SAPT(DFT) variant passes, and the fitting level stays
  SAPT2+(3)δMP2/aTZ; see "Outcome" in the AI-1b section.)*

## POL-R1: the QM inputs of the recalibrated polarizable model (POL-D6)

Design: [POL-R1-qm-inputs.md](../../docs/design/POL-R1-qm-inputs.md) (merged as #57). Implementation 2026-12-12 by agent
`pol-r1`. Species: the target electrolyte, EC, DMC, EMC, VC, Li⁺, PF₆⁻ (PC is in the design but not in the target; its
inputs can be written with `pol_r1_inputs.py --species PC` and run the same way).

**Open questions of the design (Q1–Q8).** The author merged #57 on 2026-12-11 without separate answers, and
polarizability.md §8 holds none for them. Every one is taken as the design recommends: Q1 D3 in the image (yes:
`Dockerfile.d3`), Q2 snapshot means, Q3 our RESP for PF₆⁻ (CL&P reported), Q4 the Li⁺–F override allowed, Q5 r_CoM from
new fixed-charge runs with R1 charges with the M1 trajectories as the check, and PF₆⁻–PF₆⁻ = 1.0 (author, 2026-12-11),
Q6 the proposed bands, Q7 variant S first, P as fallback, Q8 yes.

**#76: Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).** The table in
[polarizability.md §4, "R1 choices of #76"](../../docs/design/polarizability.md) checks every choice of this section against
the finished results and the literature. In short:
- confirmed: Q1, Q2, Q4, Q5, Q7, Q8, PF₆⁻–PF₆⁻ = 1.0, choices 1, 3, 8 and 9 below, and the face motif;
- **two changes, both implemented in `pol_r1_params.py`:** PF₆⁻ charges from the ESP fit without the RESP restraint (P +1.139 instead of +0.776 e; the
  restraint doubles the ESP RMS), and EMC charges from a joint RESP over cc-g and cc-t, which lie 0.04 kcal/mol apart;
- Q6: the q' and lumped-α reproduction bands are missed. The bands stay as written, and the misses are recorded as misses.

### Files

| file | where it runs | what |
|---|---|---|
| `pol_r1_common.py` | both | constants (CODATA 2018), MK points, two-stage RESP, α-V split, Eq. 14, conformer and scan geometry |
| `pol_r1_inputs.py` | host | `r1_inputs/<species>.json` from the builder templates (atom order, names, bonds, conformer starts) and `r1_inputs/li_starts/*.xyz` |
| `pol_r1_monomer.py` | Psi4 image `ucmd-psi4:1.9.1-d3` | `minima` (geometry, descriptors, ESP), `free-atoms`, `snapshots` |
| `li_scan.py` | Psi4 image | Li⁺ curves: `mp2cbs-cv` at every point, δCCSD(T)/aDZ at three, reuse of AI-1c `cbs-cv` at the minimum |
| `pol_r1_params.py` | host | `results/r1_params.json`, the file the builder source `qm-pol` reads |
| `test_pol_r1.py` | host | 20 tests: RESP recovery, rotation invariance, equivalence, α split, Eq. 14 against the paper's own tables, geometry |
| `Dockerfile.d3` | | the base image plus `simple-dftd3` (installed with `--freeze-installed`: Psi4, libint, libxc unchanged) |

Changes to the existing code, backward compatible: `ai1_ladder.cbs(steps=...)` runs a subset of the composite (the full
composite gives the same keys and numbers as before, checked on Li⁺–water: −34.385 kcal/mol); `li_binding_qm.py
--partner-charge −1` and `ai1_common.li_dimer_geometry(partner_charge)` for Li⁺–PF₆⁻; `run_psi4.sh` takes
`UCMD_PSI4_IMAGE` and passes the image ID and the git state into the results' provenance.

### Choices the design leaves open (recommendations; the author decides)

1. **MK radii.** The design names Singh & Kollman's shells, not the radii. H, C, N, O use the Merz–Kollman values
   (1.20, 1.50, 1.50, 1.40 Å); Singh & Kollman 1984 is not in `../Lit` and is still to be read. That set has no F and
   P, so PF₆⁻ uses Mantina et al. 2009 (qcelemental, in the image). The ESP is stored on both point sets, so the other
   choice costs no QM. *Recommended: MK for the carbonates, Mantina for PF₆⁻.* (#76: MK charges are closer to the
   paper's SI Table 7, RMS Δq EC 0.073 against 0.095 e, DMC 0.044 against 0.066.)
2. **Which conformer is "lowest"**: by the M06-2X/aug-cc-pVTZ energy (the better level), not the geometry level.
3. **EMC conformers**: the design names four but not on which side "cis-trans" is trans; six starts are run (cc, ct
   methyl-trans, tc ethyl-trans, each with the ethyl C–O–C–C trans or gauche), deduplicated by heavy-atom RMSD < 0.1 Å
   and |ΔE| < 1e-5 hartree. (#76: all six are distinct minima; cc-g and cc-t are 0.04 kcal/mol apart, and their
   single-conformer RESP charges differ by up to 0.07 e. Decided: a joint RESP over both.)
4. **RESP stage 1** equivalences all topologically equivalent atoms except the CH₂/CH₃ groups, which stage 2 refits
   (Bayly 1993 as summarized in the design); hydrogens are never restrained.
5. **Dipole origin**: the centre of mass (matters only for PF₆⁻ off its minimum).
6. **Free atoms**: UKS at the ground-state multiplicity (Psi4's MBIS table: H 2, C 3, O 3, F 2, P 4); the
   open-shell field runs converge the density to 1e-6 (at 1e-9 the C atom oscillates in some field directions; at 1e-6
   ±F give opposite dipoles to 1e-14). The α of the degenerate atoms is anisotropic (broken symmetry); its trace/3 is
   used, as the design says ("averaged over the field directions").
7. **The B0 benchmark** of the design (EMC cis-cis) is replaced by the `--checks` of the VC job, the smallest
   molecule: same checks (F = 0.002, B3LYP5 finite field against CPKS, `b3lyp` against `b3lyp5` ESP), and every step's
   wall time is in every result file.
8. **LJ in qm-pol**: the design says R1 keeps "OPLS-AA bonded and LJ of our packages". The source takes the base set's
   LJ (LigParGen for the carbonates, VC included; CL&P for PF₆⁻) and Dang's Li⁺ LJ as R0. R0 itself uses SI Fig. 2's
   LJ; whether R1 should keep Fig. 2 where it exists is a question. *Recommended: the base set throughout, the only
   choice that covers VC from one family.* (#76: for EC, EMC, DMC and PF₆⁻ the base set's LJ equals SI Fig. 2's type by
   type, so the choice only matters for VC. The Li⁺ is Dang's in both cases, not the base set's Jensen & Jorgensen Li⁺.)
9. **Li⁺ Drude particle**: the design (§2.3) says Li⁺ gets none in R1, but the corrected plan (2026-12-11) gives Li⁺ one
   in R0, and the builder refuses to mix polarizable and non-polarizable molecules. *Recommended: Li⁺ keeps a Drude
   particle with our QM α (M06-2X/aug-cc-pwCVTZ; smoke test 0.0290 Å³ against the printed 0.019 Å³ of OPLS&Pol
   SI Table 9, p. S24, verified in #84).* (#76: the free-ion value is 0.192486 a.u. = 0.0285 Å³, Mitroy, Safronova &
   Clark 2010, Table IV, so ours is +1.8 % and the printed 0.019 is −33 %. q_D is 0.296 e, the smallest Drude charge
   of the model, so it adds no #73-type precision problem. The α choice moves Li⁺ binding by < 0.05 kcal/mol.)

### Smoke tests (2026-12-12, 4 threads, shared CPU; not evidence)

- `minima --species VC --checks` at def2-SVPD/def2-SVP: B3LYP5-D3(BJ) optimization 70 s; A = 6.21 Å³, μ = 4.74 D;
  RESP charges symmetric (C=O C +0.80, O −0.51), relative ESP RMS 0.13 (MK) and 0.10 (Mantina).
- At aug-cc-pVTZ (322 functions), one M06-2X finite-field SCF of VC took about 1.3 min on 4 threads.
- `free-atoms` at def2-SVPD: all five converge (H 4.44, C 10.72, O 5.11, F 3.47, P 23.08 a.u.), 5 s each.
- Li⁺ at M06-2X/aug-cc-pwCVTZ: α = 0.0290 Å³.
- Li⁺–PF₆⁻: the frozen-core check of `cbs-cv` passes on the face start (11 frozen orbitals in the complex and in PF₆⁻,
  all below −5 hartree), so P 2p counts as core as intended.
- `li_scan.py` on a made-up Li⁺–water complex: the reuse of an `ai1_ladder.py` `cbs-cv` at the minimum and new
  `mp2cbs-cv` + δ points work end to end.

### Queued jobs (2026-12-12, CPU, `--as pol-r1`, 12 threads)

Estimates scale the measured VC descriptor step (M06-2X/aug-cc-pVTZ, 1 + 6 SCF + MBIS: 466 s on 12 threads,
322 basis functions) by (basis functions)³, and the Li⁺ points by the `cbs-cv` timings of `ai1_li.json` (16 threads)
× 1.3. Every job resumes from its JSON.

| job | content | estimate | writes |
|---|---|---|---|
| 72a7, 649d | free atoms; Li⁺ α | done (1 min) | `r1_free_atoms.json`, `r1_minima_Li.json` |
| 85cf | VC minimum, descriptors, ESP, B0 checks | 35 min | `r1_minima_VC.json` |
| a45a, 3fb8, 16c9, 2a0d | EC, PF₆⁻, DMC (2 starts), EMC (6 starts) | 20 min, 15 min, 45 min, 3 h | `r1_minima_<SP>.json` |
| 79b9, 3115, 6018, 1ca6, 2765 | 10 snapshots each: VC, EC, PF₆⁻, DMC, EMC | 1.3, 2, 1.7, 3, 5 h | `r1_snapshots_<SP>.json` |
| cc05 | Li⁺–VC MP2/aTZ minimum | 20 min | `r1_li_minima_mp2_aug-cc-pvtz.json` |
| 39f2 | Li⁺–PF₆⁻ MP2/aTZ minima, face, edge, vertex | 3–5 h | the same file |
| fe4d | `cbs-cv` at the four new minima | 5 h | `r1_li_cbs_cv.json` |
| 1860, c43a, 6ed4 | curves EC, DMC (with the held-out δ at +0.45 Å), EMC | 2.2, 3.3, 7.8 h | `r1_li_scan_<SP>.json` |
| f2cf, 7650 | curves VC, PF₆⁻ (face, along Li–P), after fe4d | 1.7, 3 h | `r1_li_scan_VC.json`, `r1_li_scan_PF6FACE.json` |

Total about 45 CPU h. Not queued yet: the off-axis points (L5), the α-P probes (R1-M3, a cross-check), the r_CoM runs
(GPU, they need the R1 charges: `qm-pol` with `fixed_charge = true`), and the Li⁺ override fit, which needs the curves.

## R1-t: relaxed torsion scans (`torsion_scan.py`)

Design: [R1-t-torsions.md](../../docs/design/R1-t-torsions.md) §2. Scan definitions, levels, grid and check thresholds:
`torsion_scans.toml`, **proposed, pending the author**. Scans EMC's φ_Me, φ_Et and χ and DMC's φ (its other side is
equivalent), plus the ethyl methyl rotor as a check. Each point holds the dihedral with optking's `frozen_dihedral` and
optimizes the rest at r1_minima's geometry level, then takes a single point at its energy level; the Psi4 backend calls
`pol_r1_monomer.py`'s functions, so the end points must reproduce r1_minima's gaps (`report` checks this).

```sh
UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh tools/qm/torsion_scan.py \
    run --scan DMC-phi --out tools/qm/results/torsion_scan_DMC-phi.json [--no-energy]
tools/oracle/.venv/bin/python tools/qm/torsion_scan.py plan --scan EMC-chi        # steps, mirror check (host)
tools/oracle/.venv/bin/python tools/qm/torsion_scan.py report tools/qm/results/torsion_scan_*.json
tools/oracle/.venv/bin/python -m pytest tools/qm/test_torsion_scan.py             # 23 host tests, fake backend
```

- Resumes from its JSON after every optimization and single point; refuses a file whose definition differs.
- `--no-energy` is proposal E's step 1 (geometry level only); a later run without it adds the single points.
- `--geom-level`/`--energy-level` override the levels and mark the file `smoke`.
- **Smoke test (2026-12-30, 4 threads, not evidence):** DMC φ at HF/STO-3G, 3 points, 32 s. The frozen dihedral ends at
  its grid value (0.000005°, 15.000000°, 30.000000°); relative energies 0, 2.04, 7.34 kJ/mol.
- **DMC step 1 (2026-12-31, queue job `j20261230-212456-9b7e`; author's go 2026-12-30):** `--scan DMC-phi --no-energy`,
  13 relaxed points at B3LYP5-D3(BJ)/def2-SVP, 279 s on 12 threads; `results/torsion_scan_DMC-phi.json` (git head
  c5722b4, clean). Relative energies (kJ/mol) at φ = 0, 15, …, 180°: 0, 2.55, 9.39, 18.79, 28.83, 36.75, 40.01,
  38.02, 32.39, 25.10, 17.90, 12.68, 10.79. The barrier is at 90° (40.0 kJ/mol). End-point check (`report`, proposed
  band 0.5 kJ/mol): cis-cis 0.00 and cis-trans 10.79 against r1_minima's 0.00 and 10.79, both pass. Geometry level only:
  no M06-2X single points yet, so no profile for a fit.
- **Full set (author's go 2026-12-31):** queued with the levels above. On the author's answer to design §5 Q2,
  `EMC-phi_me` and `EMC-phi_et` use the full circle, −165…180° (24 points each), because +φ and −φ are different
  conformers on cc-g. `DMC-phi` gets its single points on the step-1 file. The fit's weights and bands (Q3, Q4) and
  the order of M1-t (Q1) are still open.
