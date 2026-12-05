# Session summary 2026-12-05 (Jo, with GitHub Copilot)

For the author. Everything below is on pushed `jo/*` branches; nothing is merged, `main` is
untouched, `docs/STATUS.md` and `docs/tasks.toml` are untouched. All branches are meant as draft
pull requests into `main`; Jo opens them. Agents: GitHub Copilot (Claude Opus 5.5) with Kimi K3
subagents; every quantitative subagent result was rerun or rechecked before commit.

## 1. Decision of the day

**Ab initio is the top goal** (discussed between Jo and the author today). Recorded as
**ADR 0024 (proposed)** on `jo/ab-initio-goal`: no model parameter is fitted to experimental data;
experiment (ρ, ΔH_vap, n_D, η, κ, D±, t₊, TDF, Raman) is held-out validation with criteria fixed
before the runs. The ADR lists every experimental input of the current model with its QM
replacement, a roadmap R1–R8, risks and questions **Q24.1–Q24.8**. The most urgent one is
**Q24.5**: finish the approved SC-7 EMC refit as the last experimental fit, or drop it.

## 2. Branches

### UnitcellMD

| branch | content | state |
|---|---|---|
| `jo/ab-initio-goal` | ADR 0024 (proposed); reviewed against the repo, fixes applied | needs your sign-off |
| `jo/9-a9-vdos-ir-design` | design note A9 (ucmd-analysis#9, step 1) | review |
| `jo/10-a10-raman-design` | design note A10 (ucmd-analysis#10) | review |
| `jo/drude-lj-qm-design` | design note R5/R6: LJ from QM, Drude polarization; questions Q8.1–Q8.10 | review |
| `jo/qm-polarizability` | R1/R2: `tools/qm/polarizability.py` (finite-field α and 6N central-difference ∂α/∂x in Psi4, model file per A10 §3), `zeta_ab_initio.py` (ζ = 1/n from Lorentz–Lorenz with QM α at the model's own density) | code + tests; Psi4 not run |
| `jo/qm-resp` (on qm-polarizability) | R3: `resp.py` (Merz–Kollman surfaces, two-stage RESP, equivalence groups), `apply_charges.py` (charges into a copy of a builder TOML), `zeta_ab_initio.py --system` | code + tests; Psi4 not run |
| `jo/r5-dimer-lj` (on qm-resp, without apply_charges) | R5 tooling: `dimers.py` (seeded rigid-monomer scans, CP interaction energies in Psi4), `lj_fit.py` (per-type σ, ε with geometric mixing fitted to E_QM − E_Coul) | code + tests; Psi4 not run; adds scipy on the host |
| `jo/r4-li-pair-fit` | R4/IM-A0 A0.1: `tools/ffcheck/li_pair_fit.py` and `results/li_pair_fit.json` (215 KB, the full map; can be cut) | **run** (CPU, OpenMM 8.6.1) |

### ucmd-analysis

| branch | content | tests |
|---|---|---|
| `jo/10-raman-core` | `spectra.py` (unbiased FFT ACF, Hann lag window, cosine transform with exact sum rule 2c∫₀^∞S dν̃ = C(0), harmonic correction column), `raman.py` (I_iso, I_VH = Tr δβδβ/10, I_VV, lab-frame check column, band areas, ρ); constants c, h | 87 |
| `jo/a9-chunked-reader` | `read_h5md_chunks` (same semantics as `read_h5md`) | 82 |
| `jo/a11-salt-diffusion` | **D±** = (2k_BT·TDF/c)·det L⁰/(L⁰₊₊+L⁰₋₋−2L⁰₊₋) in the solvent frame; COM→SOL transform of L checked against `frames.sol_from_com`; `transport --tdf`; TDF = `TDF_newman` | 78 |
| `jo/10-raman-assembly` (core + chunks) | `raman_model.py`: model-file reader, mass-weighted Kabsch/Eckart frame, first-order α per molecule, Li⁺-bound/free series (instantaneous state), CLI `ucmd-analyze raman`, ucmd-table | 104 |
| `jo/9-ir-vdos` (core + chunks) | `ir_vdos.py`: VDOS, IR from J = Σqv (σ = βS_J/(6V), αn = σ/(cε₀)), self/cross terms, CLI `ucmd-analyze spectra`, tables; tests A9.1–A9.3 incl. Hessian modes of a triatomic | 110 |

Merge order: `raman-core` → `chunked-reader` → `raman-assembly` and `ir-vdos` (both touch
`cli.py`, small conflict on the second); `salt-diffusion` is independent.

## 3. Result: R4, Li⁺ Lennard-Jones against the MP2 targets

Gas phase, fixed charges, OpenMM, targets `tools/qm/results/li_binding_mp2_aug-cc-pvtz.json`.
Packages built with the builder's insertion packer (no packmol on Jo's machine); they reproduce
the M0 binding energies of the ffcheck README to 0.001 kcal/mol.

- **A0.1 map** (223 (σ, ε) points): no single Li⁺ LJ puts EC, EMC, DMC and PC at the QM Li–O
  distance (± 0.02 Å) at once. Where it fits one solvent, EC − EMC is +1.7 to +3.2 kcal/mol
  against QM −6.24: wrong sign, at q_Li = 1 and 0.75.
- **Fit A** (one Li⁺ σ, ε): no interior optimum; the cost falls with ε up to the bound. EC and PC
  stay 10–11 kcal/mol under-bound, Li–O 0.05–0.09 Å short.
- **Fit B** (pair override per solvent, 2 parameters for 2 targets): needs ε ≈ 41–44 kJ/mol for
  EC and PC, about 60× the largest cited Li⁺ ε. The pair term then absorbs missing induction.

**Reading:** consistent with M4-0 and IM-A0 (the discrimination sits in the charges). Under
ADR 0024 this points to polarization (R6, Drude from QM α) rather than to pair overrides.

## 4. Issues and comments

Posted today: comments on UnitcellMD #8 (T3), #9 (T4), #10 (T5), #11 (T6), all numbers checked
against the repo; claims on ucmd-analysis #9 and #10. Note on #10: the Raman core was built
although #10 is `blocked`; this is stated in the claim and in the A10 note and needs your consent.

## 5. What could not be done here

- **Psi4:** no Docker on Jo's machine. Polarizability, RESP and dimer energies must run in the
  `tools/qm` image. Option names marked `[to be checked against Psi4 1.9.1 manual]` first
  (perturb_h/perturb_dipole, GRID_ESP, bsse_type).
- **R6 Drude:** spec change (Drude sites, Thole, dual thermostat) needs its own ADR.
- **R7 validation campaign, TDF of the electrolyte (NaCl known-answer test first):** GPU/queue.
- References marked `[to be ledgered]`: Bayly 1993, Singh & Kollman 1984, Schauperl 2020,
  Bondi 1964, Leontyev & Stuchebrukhov 2011, Kudin & Dymarsky 2005, QUBE/Cole 2016,
  Lamoureux & Roux 2003, Shoemake 1992.

## 6. Questions for the author

1. ADR 0024: sign-off, and Q24.1–Q24.8 (above all Q24.5, SC-7).
2. A9/A10 notes: approve or amend; consent to the early Raman core.
3. R5/R6 note: Q8.1–Q8.10 (DFT-D dimer curves primary, Drude conventions from OPLS&Pol, ζ = 1
   with Drude, spec 0.2.0).
4. Psi4 runs for EC, EMC, DMC, PF₆⁻, VC: polarizability (EC 366, EMC 546, DMC 438, PF₆⁻ 258,
   VC 294 field-perturbed SCFs) and RESP; QM level ωB97X-D/aug-cc-pVDZ (D1) or other.
5. `li_pair_fit.json`: keep the full map (215 KB) or a summary only.
6. Whether this summary file belongs in git (the open question of 2026-11-28 on Jo's files).
