# OpenMM oracle

Reference energies, forces and virials for UnitcellMD system packages, used **only for
validation** (PLAN.md D10). Nothing in the engine, builder or analysis may import it.

```sh
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest test_oracle.py     # the oracle checked against an independent NumPy implementation
.venv/bin/python make_references.py           # regenerate reference/ (committed)
```

| File | Content |
|---|---|
| `oracle.py` | package → OpenMM System (v0: Lennard-Jones with the engine's cutoff modes; bonded terms and PME in E2; spec 0.2 Drude particles and species ε scale) |
| `test_oracle.py` | OpenMM vs. NumPy brute force (energy 1e-10, forces 1e-9 relative); finite-difference strain virial; dispersion correction; spec 0.2 (below) |
| `make_references.py` | writes `reference/argon-864/lj-{truncate,potential-shift}-rc0.85.{json,-forces.npy}` for the engine tests (E1.7) |
| `requirements.txt` | pinned versions the references were produced with; scipy only for `tools/ffcheck` (`li_pair_fit.py`) |

Units: identical to the spec (nm, kJ/mol, amu), so nothing is converted.

## Spec 0.2: Drude particles and the species ε scale

`load_topology` reads spec 0.2 packages; `molecular_system` turns a polarizable package into atoms then Drude
particles (the extended order, system-package.md §4). The energy is split as the engine reports it: `coulomb`
(plain Coulomb of every charge site, PME or direct), `drude_spring`, and the short-range corrections `thole` and
`tang_toennies` of §5.4 "Periodic systems". `lj_tail_energy` is the dispersion correction with pair overrides and
K_LJ; `extended_positions` places the Drude particles. Relaxing the Drude particles is not the oracle's job
(`tools/ffcheck/fixed_structure.py` does it).

Tests (`test_oracle.py`, the Drude packages built at test time carry placeholder α and scale, not parameters):

| check | result | required |
|---|---|---|
| electrostatics, spring, LJ with K_LJ against a NumPy pair sum of the spec's formula (sites p, c, D; w; S; f_TT), 4 clusters incl. the spec fixture `drude-li-water` | passes | 1e-10 relative |
| forces against central differences (EMC dimer, damping and K_LJ) | passes | 1e-6 of the largest force |
| Drude particles on their cores = the q′ package without Drude particles, direct and PME | passes | 1e-10, 1e-9 |
| K_LJ tail by hand; equal to `lj_dispersion_correction_types` without a scale | passes | 1e-12 |
| PME dimer in a 6 nm box against the cluster | passes | 0.05 kJ/mol |
| fixed-charge molecule references (EMC, EC) unchanged | passes | 1e-12 |
| `ucmd singlepoint` of ucmd-engine eb50e42 (set `UCMD_DRUDE_ENGINE`), random Drude displacements of 0.01 nm | energy 2·10⁻¹⁶ (direct), 3–5·10⁻¹⁴ (PME, with and without tail); forces 2·10⁻¹⁶–1.1·10⁻¹⁴ (2026-12-30) | 1e-6, 1e-5 (the bridge's start-up check) |

The engine's `lj` includes the tail correction; the oracle keeps it separate.
