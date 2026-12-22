# What UnitcellMD can do, and where it is

One line per capability: what it does, how to call it, where the code is, how far it is tested, and where the
details are. This page only points. The details live in the linked READMEs, designs and reports, so update the
line here when a capability is added, changes status or moves.

**Status words:**
- **validated:** a report with numbers against an independent reference (OpenMM, an analytic case, a literature value);
- **tested:** unit or synthetic tests, no report yet;
- **experimental:** works, with known open issues;
- **no tests:** a helper script without tests;
- **planned:** designed or in PLAN.md, not on `main`.

Repositories: the umbrella repo [UnitcellMD](https://github.com/mines-of-morja/UnitcellMD) (this one: plan, spec,
tools, studies) and the components [ucmd-engine](https://github.com/mines-of-morja/ucmd-engine) (`E`),
[ucmd-builder](https://github.com/mines-of-morja/ucmd-builder) (`B`) and
[ucmd-analysis](https://github.com/mines-of-morja/ucmd-analysis) (`A`). The components are cloned inside the umbrella
repo ([CONTRIBUTING.md](../CONTRIBUTING.md)).

## Where to start

| Question | Document |
|---|---|
| What is it, how do I try it | [README.md](../README.md), step by step in [testing.md](testing.md) |
| What is done, what runs, what is open | [STATUS.md](STATUS.md) |
| Roadmap and acceptance criteria | [PLAN.md](../PLAN.md) |
| File formats, units, provider contract | [spec/](../spec/README.md) (version 0.2.1) |
| Why something is the way it is | [decisions/](decisions/) (ADRs), [design/](design/) (one note per task) |
| Rules for contributors and agents | [CONTRIBUTING.md](../CONTRIBUTING.md), [CLAUDE.md](../CLAUDE.md) |
| Simulations and their results | [studies/](../studies/README.md) |
| Open tasks | GitHub issues with the label `task`; list of record [tasks.toml](tasks.toml) |

## Building systems (`B`, `ucmd-build`)

| Capability | Call | Code | Status | Details |
|---|---|---|---|---|
| Recipe → validated system package (Packmol packing, same recipe and seed give the same package) | `ucmd-build build RECIPE -o PKG` | `B: src/` | validated | [B README](https://github.com/mines-of-morja/ucmd-builder#recipes), [B1 report](https://github.com/mines-of-morja/ucmd-builder/blob/main/validation/b1-openmm/REPORT.md), [design B1](design/B1.md) |
| Composition calculator: counts, box, achieved concentration | `ucmd-build compose RECIPE` | `B` | tested | [B README](https://github.com/mines-of-morja/ucmd-builder#recipes) |
| Force-field sources as plug-ins: `library` (OPLS-AA carbonates, SPC/Fw water, Rahman argon) | `ucmd-build sources`, `ucmd-build library` | `B` | validated | [ADR 0008](decisions/0008-pluggable-force-field-sources.md), [ADR 0009](decisions/0009-working-horse-force-field.md) |
| Polarizable OPLS&Pol (Drude sites, spec 0.2.0) for EC, EMC, DMC, Li⁺, PF₆⁻ | source `opls-pol` | `B` | tested | [B README](https://github.com/mines-of-morja/ucmd-builder#force-field-sources-are-plug-ins), [ADR 0026](decisions/0026-drude-polarization-in-the-spec.md) |
| GROMACS `.top`/`.itp` import (LigParGen, ATB, ACPYPE, OpenFF, CHARMM-GUI) | source `gromacs-top` | `B` | tested | [B README](https://github.com/mines-of-morja/ucmd-builder#force-field-sources-are-plug-ins) |
| Positions and cell of another package into a package of the same atoms (start states of Drude packages) | `ucmd-build positions PKG --from SRC -o OUT` | `B: src/ucmd_builder/positions.py` | tested | [polarizability.md §10](design/polarizability.md) |
| Package check, extended-XYZ export for viewers | `ucmd-build check`, `ucmd-build xyz` | `B` | tested | [B README](https://github.com/mines-of-morja/ucmd-builder#recipes) |
| GUI: build, 3D view, run with the engine, live plots, results, queue | `ucmd-builder/start-gui.sh` | `B` | tested | [B README](https://github.com/mines-of-morja/ucmd-builder#the-gui), designs [B2a](design/B2a.md), [B2c](design/B2c.md), [B2d](design/B2d.md) |
| Crystals, Wigner sampling, LAMMPS export | | | planned | [PLAN.md](../PLAN.md) (B1b) |

## Running MD (`E`, `ucmd`)

| Capability | Call | Code | Status | Details |
|---|---|---|---|---|
| Velocity Verlet; thermostats as operators: CSVR, Nosé–Hoover chains, Langevin BAOAB | `ucmd run run.toml` | `E: crates/ucmd-md` | validated | [argon report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/argon/REPORT.md), [theory.md](https://github.com/mines-of-morja/ucmd-engine/blob/main/docs/theory.md) |
| C-rescale barostat (NPT) | `[barostat]` in `run.toml` | `E: crates/ucmd-md/src/barostat.rs` | validated | [NPT argon report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/npt-argon/REPORT.md) |
| Constraints (RATTLE), e.g. rigid water | `constraints` in the system package ([system-package.md](../spec/system-package.md)) | `E: crates/ucmd-md/src/constraints.rs` | tested | [design E2](design/E2.md) |
| FIRE minimizer | `ucmd minimize` | `E: crates/ucmd-md` | tested | [E README](https://github.com/mines-of-morja/ucmd-engine#usage) |
| Classical force field: bonds, angles, dihedrals, LJ with exclusions and 1-4 scaling, pair LJ overrides; Coulomb direct, Ewald, PME | provider `force-field` | `E: crates/ucmd-providers-classical` | validated | [electrolyte report (M2a)](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/m2a/REPORT.md), [ADR 0015](decisions/0015-pair-lj-overrides.md) |
| Second, independent force-field implementation for cross-checks | provider `ucmd-ff` | `E: crates/ucmd-providers-ff` | validated | [E README](https://github.com/mines-of-morja/ucmd-engine#choosing-the-force-field) |
| External force programs (ASE, QM, ML) over the i-PI socket | provider `i-pi` | `E: crates/ucmd-providers-ipi` | validated | [i-PI report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/ipi/REPORT.md), [ADR 0007](decisions/0007-ipi-wire-conventions.md), [ADR 0023](decisions/0023-ipi-provider-and-start-state.md) |
| Exact checkpoints and restarts; bitwise identical on any machine and thread count | `ucmd run --restart` | `E: crates/ucmd-io` | validated | [ADR 0010](decisions/0010-swappable-hardware.md), [M2a report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/m2a/REPORT.md) |
| Single points, package from a checkpoint, energies along a trajectory | `ucmd singlepoint`, `ucmd export`, `ucmd rerun` | `E: crates/ucmd-cli` | tested | [E README](https://github.com/mines-of-morja/ucmd-engine#usage) |
| GPU runs through OpenMM (HIP or OpenCL; mixed or double precision), checked against the CPU engine at start | `[backend]` in the machine profile | `E: bridge/` | validated | [bridge README](https://github.com/mines-of-morja/ucmd-engine/blob/main/bridge/README.md), [E3.7 report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/e37-openmm/REPORT.md), [ADR 0012](decisions/0012-precision-tiers.md) |
| Pressure tensor on the GPU (for Green–Kubo viscosity) | `pressure_tensor` in the thermo output | `E: bridge/` | validated | [V-1 report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/v1-pressure-tensor/REPORT.md), [ADR 0022](decisions/0022-gpu-pressure-tensor.md) |
| Drude polarization: energies and forces in the CPU engine (single points) | `ucmd singlepoint --positions` | `E: crates/ucmd-providers-classical` | validated | [drude.md](https://github.com/mines-of-morja/ucmd-engine/blob/main/docs/drude.md), [POL-D3 report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/pol-d3-drude/REPORT.md) |
| Drude dynamics, NVT and NPT, on the GPU | `[drude]` in `run.toml` | `E: bridge/src/ucmd_bridge/drude.py` | experimental | [bridge README](https://github.com/mines-of-morja/ucmd-engine/blob/main/bridge/README.md#drude-particles-pol-d3-spec-020), [POL-D3p report](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/pol-d3p-npt/REPORT.md); mixed precision fails the start check, so runs use double ([#73](https://github.com/mines-of-morja/UnitcellMD/issues/73), [polarizability.md §8](design/polarizability.md)) |
| Drude dynamics in the CPU engine | | | planned | [polarizability.md](design/polarizability.md) |

## Analysing trajectories (`A`, `ucmd-analyze`)

Every number carries a block error; output is JSON. Full option list: [A README](https://github.com/mines-of-morja/ucmd-analysis#readme).

| Capability | Call | Code | Status | Details |
|---|---|---|---|---|
| Self-diffusion (Yeh–Hummer), Onsager L₊₊ L₋₋ L₊₋, κ, κ_NE, ionicity, t₊ in COM, SOL and VOL frames | `ucmd-analyze transport` | `A: transport.py, frames.py` | tested | [design A1.5](design/A1.5.md), [ADR 0013](decisions/0013-transference-frames.md) |
| Self-diffusion of neutral species (e.g. water) | `ucmd-analyze diffusion` | `A: msd.py` | tested | [A README](https://github.com/mines-of-morja/ucmd-analysis#readme) |
| Green–Kubo check of the Onsager coefficients (needs velocities) | `ucmd-analyze onsager-gk` | `A: green_kubo.py` | tested | [design A1.5 Green–Kubo](design/A1.5-green-kubo.md) |
| Onsager matrix of all species, Stefan–Maxwell Đ_ij and frictions 1/Đ_ij | `ucmd-analyze stefan-maxwell` | `A: stefan_maxwell.py` | tested (synthetic Đ, Green–Kubo vs Einstein) | [design A8](design/A8-spectra-and-stefan-maxwell.md) |
| Fickian salt diffusion D± (solvent frame; volume frame with ν_e) | `ucmd-analyze transport --tdf X [--nu-e-cm3-per-mol ν]` | `A: salt_diffusion.py` | tested | [design A11](design/A11-salt-diffusion.md) |
| Thermodynamic factor from partial structure factors | `ucmd-analyze tdf` | `A: thermodynamic_factor.py, structure_factor.py` | validated (binary LJ) | [design A1.7](design/A1.7-tdf.md), [A1.7 report](https://github.com/mines-of-morja/ucmd-analysis/blob/main/validation/a17-lj/REPORT.md) |
| Green–Kubo shear viscosity from the pressure tensor | `ucmd-analyze viscosity` | `A: viscosity.py` | tested | [design V-1](design/V-1-viscosity-gpu.md) |
| g(r) and coordination; density | `ucmd-analyze rdf`, `density` | `A: structure.py` | tested | [A README](https://github.com/mines-of-morja/ucmd-analysis#readme) |
| Ion clusters, Li⁺ first shell, residence times | `ucmd-analyze clusters`, `shell`, `residence` | `A: association.py` | tested | [A README](https://github.com/mines-of-morja/ucmd-analysis#readme) |
| Static dielectric constant; ΔH_vap | `ucmd-analyze dielectric`, `hvap` | `A: dielectric.py, hvap.py` | tested | [A README](https://github.com/mines-of-morja/ucmd-analysis#readme) |
| VDOS and IR spectrum | `ucmd-analyze spectra` | `A: spectra.py, ir_vdos.py` | experimental | [design A9](design/A9-vdos-ir.md); review points of [#82](https://github.com/mines-of-morja/UnitcellMD/issues/82) done or decided (state lines of A9) |
| Raman spectra from QM polarizability models | `ucmd-analyze raman` | `A: raman.py, raman_model.py` | experimental | [design A10](design/A10-raman.md); core accepted, the assembly's changes (review of [#82](https://github.com/mines-of-morja/UnitcellMD/issues/82)) parked until D8 of polarizability.md, task [ucmd-analysis#10](https://github.com/mines-of-morja/ucmd-analysis/issues/10) |
| Conductivity models of Gruber et al. 2026 fitted to (c, η, ρ, σ); one campaign state point in one dict | library `gruber`, `point` | `A: gruber.py, point.py` | tested | [gruber-campaign.md](design/gruber-campaign.md) |
| t₊ in per-solvent frames | | | planned | [PLAN.md](../PLAN.md) (track A) |

## Running many simulations (umbrella `tools/`)

| Capability | Call | Code | Status | Details |
|---|---|---|---|---|
| Studies: many systems × conditions, one folder per question, generated index | `python3 tools/study/ucmd_study.py plan\|run\|status STUDY` | `tools/study/` | tested | [studies/README.md](../studies/README.md), [ADR 0011](decisions/0011-study-layout.md) |
| Package from the end of a run at its mean volume | `tools/study/package_from_run.py` | `tools/study/` | tested | docstrings |
| Move a study's data to an ext4 disk, symlink in place | `tools/study/runs_on_ext4.sh STUDY` | `tools/study/` | tested | script header |
| Result tables shown in the GUI | `tools/study/ucmd_table.py` | `tools/study/` | tested | [design B2c](design/B2c.md) |
| Job queue: GPU and CPU workers, priorities, dependencies, dashboard on port 8765 | `python3 tools/queue/ucmd_queue.py jobs\|submit\|…` | `tools/queue/` | tested | [design queue](design/queue.md), [agents.md](../tools/queue/docs/agents.md), [connect.md](../tools/queue/docs/connect.md), [ADR 0019](decisions/0019-queue-client-trust.md) |
| Live plot of a running thermo table (stopgap before the GUI) | `tools/watch/live_plot.py` | `tools/watch/` | no tests | docstring |

## Validation and force-field tooling (umbrella `tools/`, never imported by the components)

| Capability | Call | Code | Status | Details |
|---|---|---|---|---|
| OpenMM reference energies, forces, virials for any package | `tools/oracle/oracle.py` | `tools/oracle/` | validated | [oracle README](../tools/oracle/README.md), [ADR 0005](decisions/0005-openmm-oracle.md) |
| Force field against QM: Li⁺ binding energies, LJ maps and pair fits, parameter origins | `tools/ffcheck/li_binding.py` etc. | `tools/ffcheck/` | tested | [ffcheck README](../tools/ffcheck/README.md) |
| Quantum chemistry in Docker (Psi4 1.9.1): binding curves, RESP charges, polarizabilities, dimers, SAPT | `tools/qm/run_psi4.sh SCRIPT` | `tools/qm/` | tested | [qm README](../tools/qm/README.md), [POL-R1 design](design/POL-R1-qm-inputs.md) |
| GPU cost of pair forms and Drude particles (route R1) | `tools/abinitio/s0_cost.py` | `tools/abinitio/` | no tests | [abinitio README](../tools/abinitio/README.md), [AI-2 design](design/AI-2-qm-derived-force-field.md) |
| Vapour pressure and ΔH_vap from Antoine fits (Goldberg et al.) | `tools/thermo/goldberg_dh.py` | `tools/thermo/` | tested | docstring |
| Spec validator | `spec/validator`: `ucmd-spec validate` | `spec/validator/` | tested | [spec README](../spec/README.md) |

## Data and results

- **Plans** of every study are in git under [studies/](../studies/README.md); `studies/CATALOG.md` is
  generated locally and not committed. **Run data** (trajectories, checkpoints) stay on the machine that ran them and are not committed;
  each study's `INDEX.md` lists them.
- **Validation reports** are in each repo under `validation/<case>/REPORT.md`.
- **Research notes and summaries** are under [research/](research/); the current scientific state is in
  [STATUS.md](STATUS.md).
