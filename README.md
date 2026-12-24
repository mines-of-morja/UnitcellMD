# UnitcellMD

A modular molecular-dynamics ecosystem for large periodic systems. The first target is Li-ion
battery electrolytes such as 1 M LiPF₆ in EC:EMC: build the box, run classical MD, and get
transport properties (conductivity, transference numbers, Onsager coefficients, viscosity),
each with an uncertainty.

**The core idea: the engine owns the dynamics, force providers own the physics.** The
integrator never knows whether forces come from an analytic force field, a machine-learned
potential, a quantum-chemistry program or QM/MM. A separate builder prepares the systems, and
a separate analysis package interprets the trajectories. The parts talk to each other only
through documented file formats and protocols ([spec/](spec/)).

| Repository | Language | Role |
|---|---|---|
| **UnitcellMD** (this repo) | docs, JSON Schema | plan, shared spec (formats, units, provider contract), fixtures, validation tools |
| [ucmd-engine](https://github.com/mines-of-morja/ucmd-engine) | Rust | MD engine `ucmd`: integrators, thermostats, barostats, force providers, I/O |
| [ucmd-builder](https://github.com/mines-of-morja/ucmd-builder) | Python | system preparation: molecules, packing, force-field templates, GUI |
| [ucmd-analysis](https://github.com/mines-of-morja/ucmd-analysis) | Python | RDF, diffusion, Onsager coefficients, conductivity, transference numbers, viscosity |
| [ucmd-inverse](https://github.com/mines-of-morja/ucmd-inverse) | Python | from measured properties back to what the MD should produce, and which force-field errors explain the gap (diagnosis only) |

The same input files scale from one local command (classical forces, no scheduler, no external
programs) to cluster campaigns with external QM or ML force providers (see
[ADR 0002](docs/decisions/0002-local-first-execution.md)).

## What it does

All capabilities in one list, each with its command, code location, status and documentation:
[docs/CAPABILITIES.md](docs/CAPABILITIES.md).

- **Systems:** periodic triclinic cells. The builder packs molecular liquids and electrolytes
  from a recipe (`build.toml`: components, force-field source, composition, box, seed) with
  Packmol. The same recipe and seed give the same package.
- **Force fields:** bonds, angles, proper and improper dihedrals; Lennard-Jones with exclusions
  and scaled 1-4 pairs; Coulomb direct, Ewald or smooth PME. External programs plug in over the
  i-PI socket protocol; OpenMM runs on the GPU through a Python bridge.
- **Dynamics:** velocity Verlet, with thermostats, barostats and constraints as separate
  operators: CSVR, Nosé–Hoover chains, Langevin BAOAB, the C-rescale barostat, RATTLE. A FIRE
  minimizer.
- **Reproducible:** every random number comes from a seeded, checkpointed RNG. A run is
  bitwise identical on any machine, for any thread count and across a checkpoint restart
  ([ADR 0010](docs/decisions/0010-swappable-hardware.md)).
- **Analysis:** g(r) and coordination, ion clusters, solvation shells, residence times,
  self-diffusion (Yeh–Hummer-corrected), Onsager L_ij, κ, t₊ in several reference frames,
  thermodynamic factor, dielectric constant, ΔH_vap, Green–Kubo viscosity.
- **Files:** a system package (`*.ucsys`), a `run.toml`, H5MD trajectories. Units are nm, ps,
  amu, kJ/mol, e and K everywhere ([ADR 0001](docs/decisions/0001-units.md)), and every output
  records its provenance.

## Validation

Each case has a report with the numbers, the commands and the versions used.

**Liquid argon** (Rahman 1964 state point, 864 atoms, 100 ps NVE from the same state;
[ucmd-engine/validation/argon/REPORT.md](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/argon/REPORT.md)):

| Quantity | ucmd | OpenMM 8.6.1 |
|---|---|---|
| ⟨U⟩ (kJ/mol) | −4279.26 ± 0.62 | −4279.97 ± 0.83 |
| ⟨T⟩ (K) | 94.33 ± 0.06 | 94.46 ± 0.08 |
| ⟨P⟩ (bar, no tail) | 335.0 ± 2.4 | 338.1 ± 2.6 |
| D (10⁻⁵ cm²/s) | 2.342 | 2.566 (Rahman 1964: 2.43) |
| energy drift (kT/ns/DOF) | −9.8 × 10⁻⁵ | −1.4 × 10⁻⁴ |

![Radial distribution function g(r) of liquid argon from ucmd and from OpenMM: the curves overlap; the difference stays below 0.06 and is statistical noise.](docs/img/argon-gr.png)

The two g(r) curves overlap; the difference (lower panel) is statistical noise (max |Δg| = 0.053).
The figure is made by [docs/img/argon_gr.py](docs/img/argon_gr.py) from the runs of the report.

**1 M LiPF₆ in EC:EMC 3:7** (7036 atoms, OPLS-AA with PME;
[ucmd-engine/validation/m2a/REPORT.md](https://github.com/mines-of-morja/ucmd-engine/blob/main/validation/m2a/REPORT.md)):
single-point energies agree with OpenMM to 1.6 × 10⁻¹³ relative, forces to 10⁻¹³; a restart
and runs on 1, 4 and 16 threads are bitwise identical.

More cases (NPT argon against OpenMM's barostat, the i-PI protocol, the OpenMM GPU bridge):
[ucmd-engine/validation/](https://github.com/mines-of-morja/ucmd-engine/tree/main/validation).

## Quick start

Needs git, a stable Rust toolchain ([rustup](https://rustup.rs)), cmake and a C compiler (for
the bundled HDF5), and Python ≥ 3.12. No sudo, no GPU, no external MD program. The component
repositories are cloned *inside* this one (they are gitignored here):

```sh
git clone https://github.com/mines-of-morja/UnitcellMD.git
cd UnitcellMD
git clone https://github.com/mines-of-morja/ucmd-engine.git
git clone https://github.com/mines-of-morja/ucmd-builder.git
git clone https://github.com/mines-of-morja/ucmd-analysis.git
```

**1. Liquid argon, 20 ps** (the build takes about 2 minutes the first time, the run about 10
seconds):

```sh
cd ucmd-engine
cargo build --release
target/release/ucmd run examples/argon-quickstart/run.toml
# done: 5000 steps in … s, final T = 95.88 K
```

The final temperature is exactly 95.88 K on every machine (same seed, same result). Thermo
output and an extended-XYZ trajectory are in `examples/argon-quickstart/out/`.

**2. The electrolyte box: build, minimize, run** (the builder's Python packages, Packmol
included, take about 1.5 GB):

```sh
cd ../ucmd-builder
python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'
cd ../ucmd-engine/examples/electrolyte
../../../ucmd-builder/.venv/bin/ucmd-build build ../../../ucmd-builder/examples/lp57-1M.toml -o box.ucsys
../../target/release/ucmd minimize minimize.toml --out minimized.ucsys
../../target/release/ucmd run run.toml
```

This is 1 M LiPF₆ in EC:EMC 3:7 (w:w): 47 Li⁺, 47 PF₆⁻, 168 EC and 332 EMC. A step-by-step
guide with the expected output of every command is in [docs/testing.md](docs/testing.md).
The builder also has a GUI (`ucmd-builder/start-gui.sh`): build a box, look at it in 3D, run
it with the engine and watch T and E plot live.

## Tests

| Repo | Test | Checks |
|---|---|---|
| ucmd-engine | `UCMD_REQUIRE_SPEC=1 cargo test --workspace` (about 2 min) | `cargo fmt --all --check`; `cargo clippy --workspace --all-targets -- -D warnings`; `scripts/check-architecture.sh` |
| ucmd-builder | `.venv/bin/pytest` | `.venv/bin/ruff check .` |
| ucmd-analysis | `.venv/bin/pytest` (after `python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'`) | `.venv/bin/ruff check .` |
| spec validator | `.venv/bin/pytest` in `spec/validator` | `.venv/bin/ruff check .` |

Each component repo runs the same checks in CI. The physics validations (`validation/*/run.sh`
in ucmd-engine) need OpenMM from `tools/oracle` and take minutes to hours.

## Status

The engine, the builder and the analysis work end to end on the electrolyte. Reproducing the
measured transport properties of the electrolyte with the force field is the research under
way; it is not reached yet. [PLAN.md](PLAN.md) has the roadmap with acceptance criteria, and
[docs/STATUS.md](docs/STATUS.md) the detailed progress.

To contribute, see [CONTRIBUTING.md](CONTRIBUTING.md): work from `main`, pull requests into
`main`.

## Background

UnitcellMD grows out of NeNePo_builder, an on-the-fly Ag₄ dynamics code for NeNePo pump–probe
spectroscopy; see [docs/nenepo-audit.md](docs/nenepo-audit.md). Development is agent-assisted:
[CLAUDE.md](CLAUDE.md) holds the rules that coding agents follow in this workspace.

## License

Apache-2.0; see [LICENSE](LICENSE) and [NOTICE](NOTICE).
