# Architecture decision records

One file per decision, named `NNNN-short-title.md`, numbered in order and never renumbered.
A superseded ADR stays in place; its replacement says which ADR it supersedes.

| # | Decision | Status |
|---|---|---|
| [0001](0001-units.md) | Units: nm, ps, amu, kJ/mol, e, K | accepted 2026-11-11 |
| [0002](0002-local-first-execution.md) | Local-first, cluster-capable execution | accepted 2026-11-11 |
| [0003](0003-spec-v0.1-formats.md) | Spec v0.1 formats | accepted at Gate 0, 2026-11-12 |
| [0004](0004-h5md-writer-rust.md) | H5MD from Rust: hdf5-metno, bundled static HDF5 | accepted (agent, spike S1); accepted at Gate 0, 2026-11-12 |
| [0005](0005-openmm-oracle.md) | OpenMM 8.6 as validation oracle | accepted (agent, spike S2); accepted at Gate 0, 2026-11-12 |
| [0006](0006-gui-viewer-stack.md) | GUI viewer: PySide6 + pyvistaqt confirmed | accepted (agent, spike S3); accepted at Gate 0, 2026-11-12 |
| [0007](0007-ipi-wire-conventions.md) | i-PI wire conventions; ASE as universal provider | accepted (agent, spike S4); accepted at Gate 0, 2026-11-12 |
| [0008](0008-pluggable-force-field-sources.md) | Force-field parameters and forces come from pluggable sources | accepted 2026-11-12 (author) |
| [0009](0009-working-horse-force-field.md) | Working horse for carbonate electrolytes: OPLS-AA from open sources | accepted 2026-11-12 (author) |
| [0010](0010-swappable-hardware.md) | Swappable hardware, reproducible results | accepted 2026-11-12 (author) |
| [0011](0011-study-layout.md) | Studies: one folder per question, one place per run, views as links | accepted 2026-11-17 (author) |
| [0012](0012-precision-tiers.md) | Precision tiers for GPU backends (amends 0010) | accepted 2026-11-17 (author) |
| [0013](0013-transference-frames.md) | Reference frames for t₊ | accepted 2026-11-22 (author) |
| [0014](0014-ec-model-m1.md) | EC model: OPLS-AA atom types of Caleman 2012, M1 (amends 0009) | accepted 2026-11-22 (author) |
| [0015](0015-pair-lj-overrides.md) | Per-pair Lennard-Jones overrides in the system package (spec 0.1.2) | accepted 2026-11-22 (author) |
| [0016](0016-gui-reads-the-queue.md) | The GUI reads the queue's state over HTTP, read-only | accepted 2026-11-25 (author) |
| [0017](0017-timestep-1fs.md) | 1 fs time step for the flexible OPLS-AA electrolyte, with a measured band | accepted 2026-11-27 (author); items 2–3 amended by 0020 |
| [0018](0018-spec-releases-and-pins.md) | Spec releases: when a version is tagged, what goes into it, what CI pins | accepted 2026-11-28 (agent, delegated); reviewed 2026-12-22 (agent, delegated): stays in force, two steps not carried out |
| [0019](0019-queue-client-trust.md) | Queue clients: trust levels, what each may touch, how their results are checked | accepted 2026-11-28 (agent, delegated); reviewed 2026-12-22 (agent, delegated): stays in force, mostly not built |
| [0020](0020-thermostat-kinetic-energy.md) | Temperature at 1 fs: what the thermostat holds decides the liquid's temperature (amends 0017) | decided 2026-11-28 (agent, delegated); reviewed 2026-12-22 (agent, delegated): stays in force, item 2 amended |
| [0022](0022-gpu-pressure-tensor.md) | The GPU bridge's pressure tensor: strain differences of a continuous energy | decided 2026-11-28 (agent, delegated); reviewed 2026-12-22 (agent, delegated): stays in force |
| [0023](0023-ipi-provider-and-start-state.md) | i-PI provider behaviour; degrees of freedom of a start state | accepted 2026-12-22 (agent, delegated); proposed 2026-11-29 |
| [0024](0024-zeta-from-refractive-index.md) | How the ECC charge scaling is derived from refractive indices (convention) | accepted 2026-12-07 (author) |
| [0025](0025-zeta-from-qm-polarizability.md) | ζ from the QM electronic permittivity, not from dynamics | accepted 2026-12-22 (agent, delegated), narrowed to a reported number (ADR 0027 Q27.3) |
| [0026](0026-drude-polarization-in-the-spec.md) | Drude polarization in the spec (0.2.0) | approved 2026-12-11 (author) |
| [0027](0027-ab-initio-first.md) | Ab initio first: all model parameters from quantum chemistry, experiment only as held-out validation | accepted as amended 2026-12-19 (author, #80) |
| [0028](0028-barostat-and-drude-particles.md) | Barostats and Drude particles (spec 0.2.1) | accepted 2026-12-19 (author, #75) |
| [0029](0029-drude-conformance-energy-in-double.md) | Drude packages: start-up energy in a double context, run in mixed | withdrawn 2026-12-29 (agent, delegated); was a draft |
| [0030](0030-inverse-component.md) | `ucmd-inverse`: a component that models the measurements backwards, for diagnosis only | accepted 2026-12-24 (author) |
| [0031](0031-solvent-volumes-for-vol.md) | Partial molar volume of each solvent in the volume frame (VOLsp; amends 0013) | proposed, not approved (2026-12-27) |
| [0032](0032-drude-gas-phase.md) | Gas phase for Drude packages: Born–Oppenheimer dynamics with Langevin BAOAB (amends 0020) | proposed (draft, awaiting the author); number provisional |

There is no 0021.

The reviews and acceptances of 2026-12-22 were made by Claude Opus 5.5 under PyProgMo's delegation of 2026-12-21; each
ADR says what was checked, and each is open to the author's overrule.

## Template

```markdown
# NNNN — Title

- **Status:** proposed | accepted (date, by whom) | superseded by NNNN
- **Context:** what forces the decision (2–5 lines)
- **Decision:** what we do
- **Consequences:** what follows, including the costs
```
