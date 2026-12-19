# Changelog

## 0.2.1 — 2026-12-19 (decided by PyProgMo and Claude Opus 5.5, `claude-opus-5-5`; not yet tagged) ([ADR 0028](../docs/decisions/0028-barostat-and-drude-particles.md))

Fills a gap that 0.2.0 left open (ADR 0026, "Not covered"). No key, schema or fixture changes:
every 0.2.0 file stays valid and means the same, and a 0.2 reader already accepts
`spec_version` 0.2.1 (system-package.md §9).

- units: a barostat never changes a core–Drude vector; the Drude particle moves with its core.
  `pressure_bar` and the tensor keep their definition; their difference from the pressure that
  drives such a barostat is stated, with its zero mean (§4).
- run-config: `[barostat]` with Drude particles points to that rule; a backend that cannot keep
  it refuses the run (`E_UNSUPPORTED`).
- validator 0.2.1 (the version only).

## 0.2.0 — 2026-12-11 (approved by the author; tag `spec-v0.2.0`) ([ADR 0026](../docs/decisions/0026-drude-polarization-in-the-spec.md))

Drude polarization of the OPLS&Pol form. Why 0.2.0 and not 0.1.4: this is new physics in the
package. A reader that missed it would compute another model, so every 0.1 reader must refuse
such a file by its version (`E_VERSION`). Every 0.1.x file stays valid and means the same: a 0.2
reader accepts 0.1.x and 0.2.x (system-package.md §9).

- system package: per-atom `drude` block and `forcefield.drude`, with the Thole screening and the
  Tang–Toennies damping (§5.4). The spring is ½ k d²; OPLS&Pol's K_D d² means k = 2 K_D. Drude
  particles are not atoms (§4). New error code `E_DRUDE`.
- system package: `forcefield.lj_species_scale`, a scale of the LJ ε per pair of molecule types
  (§5.5). New error code `E_SPECIES_SCALE`. Unknown names in either are `E_REFERENCE`.
- run-config: the table `[drude]` (second thermostat, hard wall); the thermo columns
  `drude_temperature_K`, `drude_max_distance_nm`, `drude_wall_events`. Wall events are counted.
  Drude particles start relaxed at fixed atoms.
- units: polarizability, inverse length, temperature with Drude particles (§4), the relation
  α = k_e q²/k (§5).
- trajectory, checkpoint, force provider: outputs are cores-only; checkpoints hold the Drude
  state; the i-PI profile cannot serve Drude packages.
- validator 0.2.0; the 0.2 keys in a file that declares 0.1.x are `E_SCHEMA`.
- fixtures: `valid/drude-li-water`, `runs/drude-nvt.toml`; invalid: nine `drude-*` and two
  `species-scale-*` packages, six `drude-*` runs.

## 0.1.3 — 2026-11-25 (approved by the author, SC-3 question 3a; not yet tagged)

Backwards compatible: every older file stays valid and means the same. Readers without 0.1.3 reject
a run configuration that uses the new key (unknown key, `E_SCHEMA`), so they fail closed.

- units: the molecular pressure is defined (§4). The definition of `pressure_bar` is unchanged.
- run-config: `[output.thermo] pressure_molecular` (bool, default false) adds the column
  `pressure_molecular_bar` to the thermo table.
- run-config: `pressure_bar` and `pressure_molecular_bar` may be `nan` in thermo rows where the backend
  did not evaluate them (`pressure_bar`: approved by the author on 2026-11-25; the OpenMM bridge has
  written it so from the start).
- fixtures: `runs/argon-pressure-molecular.toml`, `runs/invalid/pressure-molecular-not-bool.toml`.

## 0.1.2 — 2026-11-22 (decided by the author's delegation, ADR 0015; not yet tagged)

Backwards compatible: every 0.1.0 and 0.1.1 file stays valid and means the same. Readers without
0.1.2 reject packages that use the new key (unknown key, `E_SCHEMA`), so they fail closed.

- system package: `forcefield.pair_overrides`, per-type-pair Lennard-Jones σ and ε that replace
  the combination rule for that pair, 1-4 pairs included (§5.2). New error code
  `E_PAIR_OVERRIDE` (a repeated pair); an unknown type in an override is `E_REFERENCE`.
- fixtures: `valid/kob-andersen-500` (the binary LJ mixture of Kob & Andersen 1995, whose A–B pair
  no combination rule gives), `invalid/pair-override-unknown-type`,
  `invalid/pair-override-duplicate`.

## 0.1.1 — 2026-11-20 (approved by the author for implementation; not yet tagged)

Backwards compatible: every 0.1.0 file stays valid.

- run-config: `[output.thermo] pressure_tensor` (bool, default false) adds the six components of
  the symmetrized pressure tensor to the thermo table (Green–Kubo viscosity, design E2.9 §4).

## 0.1.0 — 2026-11-12

Initial version, approved at Gate 0 (git tag `spec-v0.1.0`). Contents:

- units and conventions;
- the system package (`system.json` + NPY arrays);
- the run configuration and the machine profile;
- the H5MD trajectory profile;
- the required checkpoint content;
- the force-provider contract with the i-PI profile;
- JSON Schemas, fixtures, and the reference validator `ucmd-spec`.

The decisions are recorded in ADR 0003.
