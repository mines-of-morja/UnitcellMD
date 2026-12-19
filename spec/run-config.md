# Run configuration `run.toml` (spec v0.2)

`run.toml` says **how** a system package is simulated: integrator, ensemble, force providers,
outputs. The same package can be run with different `run.toml` files, e.g. classical,
ML-based or QM-based forces.

- A `run.toml` is **location-independent**: every path in it is relative to the directory that
  contains the `run.toml`.
- Machine-specific settings (executables, scratch space, threads) live in the **machine
  profile** (§4), never here ([ADR 0002](../docs/decisions/0002-local-first-execution.md)).

Units: [units.md](units.md); every key with a unit carries the suffix.
Schema: [schemas/run-config.schema.json](schemas/run-config.schema.json), applied to the parsed
TOML document.

## 1. Example (argon, NVT equilibration with CSVR)

```toml
spec_version = "0.2.0"
system = "../fixtures/valid/argon-864"   # system package directory, relative to this file
title = "Argon, Rahman 1964 state point"

[run]
integrator = "velocity-verlet"
timestep_fs = 4.0
steps = 25000
seed = 20261112                         # master seed; every random stream is derived from it

[velocities]                            # optional: generate initial velocities
generate = "maxwell-boltzmann"
temperature_K = 94.4

[momentum]                              # optional
remove_com_every = 1000                 # steps; 0 = only once at the start
remove_angular = false                  # only allowed for non-periodic systems

[thermostat]                            # optional; absent = NVE
kind = "csvr"
temperature_K = 94.4
tau_ps = 0.5

[[providers]]                           # one or more; their forces and energies are summed
kind = "lennard-jones"
cutoff_nm = 0.85
cutoff_mode = "potential-shift"
dispersion_correction = true

[output]
directory = "out"

[output.trajectory]
file = "trajectory.h5"
every = 100
velocities = false
precision = "float64"

[output.thermo]
file = "thermo.tsv"
every = 10

[output.checkpoint]
file = "checkpoint.ucchk"
every = 5000
```

## 2. Keys

### Top level

| Key | Required | Meaning |
|---|---|---|
| `spec_version` | yes | semver; readers apply the policy of system-package.md §9 |
| `system` | yes | relative path to the system package directory |
| `title` | no | free text |

### `[run]`

| Key | Required | Meaning |
|---|---|---|
| `integrator` | yes | `"velocity-verlet"` (E1); `"langevin-baoab"` (E2) |
| `timestep_fs` | yes | > 0 |
| `steps` | yes | integer ≥ 0; 0 = evaluate forces and write outputs once |
| `seed` | yes | integer ≥ 0; master seed for every random number in the run |

### `[velocities]` (optional)

If present, velocities are generated and override `velocities.npy` in the package.

| Key | Required | Meaning |
|---|---|---|
| `generate` | yes | `"maxwell-boltzmann"` |
| `temperature_K` | yes | ≥ 0 |

### `[momentum]` (optional)

| Key | Required | Meaning |
|---|---|---|
| `remove_com_every` | no | default 0 = remove the COM momentum once, after velocity setup. `n` > 0 removes it every n steps |
| `remove_angular` | no | default false; rejected for periodic systems |

### `[thermostat]` (optional)

If absent, the dynamics are NVE.

| `kind` | Keys |
|---|---|
| `csvr` (Bussi 2007) | `temperature_K`, `tau_ps` |
| `nose-hoover-chain` (E2.6) | `temperature_K`, `tau_ps`, `chain_length` (default 3) |
| `langevin` (only with `integrator = "langevin-baoab"`, E2.6) | `temperature_K`, `friction_per_ps` |

### `[drude]` (since 0.2.0)

Required if and only if the system package has Drude particles (system-package.md §5.4).
It sets the second thermostat, which acts on the relative motion of every core and its Drude
particle, and the optional hard wall. Temperatures are defined in units.md §4.

```toml
[thermostat]
kind = "nose-hoover-chain"
temperature_K = 298.15
tau_ps = 0.2

[drude]
temperature_K = 1.0          # temperature of the core–Drude relative motion
tau_ps = 0.05                # nose-hoover-chain; friction_per_ps with langevin
max_distance_nm = 0.02       # optional hard wall; absent = no wall
```

(The numbers show the format; 1 K and 0.05 ps are OPLS&Pol's, see below.)

| Key | Required | Meaning |
|---|---|---|
| `temperature_K` | with a `[thermostat]` | > 0; target Drude temperature T_D |
| `tau_ps` | with `kind = "nose-hoover-chain"` | > 0; coupling time of the Drude chain, whose length is the `[thermostat]`'s `chain_length` |
| `friction_per_ps` | with `kind = "langevin"` | > 0; friction of the relative motion |
| `max_distance_nm` | no | > 0; hard wall on the core–Drude distance. Absent: no wall. A backend whose library has a default wall (OpenMM's `DrudeLangevinIntegrator`: 0.02 nm) must switch it off |

- **The two thermostats.** The `[thermostat]` acts on the atoms, i.e. on the centre-of-mass
  motion of every core–Drude pair and on the non-polarizable atoms, at `temperature_K`. The
  `[drude]` thermostat acts on the relative motion at its own `temperature_K`.
  - `nose-hoover-chain` gives a dual Nosé–Hoover scheme (OpenMM `DrudeNoseHooverIntegrator`).
    OPLS&Pol used a temperature-grouped one (LAMMPS `fix tgnpt/drude`), which also puts the
    molecular centres of mass on a thermostat of their own; 0.2.0 has no such group.
  - `langevin` gives the dual Langevin scheme (OpenMM `DrudeLangevinIntegrator`).
  - `csvr` has no Drude counterpart in 0.2.0. A Drude package with `kind = "csvr"` is
    `E_INCOMPATIBLE`.
  - Without a `[thermostat]` the run is NVE of the extended system. `[drude]` then holds at
    most `max_distance_nm`.
  - OPLS&Pol's values (SI Note 11, `fix tgnpt/drude temp T T 200 1.0 50`, real units) are:
    cores 200 fs, Drude particles 1 K and 50 fs.
- **Hard wall.** When a step would take a Drude particle farther than `max_distance_nm` from its
  core, the backend reflects it back inside. How it sets the velocity after the reflection is
  the backend's, and the run log names it.
  - **Every such event is counted:** one event per Drude particle and step.
  - The count goes to the thermo table (`drude_wall_events`) and the run log, and the checkpoint
    keeps it.
  - The wall changes the energy, so `conserved_energy` is not conserved across wall events.
  - A backend that cannot count wall events refuses a run with `max_distance_nm`
    (`E_UNSUPPORTED`). A wall that acts silently is not allowed (invariant 7).
- **Start state.** Without a checkpoint, the Drude particles start relaxed: at the minimum of
  the potential energy with respect to their positions, all atoms held fixed, and with their
  core's velocity. Generated velocities (`[velocities]`) are drawn for the atoms with their total
  mass.
  - The relaxation is deterministic and starts from the cores' positions. It moves no atom. The
    run log names its convergence criterion and the largest core–Drude distance it leaves.
  - A start at zero separation is not allowed: the particles fall into the local field and the
    cold Drude thermostat can diverge (ADR 0026, choice 8).
  - With a checkpoint, the Drude positions and velocities come from the checkpoint.
- **Momentum removal** removes the centre-of-mass momentum of all particles.

### `[barostat]` (optional, E2.7)

| Key | Meaning |
|---|---|
| `kind` | `"c-rescale"` |
| `pressure_bar` | target pressure |
| `tau_ps` | coupling time |
| `compressibility_per_bar` | e.g. 4.5e-5 for water |
| `every` | steps between applications, default 10 |
| `coupling` | `"isotropic"` (default) or `"anisotropic"` |

With Drude particles (since 0.2.1,
[ADR 0028](../docs/decisions/0028-barostat-and-drude-particles.md)):
the barostat never changes a core–Drude vector (units.md §4). A backend that cannot keep that
refuses the run (`E_UNSUPPORTED`).

### `[[providers]]` (one or more)

Each table selects a force provider by `kind`. The engine sums the providers (`Composite`).

| Key | Meaning |
|---|---|
| `kind` | required; registry name, e.g. `"lennard-jones"`, `"harmonic-tether"`, `"ipi-socket"` |
| `name` | optional; prefix for energy terms, default `kind` |

All other keys belong to the provider, which validates them. The schema only requires `kind`.
Every provider documents its keys, with unit suffixes.

### `[output]`

| Key | Meaning |
|---|---|
| `directory` | relative path, default `"out"` |
| `[output.trajectory]` | `file`, `every` (steps), `velocities` (bool), `forces` (bool), `precision` (`"float64"` default, or `"float32"`); format in trajectory-h5md.md |
| `[output.thermo]` | `file`, `every`; tab-separated table: step, time_ps, energies, temperature_K, pressure_bar, volume_nm3, conserved_energy_kjmol. Since 0.1.1: `pressure_tensor` (bool, default false); since 0.1.3: `pressure_molecular` (bool, default false), see below |
| `[output.checkpoint]` | `file`, `every`; see checkpoint.md |

**Pressure tensor in the thermo table (since 0.1.1).** `pressure_tensor = true` adds six
columns after the others:
- `pressure_xx_bar`, `pressure_yy_bar`, `pressure_zz_bar`, `pressure_xy_bar`, `pressure_xz_bar`,
  `pressure_yz_bar`;
- the upper triangle of the symmetrized pressure tensor ½(P + Pᵀ), P as in units.md §4, at every
  thermo row;
- their trace / 3 is `pressure_bar`.

It is for Green–Kubo viscosity, which needs the off-diagonal components every few steps; the
H5MD observable `pressure_tensor` comes only at the trajectory interval. It needs a periodic
cell and a virial from every provider. A backend that cannot compute the tensor refuses the run
(`E_UNSUPPORTED`) instead of writing anything else.

**Molecular pressure in the thermo table (since 0.1.3).** `pressure_molecular = true` adds the
column `pressure_molecular_bar`, the molecular pressure of units.md §4. It stands after all other
columns, the tensor included. It needs a periodic cell and a virial from every provider (or
another way to compute it). A backend that cannot compute it refuses the run (`E_UNSUPPORTED`).
`pressure_bar` keeps its meaning.

**Drude columns in the thermo table (since 0.2.0).** A run with Drude particles adds, after all
other columns:
- `drude_temperature_K`: T_D (units.md §4);
- `drude_max_distance_nm`: the largest core–Drude distance at that step;
- `drude_wall_events`: only with `max_distance_nm`. It is the cumulative number of wall events
  since step 0 of the run, continued across restarts.

**Rows without a pressure (since 0.1.3).** A backend that evaluates a pressure less often than it
writes thermo rows writes `nan` in that column, `pressure_bar` or `pressure_molecular_bar`, in the
other rows. It means "not evaluated here": a pressure that was evaluated and is not finite is an
error, as for every provider result. Readers leave these rows out of averages and plots of the
pressure.

## 3. Validation

Checks run in this order and stop at the first error:

- **`E_TOML`:** the file is missing or is not valid TOML.
- **`E_VERSION`:** unsupported `spec_version`.
- **`E_PATH`:** an absolute path, or a path starting with `~`.
- **`E_SCHEMA`:** schema violations.
- **`E_INCOMPATIBLE`:** settings that contradict each other, e.g. the `langevin` thermostat
  without the `langevin-baoab` integrator. Since 0.2.0, for `[drude]`:
  - a `[drude]` table with a `csvr` thermostat;
  - with a `[thermostat]`: a missing `temperature_K`, a missing `tau_ps` (nose-hoover-chain) or
    `friction_per_ps` (langevin), or the key of the other kind;
  - without a `[thermostat]`: `temperature_K`, `tau_ps` or `friction_per_ps` given.

Cross-checks against the package happen when the engine starts:

- **`E_INCOMPATIBLE`:** e.g. a barostat for a non-periodic system, `remove_angular` with PBC,
  or a provider whose capabilities don't cover the request. Since 0.2.0: a package with Drude
  particles without a `[drude]` table, or a `[drude]` table for a package without them.

## 4. Machine profile

Machine-specific settings live in a TOML file outside every package and run directory. Lookup
order:

1. `$UCMD_MACHINE_PROFILE`;
2. `$XDG_CONFIG_HOME/ucmd/machine.toml`;
3. `~/.config/ucmd/machine.toml`.

If no profile exists, defaults apply.

```toml
spec_version = "0.1.0"
threads = 16                      # default: all logical cores
scratch_dir = "/tmp/ucmd"         # default: system temp directory
author_name = "Jane Doe"          # written to H5MD /h5md/author; default "anonymous"

[executables]                     # absolute paths, probed when a provider starts
packmol = "/opt/packmol/packmol"
orca = "/opt/orca/orca"
g16 = "/opt/g16/g16"
```

Providers that call external programs look up executables here by name. A run never searches
`PATH` for them. On the author's workstation `orca` on `PATH` is the GNOME screen reader.
