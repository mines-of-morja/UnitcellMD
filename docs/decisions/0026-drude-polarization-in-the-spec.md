# 0026 — Drude polarization in the spec (0.2.0)

- **Status:** **approved by the author 2026-12-11** (task POL-D1), with choice 8 changed from the
  proposal: the Drude particles start relaxed, not on their cores. The plan behind it, [polarizability.md](../design/polarizability.md), was
  approved on 2026-12-09.
- **Context:**
  - Iteration 2 needs a polarizable model of the OPLS&Pol form (Wang & Wu, npj Comput. Mater. 12,
    248 (2026), SI Note 2). Spec 0.1 can express neither Drude particles nor a Lennard-Jones
    scale per pair of species.
  - The builder, the OpenMM bridge and the Rust engine must read one definition of the energy.
    The paper leaves some points open, and each reader would otherwise settle them alone.
- **Decision:** the text is in [system-package.md](../../spec/system-package.md) §5.4–§5.5,
  [run-config.md](../../spec/run-config.md) `[drude]` and [units.md](../../spec/units.md) §4–§5.
  1. An atom may carry a `drude` block (charge, spring, mass, Thole a). Its `charge_e` and
     `mass_amu` keep their meaning, so charges, formal charges and analysis do not change. The
     spring is ½ k d²; OPLS&Pol's K_D d² converts as k = 2 K_D.
  2. `forcefield.drude` holds the Thole screening and the Tang–Toennies damping.
     `forcefield.lj_species_scale` scales ε per pair of molecule types (author, Q3).
  3. Drude particles are not atoms. Order, counts and every output stay cores-only; checkpoints
     and conformance tests use the extended order.
  4. `run.toml` gets a `[drude]` table: second thermostat and an optional hard wall whose events
     are counted.
  5. The version is 0.2.0. A 0.2 reader also accepts 0.1.x files; a 0.1 reader refuses 0.2 files.

## Choices (confirmed by the author 2026-12-11)

| # | Question | Choice | Alternative, and why not |
|---|---|---|---|
| 1 | Thole on bonded pairs (1-2, 1-3, 1-4)? | at full weight | The printed Eqs. 20–24 multiply it by the special-bond weight, the text says "regardless of connectivity". OpenMM's documented use and LAMMPS agree with the text. Gas-phase Li⁺ binding changes by 2.2–2.8 kcal/mol (M4-0 §8) |
| 2 | Does K_LJ act inside a molecule? | yes, on every LJ pair | Only between molecules. The paper does not say; its equations and LAMMPS input point to "every pair". Small for EMC (0.976) and DMC (0.964), larger for EC (0.452), whose ring is stiff |
| 3 | What does the Li⁺ damping act on? | both cross terms, only with polarizable partners, as in Eqs. 20–24 | The text of the SI names only Li⁺'s q' with the other's dipole |
| 4 | Hard wall | off unless set; a backend that cannot count events refuses it | A default wall. OpenMM's integrators apply their wall without reporting it, so the bridge would run without one. The thermo column `drude_max_distance_nm` shows a runaway. The paper's input shows no wall |
| 5 | Keys for the Drude thermostat | a `[drude]` table | Flat keys `drude_temperature_K`, … in `[run]`: prefixes instead of the file's tables |
| 6 | Drude with the `csvr` thermostat | refused | Needs a definition of its own; production uses Nosé–Hoover (Q5) |
| 7 | Induced dipoles in the trajectory | not in 0.2.0 | Target T8 (ε) needs the total dipole. A provider observable (`/observables/provider/<name>`) can carry it without a spec change |
| 8 | Where do Drude particles start? | relaxed: at their energy minimum, atoms fixed | On their cores (the proposal). The 7036-atom box then goes NaN at step 22, because the 1 K Nosé–Hoover chain diverges (ucmd-engine `validation/pol-d3-drude/REPORT.md` §4). The paper starts at about 0.1 Å |

## Alternatives considered

- **K_LJ through `pair_overrides`.** It works today, but every type pair of every species pair
  needs an entry (hundreds of numbers for five species), K_LJ itself disappears from the file,
  and atom types could no longer be shared by species. One factor per species pair is what the
  paper prints.
- **Drude particles as ordinary atoms** with bonds of force constant k. No new keys, but
  `atom_count`, the canonical order, every trajectory and every analysis would change. A reader
  that knows nothing of Drude would run the particles as atoms of 0.4 amu at 300 K without an
  error. The exclusions of bonded neighbours would come out wrong too.
- **Store α instead of the charge.** α is what papers print, but the engine needs the charge.
  Both together could disagree. Charge and spring give α exactly.
- **0.1.4 instead of 0.2.0.** The change only adds keys, but it adds physics: a reader that
  misses it computes another model. A new minor version makes every 0.1 reader refuse the file
  by its version. ADR 0018 also reserves 0.1.4 for documentation.

## Consequences

- **Evidence so far.** The written-out formula equals the M4-0 code (`li_binding_drude.py`,
  screened) to 8 × 10⁻¹³ relative on 2000 random atom pairs. It equals OpenMM 8.6.1's
  `DrudeForce` (spring, screened pair) to 5 × 10⁻¹⁰ on 200 random dipole pairs.
- **The readers change together** (system-package.md §9). Merging this text makes the fixtures of
  0.2.0 visible to the engine's contract test, so it fails until the engine reads 0.2.
- **Not covered:** how the barostat scales core–Drude distances; massless (SCF) Drude dynamics;
  anisotropic polarizability; a temperature group for molecular centres of mass, which the
  paper's LAMMPS thermostat has; Drude over the i-PI socket.
- **Two corrections to the plan** (polarizability.md §3), found while writing this and made there:
  - its spring term k_D/2 · d² with k_D = 500 kcal mol⁻¹ Å⁻² is too weak by a factor 2;
  - it says Li⁺ has no Drude particle. The paper counts Li among the Drude cores (SI Note 2) and
    its LAMMPS input gives the Li type one (SI Note 11, `fix drude`).
