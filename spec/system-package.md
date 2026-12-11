# System package (spec v0.2)

A system package describes **what** is simulated: atoms, molecules, connectivity, the periodic
cell, the initial state, and optionally force-field parameters. It says nothing about **how** it
is simulated (integrator, ensemble, force method, cutoffs); that belongs to `run.toml`
(run-config.md).

A package is self-contained and location-independent: it can be copied anywhere and used as is.
Units and conventions: [units.md](units.md).

## 1. Layout

A package is a directory, by convention named `<name>.ucsys/`:

| File | Required | Content |
|---|---|---|
| `system.json` | yes | metadata, cell, molecule types, components, optional force field, provenance (§2–§5) |
| `positions.npy` | yes | initial positions, float64, shape (atom_count, 3), nm (§6) |
| `velocities.npy` | no | initial velocities, float64, shape (atom_count, 3), nm/ps (§6) |

No other files are read. Producers may add a `README.md`.

## 2. `system.json`, top level

```json
{
  "format": "ucmd-system",
  "spec_version": "0.2.0",
  "name": "argon-864",
  "description": "optional free text",
  "units": {"length": "nm", "time": "ps", "mass": "amu", "energy": "kJ/mol",
            "charge": "e", "temperature": "K", "angle": "deg"},
  "periodicity": [true, true, true],
  "cell_nm": [[3.4686, 0, 0], [0, 3.4686, 0], [0, 0, 3.4686]],
  "molecule_types": {"Ar": { … }},
  "components": [{"molecule_type": "Ar", "count": 864}],
  "atom_count": 864,
  "forcefield": { … },
  "provenance": {"created_by": "…", "created_utc": "2026-11-12T00:00:00Z"}
}
```

| Key | Required | Meaning |
|---|---|---|
| `format` | yes | always `"ucmd-system"` |
| `spec_version` | yes | semver of the spec the file follows (§9) |
| `name` | yes | short identifier |
| `description` | no | free text |
| `units` | yes | must be exactly the block above. It documents the units; it is not a choice |
| `periodicity` | yes | three booleans for the a, b, c directions |
| `cell_nm` | yes | 3×3 matrix in reduced form (units.md §3), or `null` when no direction is periodic |
| `molecule_types` | yes | map of name → molecule type (§3). Names match `^[A-Za-z0-9_.+-]+$` |
| `components` | yes | ordered list of `{"molecule_type": <name>, "count": <int ≥ 1>}`; the same type may appear more than once |
| `atom_count` | yes | Σ over components of count × number of atoms in the type; a redundancy check |
| `forcefield` | no | force-field parameters (§5). Present ⇔ the package is *parameterized* |
| `provenance` | yes | object with at least `created_by` (tool and version) and `created_utc` (ISO 8601, UTC). Recommended: `recipe`, `seed`, `sources` (a list of `{what, citation, doi?, url?}`), `notes`. Further keys are free-form |

Everything that can repeat lives in a **molecule type**, instantiated `count` times; there is no
separate "explicit atoms" mechanism. Crystals use single-atom molecule types (e.g. `Li`, `F`),
or one large molecule type with count 1 when intramolecular bonds are needed.

## 3. Molecule type

```json
"EC": {
  "description": "ethylene carbonate",
  "formal_charge_e": 0,
  "atoms": [
    {"name": "C1", "element": "C", "mass_amu": 12.011, "charge_e": 0.0, "type": "ec_c1"}
  ],
  "bonds":     [{"atoms": [0, 1], "form": "harmonic", "params": {"r0_nm": 0.1, "k_kjmol_nm2": 1.0}}],
  "angles":    [{"atoms": [0, 1, 2], "form": "harmonic", "params": {…}}],
  "dihedrals": [{"atoms": [0, 1, 2, 3], "form": "opls-fourier", "params": {…}}],
  "impropers": [{"atoms": [0, 1, 2, 3], "form": "periodic", "params": {…}}],
  "constraints": [{"atoms": [0, 1], "length_nm": 0.1}]
}
```

- `formal_charge_e` (integer, required): the ionic charge number z of the molecule, e.g. +1 for
  Li⁺, −1 for PF₆⁻, 0 for EC. Analysis uses it (κ, t⁺), as do QM providers (total charge). It
  is independent of the possibly scaled partial charges.
- `atoms` (required, non-empty): `name` (string), `element` (chemical symbol, or `null` for
  pseudo-particles), `mass_amu` (> 0). In parameterized packages also `charge_e` and `type`.
  Since 0.2.0 an atom may carry a `drude` block (§5.4); `mass_amu` and `charge_e` keep their
  meaning: the total mass and the permanent charge of the atom.
- `bonds` (required, possibly empty) define the connectivity: exclusions (§5.2), molecule
  wholeness checks, and analysis.
- `angles`, `dihedrals`, `impropers` (optional): bonded energy terms. They are only meaningful
  with parameters.
- `constraints` (optional): fixed distances that belong to the model (e.g. rigid water). Run
  protocols may add more constraints (e.g. all bonds to H); see run-config.md.
- All atom indices are 0-based within the molecule type. An interaction never repeats an index.
  Bonds between different molecules do not exist in v0.1.

## 4. Canonical order

The global atom order is: components in list order → instances 0…count−1 → atoms in
molecule-type order. The global atom index and the global molecule index follow this order.
Every array, trajectory and force vector in UnitcellMD uses it. Kernels may reorder atoms
internally, but every output is in canonical order.

Drude particles (§5.4, since 0.2.0) are not atoms. They have no place in the canonical order,
`atom_count` does not count them, and no array of the package holds them. Where the Drude
particles must be addressed (force providers, checkpoints), the **extended order** is used: all
atoms in canonical order, followed by one Drude particle for every atom that has a `drude` block,
in the canonical order of those atoms.

## 5. Force field (`forcefield`)

```json
"forcefield": {
  "name": "OPLS-AA (source …)",
  "combination_rule": "geometric",
  "scale_14_lj": 0.5,
  "scale_14_coulomb": 0.5,
  "atom_types": {"ec_c1": {"sigma_nm": 0.375, "epsilon_kjmol": 0.43932}},
  "pair_overrides": [
    {"types": ["li", "ec_o_carbonyl"], "sigma_nm": 0.21, "epsilon_kjmol": 0.9}
  ]
}
```

(The numbers are placeholders for the format.) `pair_overrides` is optional (since 0.1.2, §5.2).
`drude` (§5.4) and `lj_species_scale` (§5.5) are optional (since 0.2.0).

### 5.1 Parameterized vs. unparameterized packages

- **Parameterized** (`forcefield` present):
  - every atom has `type`, which is a key of `atom_types`, and `charge_e`;
  - every bond, angle, dihedral and improper has `form` and `params`.

  Classical providers require this.
- **Unparameterized** (`forcefield` absent): interactions carry no `form`/`params`. Charges are
  optional, but must be given for all atoms or for none. QM and ML providers use such packages.

### 5.2 Non-bonded interactions

- **Lennard-Jones 12-6:** E = 4ε_ij[(σ_ij/r)¹² − (σ_ij/r)⁶]. Pair parameters come from the
  atom types via `combination_rule`:
  - `geometric`: σ_ij = √(σ_i σ_j), ε_ij = √(ε_i ε_j) (OPLS);
  - `lorentz-berthelot`: σ_ij = (σ_i + σ_j)/2, ε_ij = √(ε_i ε_j).
- **Pair overrides (since 0.1.2):** `pair_overrides` is a list of
  `{types: [a, b], sigma_nm, epsilon_kjmol, description?}` (the CHARMM `NBFIX` form).
  - `a` and `b` are keys of `atom_types`; they may be equal. The pair is unordered, and each
    pair appears at most once.
  - For every pair of atoms with types a and b that interacts by LJ, σ_ij and ε_ij are the
    override's, not the combination rule's. This includes 1-4 pairs, which are then scaled by
    `scale_14_lj` as usual. Exclusions are unchanged.
  - A long-range dispersion correction (a run setting) sums over type pairs and uses the
    overridden σ_ij and ε_ij for them.
  - Absent or `[]`: every pair follows the combination rule, as in 0.1.0.
- **Species ε scale (since 0.2.0):** `lj_species_scale` multiplies ε_ij by a factor per pair of
  molecule types (§5.5).
- **Coulomb:** E = k_e q_i q_j / r, with k_e from units.md §2. With Drude particles
  (since 0.2.0) the electrostatics are those of §5.4.
- **Exclusions:** within a molecule, let d be the shortest path length in the bond graph. Pairs
  with d = 1 or 2 are excluded. Pairs with d = 3 interact with LJ scaled by `scale_14_lj` and
  Coulomb scaled by `scale_14_coulomb`. All other pairs, and all intermolecular pairs, interact
  fully. (This is the LAMMPS `special_bonds` and OpenMM `createExceptionsFromBonds` behaviour.
  In rings a pair counts by its shortest path.)
- Cutoffs, long-range electrostatics and dispersion corrections are run settings, not part of
  the package.

### 5.3 Bonded functional forms

| Interaction | `form` | Energy | `params` |
|---|---|---|---|
| bond | `harmonic` | ½ k (r − r₀)² | `r0_nm` > 0, `k_kjmol_nm2` ≥ 0 |
| angle | `harmonic` | ½ k (θ − θ₀)² | `theta0_deg` ∈ [0, 180], `k_kjmol_rad2` ≥ 0 |
| dihedral, improper | `periodic` | k [1 + cos(nφ − φ₀)] | `k_kjmol`, `n` (integer 0…6), `phi0_deg` |
| dihedral | `opls-fourier` | ½[V₁(1+cos φ) + V₂(1−cos 2φ) + V₃(1+cos 3φ) + V₄(1−cos 4φ)] | `v1_kjmol` … `v4_kjmol` |
| dihedral | `ryckaert-bellemans` | Σₙ₌₀⁵ Cₙ cosⁿψ, with ψ = φ − 180° | `c0_kjmol` … `c5_kjmol` |
| improper | `harmonic` | ½ k (ξ − ξ₀)², with ξ − ξ₀ wrapped to (−180°, 180°] | `xi0_deg`, `k_kjmol_rad2` ≥ 0 |

- Note the ½ in the harmonic forms. Sources that write K(r − r₀)², such as LAMMPS, AMBER and many
  OPLS tables, have k = 2K. Producers convert; the package always uses the forms above.
- Several entries with the same atoms are allowed and add up, e.g. a periodic dihedral with
  n = 1, 2, 3.

### 5.4 Drude polarization (since 0.2.0)

A polarizable atom is a **Drude oscillator**: a core at the atom's position and a charged
**Drude particle** (DP) bound to it by an isotropic harmonic spring. The form is that of
OPLS&Pol (C. Wang, Q. Wu, npj Comput. Mater. 12, 248 (2026), doi 10.1038/s41524-026-02118-6,
Supplementary Note 2, Eqs. 8–24), which follows Lamoureux & Roux (CHARMM Drude) and Goloviznina
et al. (CL&Pol). [ADR 0026](../docs/decisions/0026-drude-polarization-in-the-spec.md) records
the choices.

**Per atom.** An atom of a parameterized package may carry a `drude` block:

```json
{"name": "O1", "element": "O", "mass_amu": 15.9994, "charge_e": -0.6, "type": "ec_o1",
 "drude": {"charge_e": -1.4, "k_kjmol_nm2": 418400.0, "mass_amu": 0.4, "thole_a": 2.6}}
```

(The numbers are placeholders for the format.)

| Key | Meaning | Rule |
|---|---|---|
| `charge_e` | charge q_DP of the Drude particle, e | ≠ 0 |
| `k_kjmol_nm2` | spring constant k: U = ½ k \|d\|² (the ½ of §5.3) | > 0 |
| `mass_amu` | mass m_D of the Drude particle | > 0 and < the atom's `mass_amu` |
| `thole_a` | Thole parameter a of the atom, dimensionless | > 0 |

- **Charges.** The atom's `charge_e` stays its **permanent charge** q'. The core carries
  q' − q_DP, the Drude particle q_DP. Atom and Drude particle together carry q', so net charges,
  `E_NET_CHARGE`, analysis and conductivity see q' only. (OPLS&Pol, SI Eqs. 11–12:
  q_DC = q' + q_D and q_DP = −q_D, so q_D = −q_DP.)
- **Masses.** The atom's `mass_amu` stays its **total mass** M. The core moves with M − m_D, the
  Drude particle with m_D. The package carries m_D, so the engine guesses no mass (invariant 5).
- **Spring.** The spring energy is **½ k |d|²**, OpenMM's convention and that of every
  harmonic form in §5.3. OPLS&Pol prints **K_D d²** without the ½ (SI Eq. 9), so a producer
  converts **k = 2 K_D**: K_D = 500 kcal mol⁻¹ Å⁻² becomes k = 1000 kcal mol⁻¹ Å⁻² =
  418 400 kJ mol⁻¹ nm⁻². Taking k = K_D would double every polarizability.
- **Polarizability.** The isotropic polarizability volume follows from the block:
  α = k_e q_DP² / k (nm³; units.md §5). For OPLS&Pol this is SI Eq. 13, q_D = √(α · 2K_D) =
  √(α k), with k_e written out. The package does not store α, so the two can never
  disagree.
- **Positions.** The Drude particle sits at r_i + d_i, where r_i is the core position (the atom's
  position) and d_i the displacement. The package holds no Drude positions (§6); the run's start
  state is defined in run-config.md §2 `[drude]`.
- **What a Drude particle does.** It carries charge and its spring; it has no Lennard-Jones
  interaction and no bonded term. Lennard-Jones, bonded terms and constraints act on the cores.
  (SI: "DPs interact exclusively via electrostatics".)

**Force-field section.** `forcefield.drude` is present if and only if at least one atom has a
`drude` block:

```json
"drude": {
  "thole_screening": "all-drude-pairs",
  "thole_cutoff_nm": 1.2,
  "damping": [
    {"form": "tang-toennies", "core_types": ["li"], "b_per_nm": 45.0, "c": 1.0, "order": 4}
  ]
}
```

| Key | Meaning |
|---|---|
| `thole_screening` | `"all-drude-pairs"`: the only value in 0.2.0, defined below |
| `thole_cutoff_nm` | > 0. Pair distance beyond which neither the Thole screening nor the damping is applied |
| `damping` | optional list, default `[]`. Each entry: `form` (`"tang-toennies"`), `core_types` (non-empty list of keys of `atom_types`), `b_per_nm` (> 0), `c` (> 0), `order` (integer ≥ 0) |

Damping rules (`E_DRUDE`):
- An atom type appears in at most one damping entry.
- Every atom of a damped type has a `drude` block (OPLS&Pol damps Drude cores, "DC_Li").
- All entries have the same `form`, `b_per_nm`, `c` and `order`. 0.2.0 defines no rule for a
  pair whose two atoms belong to entries with different parameters. A later version may add
  one; the list leaves room for it.

**Energy.** U = U_bonded + U_spring + U_LJ + U_elec, in kJ/mol, with k_e the Coulomb constant
of units.md §2:

- U_spring = Σ_i ½ k_i |d_i|², over the polarizable atoms i. This is SI Eq. 9,
  U_D = K_D r², with k = 2 K_D.
- U_LJ is §5.2 between the atoms at their core positions, with ε scaled by §5.5.
- U_elec = Σ over unordered pairs {i, j} of different atoms of U_ij. An atom's core and its own
  Drude particle have no electrostatic interaction; they interact only through the spring.

For one pair, give every atom up to three **charge sites**:

| Site | Position | Charge | Exists for |
|---|---|---|---|
| permanent p_i | r_i | q'_i | every atom |
| core dipole c_i | r_i | δ_i = −q_DP,i | polarizable atoms |
| Drude dipole D_i | r_i + d_i | −δ_i = q_DP,i | polarizable atoms |

The pair energy is

    U_ij = k_e · [ w_ij q'_i q'_j / r_ij
                 + w_ij Σ_{β ∈ {c_j, D_j}} f_ij(r_{p_i β}) q'_i q_β / r_{p_i β}
                 + w_ij Σ_{α ∈ {c_i, D_i}} f_ij(r_{α p_j}) q_α q'_j / r_{α p_j}
                 + Σ_{α ∈ {c_i, D_i}} Σ_{β ∈ {c_j, D_j}} g_ij(r_αβ) q_α q_β / r_αβ ]

where r_xy is the distance between two sites, sums over sites that do not exist are empty, and
w_ij is the Coulomb weight of the atom pair from the exclusion rule of §5.2 (0 for 1-2 and 1-3,
`scale_14_coulomb` for 1-4, 1 otherwise).

- **Thole screening of the dipole–dipole terms** (SI Eqs. 15–16, 20, 21, 24):
  - g_ij(r) = S_ij(r) for r < `thole_cutoff_nm`, and g_ij(r) = w_ij for r ≥ `thole_cutoff_nm`.
  - S_ij(r) = 1 − (1 + s_ij r / 2) · exp(−s_ij r).
  - s_ij = a_ij / (α_i α_j)^(1/6) in nm⁻¹, with a_ij = (a_i + a_j)/2 from the atoms'
    `thole_a` and α from the formula above. This is SI Eq. 16: the arithmetic mean of a and the
    geometric mean of α, s = a_ij / (√(α_i α_j))^(1/3).
  - "all-drude-pairs": **every** pair of polarizable atoms is screened, intramolecular and
    intermolecular, **whatever its exclusion**. Inside the cutoff the dipole–dipole terms of a
    1-2, 1-3 or 1-4 pair carry S_ij and weight 1, not w_ij. Its permanent–permanent and
    permanent–dipole terms keep w_ij.
- **Damping of the permanent–dipole terms** (SI Eq. 17, 20, 24):
  - f_ij(r) = f_TT(r) when both atoms are polarizable, at least one of them is of a damped type,
    and r < `thole_cutoff_nm`. Otherwise f_ij(r) = 1. r is the distance of the two sites, not of
    the atoms; the same holds for S_ij.
  - f_TT(r) = 1 − c · exp(−b r) · Σ_{n=0}^{N} (b r)ⁿ / n!, with b = `b_per_nm`, c = `c`,
    N = `order`.
  - f_TT acts on both cross terms: the damped atom's q' with the other atom's dipole sites, and
    the damped atom's dipole sites with the other atom's q' (SI Eqs. 20 and 24 as printed).
  - A pair with a non-polarizable atom, e.g. Li⁺–H, is not damped (SI Eqs. 22–23).
- **Exclusions of Drude particles.** A Drude particle inherits the exclusions of its atom: its
  Coulomb interactions with another atom's sites carry that atom pair's w_ij, except for the
  screened dipole–dipole terms above. In OpenMM these are `NonbondedForce` exceptions for every
  core/Drude combination of an excluded or 1-4 atom pair.
- **Without Drude particles** U_ij reduces to the plain Coulomb term of §5.2.
- **Periodic systems.** An implementation usually splits U_ij in two parts:
  - the plain Coulomb sum k_e w_ij q_x q_y / r over every pair of charge sites, with the run's
    long-range method (run settings, §5.2);
  - short-range corrections within `thole_cutoff_nm`, for the minimum image:
    k_e q_α q_β (S_ij − w_ij)/r for the dipole–dipole terms and
    k_e w_ij q q (f_TT − 1)/r for the damped permanent–dipole terms.
  - Both corrections decay exponentially. With OPLS&Pol's parameters, (S − 1) is below
    4 × 10⁻¹¹ at 1.2 nm and (f_TT − 1) below 2 × 10⁻¹⁸, so the cutoff costs nothing measurable.
- **Outputs are cores-only** (§4). Trajectory positions and velocities are those of the cores.
  A trajectory force is the sum of the forces on the core and on its Drude particle: the force on
  the atom as a whole. The Drude state lives only in checkpoints (checkpoint.md) and in the
  extended order of the force-provider contract (force-provider.md §2).

**The same energy in the paper's notation** (SI Eq. 18) is U_ab + U_ks + U_mn + U_as + U_an +
U_kn. Here a, b are non-polarizable atoms, k, s cores, and m, n Drude particles. The formula
above is SI Eqs. 19–24 with three readings made explicit:

1. **Eq. 13 omits k_e.** As printed, q_D = √(α · 2K_D), which is dimensionally incomplete; it
   holds in units where k_e = 1. The spec uses α = k_e q_DP²/k (units.md §5). OpenMM's
   `DrudeForce` has the same relation: its spring energy is ½ (k_e q²/α) d², checked with
   OpenMM 8.6.1.
2. **Excluded pairs are screened.** Eqs. 20, 21, 24 multiply the Thole term by w_ks as
   printed, but the text says S(r) "is applied to all Drude oscillators (DC-DC, DP-DP, DC-DP)
   regardless of connectivity". The spec follows the text.
   - OpenMM's `DrudeForce` documents the same use: a "screened Coulomb interaction between
     specific pairs of dipoles … typically used between closely bonded particles whose Coulomb
     interaction would otherwise be fully excluded". Such a pair gets S(r) at full weight.
     OpenMM's per-pair `thole` is a_ij here (checked with OpenMM 8.6.1, ADR 0026).
   - LAMMPS, which the paper ran, agrees: `pair_style thole` contributes S(r) − w next to the w
     of the main Coulomb style (source of `DRUDE/pair_thole.cpp`, read 2026-12-09).
   - This is the "screened" variant of `tools/ffcheck/li_binding_drude.py`. The literal variant
     ("exclude") binds Li⁺–EC/EMC/DMC 2.2–2.8 kcal/mol weaker in the gas phase (M4-0 §8).
3. **The damping carries w** (Eqs. 20 and 24 as printed). For Li⁺, a single atom, w = 1 always.

**OPLS&Pol values** (SI Note 2, Eq. 17), for producers:
- k = 2 K_D = 418 400 kJ mol⁻¹ nm⁻² (the conversion above);
- m_D = 0.4 amu;
- a = 2.6 on every polarizable atom;
- `thole_cutoff_nm` = 1.2;
- Tang–Toennies b = 4.5 Å⁻¹ = 45 nm⁻¹, c = 1.0, N = 4, on the Li⁺ cores;
- Drude particles on every non-hydrogen atom, the hydrogens' α lumped into their heavy atom
  (that is the producer's business; the format allows a block on any atom).

### 5.5 Species ε scale (since 0.2.0)

`forcefield.lj_species_scale` is a list of
`{molecule_types: [A, B], epsilon_scale: K}`. It is the pair-specific Lennard-Jones
scaling K_LJ of OPLS&Pol (SI Eq. 14, Table 10) and CL&Pol, which removes the polarization that a
fixed-charge LJ already contains.

- `A` and `B` are keys of `molecule_types`, and they may be equal. The pair is unordered and
  appears at most once. K ≥ 0 is dimensionless.
- For every pair of atoms i, j that interacts by LJ, with molecule types m(i) and m(j):
  ε_ij,eff = K(m(i), m(j)) · ε_ij.
  - ε_ij is the combination rule's value or the pair override's (§5.2). σ_ij is unchanged.
  - A molecule-type pair that is not listed has K = 1.
- **Which pairs:** every LJ pair, as in SI Eqs. 19, 20 and 22 (DC–DC, DC–H, H–H, each with
  K_LJ^ks · w_ks).
  - This includes **intramolecular** pairs. Their pair is (A, A), and 1-4 pairs are then also
    scaled by `scale_14_lj`.
  - The paper does not discuss intramolecular pairs. Its equations sum over all pairs, with K_LJ
    next to the special-bond weight w. Its LAMMPS input (SI Note 11) supports this reading:
    the atom types look per-species, and LAMMPS pair coefficients do not tell intramolecular
    from intermolecular pairs. The file that sets them is not printed, so this is an inference.
  - Drude particles have no LJ, so nothing applies to them.
- A long-range dispersion correction (a run setting) uses ε_ij,eff.
- The scale needs no Drude particles: a fixed-charge package may use it.
- OPLS&Pol leaves every Li⁺ pair at K = 1 (the merged cell of SI Table 10). A producer simply
  does not list those pairs.

## 6. State arrays

- **Format:** NPY version 1.0 or 2.0, dtype `<f8` (little-endian float64), C order
  (`fortran_order: False`), shape (atom_count, 3), canonical atom order.
- **`positions.npy`** (nm): unwrapped, so every molecule is whole (units.md §3).
- **`velocities.npy`** (nm/ps): optional. If it is absent, the run config must generate
  velocities, or the run starts at rest.
- **Drude particles** (since 0.2.0) have no arrays in the package. Positions and velocities are
  those of the atoms (the cores); run-config.md `[drude]` fixes where the Drude particles start.

## 7. Validation

A package is valid when it passes the JSON Schema `schemas/system.schema.json` and the semantic
rules below. Readers in every language report these **stable error codes**. The reference
validator is `ucmd-spec validate <package>` (`validator/`). Codes starting with `W_` are
warnings: the package is valid, but suspicious.

| Code | Rule |
|---|---|
| `E_JSON` | `system.json` missing, or not valid JSON |
| `E_FORMAT` | `format` missing or not `"ucmd-system"` |
| `E_VERSION` | `spec_version` not semver, or not supported by the reader (§9) |
| `E_UNITS` | `units` block missing or different from §2 |
| `E_SCHEMA` | any other JSON Schema violation (missing key, wrong type, unknown key, parameter out of range; since 0.2.0 also a `drude` block or `lj_species_scale` in a file whose `spec_version` is 0.1.x) |
| `E_REFERENCE` | a component names an unknown molecule type, an atom names an unknown atom type, a pair override or a damping entry names an unknown atom type, or a species scale names an unknown molecule type |
| `E_PAIR_OVERRIDE` | a pair override repeats a pair (in either order) (since 0.1.2) |
| `E_SPECIES_SCALE` | a species ε scale repeats a pair of molecule types (in either order) (since 0.2.0) |
| `E_INDEX` | an interaction index is out of range for its molecule type, or repeated within one interaction |
| `E_ATOM_COUNT` | `atom_count` ≠ Σ count × atoms per type |
| `E_CELL` | `cell_nm` is `null` although a direction is periodic, or present although none is; not in reduced form; or a non-positive diagonal |
| `E_ARRAY_MISSING` | `positions.npy` missing |
| `E_ARRAY_FORMAT` | an array is not NPY 1.0/2.0, not `<f8`, not C order, or has the wrong shape |
| `E_NONFINITE` | NaN or ±inf in an array |
| `E_PARAMETERS` | parameterized package with an atom lacking `type`/`charge_e` or an interaction lacking `form`/`params`; unparameterized package with `form`/`params`; charges given for only some atoms |
| `E_DRUDE` | an atom has a `drude` block but `forcefield.drude` is missing, or the reverse; a Drude mass is not smaller than its atom's `mass_amu`; or a damping rule of §5.4 is broken (a type in two entries, an atom of a damped type without `drude` block, entries with different parameters) (since 0.2.0) |
| `E_NET_CHARGE` | periodic package with charges whose sum deviates from 0 by more than 10⁻⁶ e |
| `E_MOLECULE_SPLIT` | periodic package where two bonded or constrained atoms are farther apart than half the smallest perpendicular cell height (the molecule is not whole) |
| `W_FORMAL_CHARGE` | periodic package whose formal charges do not sum to 0 |

Checks run in this order, and the first error stops validation, so every reader reports the
same code:

E_JSON → E_FORMAT → E_VERSION → E_UNITS → E_SCHEMA → E_REFERENCE → E_PAIR_OVERRIDE →
E_SPECIES_SCALE → E_INDEX → E_ATOM_COUNT → E_CELL → E_PARAMETERS → E_DRUDE →
E_NET_CHARGE → positions.npy (E_ARRAY_MISSING, E_ARRAY_FORMAT,
E_NONFINITE) → velocities.npy (E_ARRAY_FORMAT, E_NONFINITE) → E_MOLECULE_SPLIT.

Warnings are collected along the way.

## 8. Example

The smallest valid package is `fixtures/valid/harmonic-3d`: three particles, not periodic, no
force field. The test fixtures in [fixtures/](fixtures/) are the normative examples.
`fixtures/valid/drude-li-water` shows Drude particles, damping and a species ε scale (§5.4–§5.5).
Its numbers are partly OPLS&Pol's and partly placeholders, and its provenance says which.

## 9. Versioning

- `spec_version` follows semver. While the major version is 0, every **minor** version may
  break compatibility.
- A reader of spec 0.1.x accepts exactly the files with `spec_version` 0.1.x and rejects others
  with `E_VERSION`. So a 0.1 reader fails closed on every 0.2 file.
- A reader of spec 0.2.x accepts files with `spec_version` 0.1.x and 0.2.x. 0.2.0 only adds
  keys, and a 0.1.x file means under 0.2 exactly what it meant under 0.1. The keys added in 0.2.0
  (`drude`, `forcefield.drude`, `forcefield.lj_species_scale`; in `run.toml` the table `[drude]`)
  are refused with `E_SCHEMA` in a file that declares 0.1.x.
- From 1.0 on, readers accept the same major version and the same or an older minor version.
- Every change is recorded in `CHANGELOG.md`. A change also updates the schemas, the fixtures
  and every reader, together.
