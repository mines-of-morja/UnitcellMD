# Units and conventions (spec v0.2)

Normative for every UnitcellMD file, protocol and component. Decided in
[ADR 0001](../docs/decisions/0001-units.md).

## 1. Unit system

| Quantity | Unit | Suffix in keys |
|---|---|---|
| length | nm | `_nm` |
| time | ps (timesteps in configs may be given in fs) | `_ps`, `_fs` |
| mass | g/mol, labelled `amu` (numerically the relative atomic mass) | `_amu` |
| energy | kJ/mol | `_kjmol` |
| charge | elementary charge e | `_e` |
| temperature | K | `_K` |
| pressure | bar in files, configs and logs; kJ mol⁻¹ nm⁻³ internally | `_bar` |
| angle | degree in files; radian internally | `_deg`, `_rad` |
| velocity | nm/ps | — |
| force | kJ mol⁻¹ nm⁻¹ | — |
| force constants | kJ mol⁻¹ nm⁻² (bonds), kJ mol⁻¹ rad⁻² (angles) | `_kjmol_nm2`, `_kjmol_rad2` |
| compressibility | bar⁻¹ | `_per_bar` |
| friction / rate | ps⁻¹ | `_per_ps` |
| inverse length (since 0.2.0) | nm⁻¹ | `_per_nm` |
| polarizability volume (since 0.2.0) | nm³ (1 Å³ = 10⁻³ nm³) | `_nm3` |

- Defining the mass unit as g/mol makes the system exactly self-consistent:
  1 (g/mol)·nm²·ps⁻² = 1 kJ/mol, so F = m·a needs no conversion factor. (The dalton per
  particle differs from g/mol ÷ N_A by 3.5×10⁻¹⁰ since the 2019 SI redefinition; MD codes use
  molar masses, and so do we.)
- **Key-naming rule.** Every numeric key in a JSON or TOML file whose value has a unit ends with
  the unit suffix from the table. Keys without a suffix are dimensionless: counts, indices,
  factors, integer periodicities.
- Bulk arrays (NPY, HDF5) carry their units through this spec (NPY) or through `unit`
  attributes (HDF5).

## 2. Constants

Each language implementation derives its constants in one module from the CODATA 2018 values
below. No other code may contain rounded literals.

| Symbol | Value | Status |
|---|---|---|
| e | 1.602176634 × 10⁻¹⁹ C | exact |
| N_A | 6.02214076 × 10²³ mol⁻¹ | exact |
| k_B | 1.380649 × 10⁻²³ J K⁻¹ | exact |
| h | 6.62607015 × 10⁻³⁴ J s | exact |
| ε₀ | 8.8541878128 × 10⁻¹² F m⁻¹ | CODATA 2018 |
| E_h (hartree) | 4.3597447222071 × 10⁻¹⁸ J | CODATA 2018 |
| a₀ (bohr) | 5.29177210903 × 10⁻¹¹ m | CODATA 2018 |

Derived values, for checking implementations:

| Quantity | Value |
|---|---|
| k_B·N_A | 0.00831446261815324 kJ mol⁻¹ K⁻¹ |
| Coulomb constant e²N_A/(4πε₀) | 138.93545764438196 kJ mol⁻¹ nm e⁻² |
| 1 kJ mol⁻¹ nm⁻³ | 16.605390671738466 bar |
| 1 hartree | 2625.4996394798254 kJ/mol |
| 1 bohr | 0.0529177210903 nm |
| atomic unit of time ħ/E_h | 2.4188843265857193 × 10⁻⁵ ps |
| 1 eV | 96.48533212331002 kJ/mol |
| 1 kcal (thermochemical) | 4.184 kJ, exact |
| 1 Å | 0.1 nm, exact |

## 3. Geometry

- **Cell.** A 3×3 matrix whose **rows** are the lattice vectors **a**, **b**, **c**, in nm. It
  must be in reduced lower-triangular form:
  - a = (a_x, 0, 0), b = (b_x, b_y, 0), c = (c_x, c_y, c_z);
  - a_x, b_y, c_z > 0;
  - |b_x| ≤ a_x/2, |c_x| ≤ a_x/2, |c_y| ≤ b_y/2.

  The volume is V = a_x·b_y·c_z. Producers (the builder) reduce general cells to this form; a
  rotation of the whole system is allowed for that.
- **Positions** are Cartesian, in nm, in canonical atom order (system-package.md §4).
  - They are **unwrapped**: every molecule is whole, and atoms may lie outside the primary cell.
  - Wrapping happens only inside PBC kernels and is never written back.
- **Angles.** The bond angle θ_ijk lies in [0°, 180°]. Dihedral and improper angles φ_ijkl
  follow the IUPAC convention: φ is the angle between the planes (i, j, k) and (j, k, l),
  trans = 180°, range (−180°, 180°].

## 4. Mechanics

- **Forces:** F_i = −∂E/∂r_i.
- **Virial tensor** (kJ/mol): W_ab = −∂E/∂ε_ab at ε = 0, for the affine deformation
  r_b → r_b + Σ_a ε_ab r_a. This is the row-vector form r → r·(1+ε) (ASE's convention). It is
  applied to positions and lattice vectors alike; ε is a small 3×3 strain.
  - In general W_ab = Σ_i r_{i,a} F_{i,b}, i.e. W = Σ_i r_i ⊗ F_i. With periodic boundaries the
    pair form is used: W = Σ_{i<j} r_ij ⊗ F_ij, with r_ij = r_i − r_j and F_ij the force on i
    due to j.
  - W is symmetric for rotation-invariant potentials. External fields can make it asymmetric,
    and only then does the strain convention matter. (Found by the E1.3 test kit: the column
    form (1+ε)·r gives Wᵀ.)
  - Finite-difference checks probe the diagonal and the lower components (1,0), (2,0), (2,1).
    Those keep a lower-triangular cell lower-triangular.
- **Pressure tensor:** P = (Σ_i m_i v_i ⊗ v_i + W)/V. The scalar pressure is p = tr(P)/3.
- **Molecular pressure (since 0.1.3):** p_mol = tr(Σ_G M_G V_G ⊗ V_G + W_mol)/(3V), with
  W_mol = W − Σ_G Σ_{i∈G} (r_i − R_G) ⊗ F_i.
  - A group G is a set of atoms connected by bonds or constraints; an atom that nothing connects
    is a group of its own. M_G is the mass, R_G and V_G are the centre-of-mass position and
    velocity of the group, with the r_i of one group unwrapped.
  - W and F_i are those of the force providers; constraint forces act within a group and cancel.
  - It is conjugate to a scaling of the group centres. In equilibrium it has the same
    average as p at Δt → 0. At finite Δt the average of p with the on-step velocities of velocity
    Verlet is lower by ⟨Σ_i Δt² F_i²/(4 m_i)⟩/(3V), less the part of the group centres, for harmonic
    internal motion.
  - Without bonds and constraints p_mol = p.
- **Kinetic energy:** K = Σ_i ½ m_i |v_i|².
- **Temperature:** T = 2K/(N_dof·k_B), with N_dof = 3N − N_constraints − N_removed.
  N_removed = 3 if the centre-of-mass momentum is removed, plus 3 if the angular momentum is
  removed (allowed only for non-periodic systems).
- **With Drude particles (since 0.2.0, system-package.md §5.4)** a polarizable atom i is two
  particles: a core (mass M_i − m_D,i, velocity v_c) and a Drude particle (mass m_D,i, velocity
  v_D). Its centre-of-mass velocity is V_i = ((M_i − m_D,i) v_c + m_D,i v_D)/M_i. Its relative
  velocity is u_i = v_D − v_c, with reduced mass μ_i = (M_i − m_D,i) m_D,i / M_i.
  - **Temperature** T uses the atoms: K_atoms = Σ_i ½ M_i |V_i|², with V_i = v_i for
    non-polarizable atoms, and the N_dof above (N = atom count). This is the temperature of the
    `[thermostat]`.
  - **Drude temperature:** T_D = 2 K_rel/(3 N_D k_B), with K_rel = Σ_i ½ μ_i |u_i|² over the N_D
    Drude particles. This is the temperature of the `[drude]` thermostat (run-config.md).
  - **Kinetic energy** K is that of all particles, K = K_atoms + K_rel. The pressure tensor and the
    virial run over all particles, cores and Drude particles alike, so they are the exact
    mechanical ones of the extended system.
  - The molecular pressure counts a Drude particle in the group of its atom.
  - **Barostats (since 0.2.1; draft, proposed 2026-12-17, awaiting the author's approval,
    [ADR 0028](../docs/decisions/0028-barostat-and-drude-particles.md)).** A barostat never
    changes a core–Drude vector d_i = r_D,i − r_c,i: a move of the volume or the cell shape
    displaces each Drude particle exactly as its core. Whatever a backend scales (atoms, their
    centres of mass, molecule centres), an atom and its Drude particle move as one unit, and only
    such units count as scaled (they are at the temperature T).
    - The pressure conjugate to such a move is that of the scaled units, e.g. the molecular
      pressure above. `pressure_bar` and the pressure tensor keep their definition (all
      particles, every position strained). The tensors differ by
      Σ_i (μ_i u_i ⊗ u_i + d_i ⊗ F_d,i)/V, where F_d,i = −∂E/∂d_i at a fixed centre of mass of
      the atom. That difference vanishes in the adiabatic limit (F_d → 0, u → 0), and its
      average is zero up to a term of the Drude thermostat.
    - A backend whose barostat would change a core–Drude vector refuses a run with Drude
      particles and `[barostat]` (`E_UNSUPPORTED`). The run log names what the barostat scales.
  - Constraints act on cores.
- **Conserved quantity** of thermostatted or barostatted dynamics: H = K + E_pot plus the
  integrated work done by the thermostat and barostat (their "bath energy"). Reported as
  `conserved_energy`.

## 5. Drude oscillators (since 0.2.0)

A Drude particle of charge q_DP on a spring U = ½ k |d|² (system-package.md §5.4) has the
isotropic polarizability volume

    α = k_e q_DP² / k            (α in nm³, k_e in kJ mol⁻¹ nm e⁻², q_DP in e, k in kJ mol⁻¹ nm⁻²)

**Derivation.**
- In a uniform field the force on the Drude particle is q_DP E, where E is the force per unit
  charge (kJ mol⁻¹ nm⁻¹ e⁻¹). The spring balances it at d = q_DP E / k. The induced dipole is
  μ = q_DP d = (q_DP²/k) E, in e nm.
- The polarizability volume is defined as for a point charge Q, whose field is E = k_e Q/r²:
  μ = α Q/r² = α E/k_e (the Gaussian-unit α, the "Å³" of the literature).
- So α = k_e μ/E = k_e q_DP²/k. It does not depend on the sign of q_DP.

**Conversions** (at importers):
- **Spring constants.** Sources that write the spring as U = K_D d² (LAMMPS `bond_style
  harmonic`, CHARMM, OPLS&Pol SI Eq. 9) have k = 2 K_D. OPLS&Pol's K_D = 500 kcal mol⁻¹ Å⁻²
  gives k = 1000 × 4.184 × 100 = 418 400 kJ mol⁻¹ nm⁻², exactly.
- **Charge from α.** |q_DP| = √(α k / k_e). Example: α = 1 Å³ = 10⁻³ nm³ with k = 418 400 gives
  |q_DP| = 1.735359 e.
- **Eq. 13 of the OPLS&Pol SI.** It prints q_D = √(α · 2K_D), which holds in units with k_e = 1.
  In real units it is the relation above.
- **OpenMM** `DrudeForce` takes the Drude charge and α (nm³). It computes the same spring,
  k = k_e q²/α (checked with OpenMM 8.6.1).
