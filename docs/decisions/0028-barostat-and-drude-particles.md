# 0028 — Barostats and Drude particles (spec 0.2.1 draft)

- **Status:** **Proposed (Claude, 2026-12-17), awaiting author approval.** Issue #75. Nothing here is decided. The
  number 0028 was free on 2026-12-17; renumber at merge if another ADR took it.
- **Context:**
  - Spec 0.2.0 does not say how a barostat treats core–Drude separations (ADR 0026, "Not covered").
  - The OpenMM bridge (ucmd-engine #6/#7, POL-D3p) moves each Drude particle with its core's molecule, checks this at
    start and refuses otherwise. The Rust engine refuses Drude dynamics, so the bridge is our only NPT backend for Drude
    packages today.
  - OPLS&Pol's published densities, our reproduction target R0, were made with LAMMPS `fix tgnpt/drude` (Wang et al.,
    npj Comput. Mater. 12, 248 (2026), SI Note 11: `fix NPT all tgnpt/drude temp 333.15 333.15 200 1.0 50 iso 1.0 1.0
    1000`). What that fix does was not checked in #75 until now.
- **Proposed decision:** the text is in [units.md](../../spec/units.md) §4 and [run-config.md](../../spec/run-config.md)
  `[barostat]` (draft 0.2.1).
  1. **A barostat never changes a core–Drude vector.** A volume or shape move displaces each Drude particle exactly as
     its core. Whatever a backend scales (atoms, atomic centres of mass, molecule centres), an atom and its Drude
     particle are one unit, and only such units count as scaled.
  2. `pressure_bar` and the pressure tensor keep their 0.2.0 definition (all particles, affine strain of every
     position). The spec states how they differ from the pressure conjugate to rule 1, and that the mean difference is
     zero (derivation below).
  3. A backend whose barostat would change a core–Drude vector refuses NPT with Drude particles (`E_UNSUPPORTED`). The
     run log names what the barostat scales.
  4. Version **0.2.1**: no key, schema or fixture changes, and every 0.2.0 file means the same. ADR 0018 keeps patch
     versions for documentation. This one also adds a rule for backends, but 0.2.0 said nothing on the point, and no
     file changes meaning. The validator's `SPEC_VERSION` moves only when the author approves; it already accepts
     0.2.x.

## What other codes do (checked 2026-12-17)

| code | what a volume move does to d = r_D − r_c | pressure that drives it | source |
|---|---|---|---|
| **LAMMPS `fix tgnpt/drude`** (Son et al. 2019 grouping) | **scales it**: `remap()` converts *all* local particles to fractional coordinates and back (`domain->x2lamda(nlocal)`, no group mask), Drude particles included; `nh_v_press` scales the velocities of the fix group (in practice `all`) | `compute pressure` of group `all`, with `compute temp` of `all`: atomic virial and kinetic energy of all particles, i.e. units.md's `pressure_bar` | `src/DRUDE/fix_tgnh_drude.cpp` (lines 1088–1170, 1851ff.), `src/DRUDE/fix_tgnpt_drude.cpp` (constructor), LAMMPS `develop`, read 2026-12-17; docs: "all atoms are re-scaled to new positions" |
| LAMMPS `fix drude/transform/*` + `fix npt` on the cores (Howto drude2) | in reduced coordinates the Drude "position" *is* d. With the default `dilate all`, `fix npt` sends it through the same affine map as positions, d → s·d + (1 − s)·fixedpoint (fixedpoint = box centre by default), while its velocity is not scaled (the NPT group holds only the cores). With `dilate <cores group>` d is untouched | `thermo_press` (atomic, all particles), via `fix_modify` | `fix_drude_transform.cpp` (`real_to_reduced`), `fix_nh.cpp` (`remap`, `allremap`, `fixedpoint`); the d → s·d + (1 − s)·fixedpoint map is our reading of the source, **not tested** |
| **OpenMM `MonteCarloBarostat`** (bridge) | **unchanged**: moves each molecule rigidly by the displacement of its geometric centre; `DrudeForceImpl::getBondedParticles` puts each Drude particle in its core's molecule | `computeCurrentPressure`: kinetic part of molecular centres of mass, −dU/dV under centroid scaling | `ReferenceMonteCarloBarostat.cpp` (8.6.1, line 98: `pos /= molecule.size()`), common kernel `monteCarloBarostat.cc` (8.5.0), `MonteCarloBarostatImpl.cpp` |
| OpenMM ≥ 8.6 with `setScaleMoleculesAsRigid(false)` (also the Flexible/Anisotropic barostats) | scales it (every particle on its own); the acceptance then counts all particles, Drude particles included | atomic | `MonteCarloBarostat.h` 8.6.0+ (absent in 8.5.2); `MonteCarloBarostatImpl.cpp` 8.6.1 lines 86–93 |
| CHARMM VV2, Lamoureux & Roux, J. Chem. Phys. 119, 3025 (2003) | **not verified**: full text and `vv2.doc` were not reachable. From memory the paper's extended-system barostat acts on atom–Drude centres of mass, so d would be unscaled; this must be read before it is cited | — | — |
| GROMACS Drude branch (Lemkul et al., J. Comput. Chem. 36, 1473 (2015)) | extended Lagrangian: NVT only, by the MacKerell lab's page; NPT only with SCF Drude particles | — | mackerell.umaryland.edu/charmm_drude_ff.shtml |

So the two codes we can check do it differently: LAMMPS tgnpt/drude, which made the reference data, scales d; OpenMM
does not. The spec has to pick one and say why the other gives the same averages.

## Derivation

Notation per polarizable atom i: core mass M_c, Drude mass m, M = M_c + m, μ = M_c m/M; centre of mass R, relative
coordinate d = r_D − r_c, relative velocity u; F_d = (M_c F_D − m F_c)/M = −∂E/∂d at fixed R.

**1. The spring statement of the issue is right, but it is not the energy change of the system.** Under a scaling by
μ_s = (V′/V)^{1/3} the spring ½k d² becomes μ_s² · ½k d², so ΔU_s/U_s = (V′/V)^{2/3} − 1 = 2ΔV/(3V) + O((ΔV/V)²).
In the adiabatic limit, however, k d = q_D E (the Drude particle sits where the spring balances the field), and the
induced-dipole term −q_D E·d changes by −(μ_s − 1)k d² = −2(μ_s − 1)U_s. The two cancel to first order: the total
energy change of scaling d at fixed atoms is −(μ_s − 1)Σ d·F_d, which vanishes when F_d = 0. The spring energy alone is
therefore not why the rule matters.

**2. Both rules give the same mean pressure, not the same instantaneous one.** Splitting the all-particle (atomic)
pressure tensor of units.md §4 into atom centres of mass and relative coordinates:

    Σ m_k v_k⊗v_k + Σ r_k⊗F_k  =  [Σ M V⊗V + Σ R⊗(F_c + F_D)]  +  Σ (μ u⊗u + d⊗F_d)

The first bracket is conjugate to rule 1 (scale R, keep d); the full left side is conjugate to scaling every particle
(LAMMPS tgnpt/drude). The last term is the difference. From d/dt ⟨μ d·u⟩ = 0 in a steady state:
⟨μ u²⟩ + ⟨d·F_d⟩ = ⟨ξ_D μ d·u⟩ (the Drude Nosé–Hoover friction ξ_D), so the trace of the difference has zero mean up to
that thermostat term; it vanishes identically in the adiabatic limit. Its two parts are each about N_D k_B T_D/V:
6.4 bar for the 7036-atom R0 box (N_D = 3708, T_D = 1 K, V ≈ 80 nm³ at 1.17 g/cm³). POL-D3p's GPU run saw atomic
+34 bar and molecular +22 bar over 40 ps with ±80 bar block noise, consistent with this. The ensemble of the atoms in
the adiabatic limit is the same under both rules: by Hellmann–Feynman the derivative of min_d E with respect to the
strain does not depend on how d is carried along.

**3. For a Monte Carlo barostat, scaling d is wrong by about 1900 bar.** MC acceptance carries −n k_B T ln(V′/V), with
n the number of scaled units, all assumed to be at the barostat's temperature T. If the n units include the Drude
coordinates, held at T_D ≈ 1 K, the move balances P = (n_hot + N_D) k_B T/V + virial terms, while the virial of the
cold coordinates gives back only about N_D k_B T_D/V. The atoms then sit at a mechanical pressure lower than the target
by N_D k_B (T − T_D)/V: **1870 bar** on the R0 box at 293 K, so the box expands. In general, for an ideal gas of
polarizable atoms,

    ⟨V⟩ = [(n + 1) k_B T − (2/3)⟨U_s⟩] / P,

which is the ideal gas, (N + 1) k_B T/P, only if n = N (rule 1), or if n = 2N and the oscillators are at T
(⟨U_s⟩ = (3/2) N k_B T).

**Check** (OpenMM 8.6.1, Reference platform, 64 atoms on OPLS&Pol's spring k = 418 400 kJ mol⁻¹ nm⁻², 300 K, 1000 bar,
MC move every step, 10⁵ steps of 0.5 fs; script and numbers in [docs/research/barostat-drude](../research/barostat-drude/README.md)):

| barostat scales | T_D | ⟨U_s⟩/(N k_B T_D) | ⟨V⟩/V_ideal (10 blocks) | predicted, point 3 with the measured ⟨U_s⟩ | at equipartition |
|---|---|---|---|---|---|
| molecules (OpenMM default; rule 1) | 1 K | 14.2 | **1.0007 ± 0.0012** | 1 | 1 |
| every particle | 1 K | 9.77 | **1.9620 ± 0.0021** | 1.9632 | 1.9813 |
| every particle (control) | 300 K | 0.459 | 1.6845 ± 0.0021 | 1.6834 | 1 |

V_ideal = (N + 1) k_B T/P = 2.692 nm³. The control's oscillators did not reach equipartition (weakly thermostatted, mutually
uncoupled harmonic oscillators; Nosé–Hoover is not ergodic on them); the relation of point 3 holds in all rows.

Deterministic barostats (Martyna–Tobias–Klein, as in tgnpt/drude) use the instantaneous kinetic energy, not n k_B T,
so for them the cold coordinates contribute 2K_rel + d·F_d with zero mean, as in point 2: scaling d is not wrong
there, only different. C-rescale (our Rust engine's barostat) was not analysed for this; the engine refuses Drude
dynamics anyway.

## Why rule 1, and not "scale every particle"

- It is the rule our only Drude NPT backend implements and checks at start (bridge test
  `test_a_barostat_move_keeps_every_core_drude_vector`).
- It is correct for every barostat type: MC (point 3) and deterministic. "Scale every particle" is correct only for
  barostats that use the instantaneous kinetic energy, so a spec that allowed it would have to name barostat types.
- d is an electronic coordinate: in the adiabatic limit it is set by the local field, not by the box. Rule 1 keeps the
  Drude particles on the Born–Oppenheimer-like surface during a move; scaling d pushes them off it by (μ_s − 1)d.
- OPLS&Pol's LAMMPS densities stay comparable: in the adiabatic limit both rules sample the same distribution of the
  atoms (point 2). The remaining differences are O(T_D) and dynamic. Whether R0's density differs measurably between
  the two is a question for the D4 gate's runs, not for the spec.

## Backend deviation: molecular pressure about geometric centres

units.md §4 defines W_mol about centres of mass. OpenMM differentiates under a scaling of geometric centres C_G, so
its `pressure_molecular_bar` differs per state by Σ_G (C_G − R_G)·F_G/(3V). Both are valid barostat pressures (the MC
move is exact for any per-molecule reference point, because the Jacobian is the same), so the means agree; single
states do not. A 0.4 amu Drude particle counts in the centroid like a heavy atom. Proposed: keep it as a recorded
backend deviation (ucmd-engine `bridge/README.md`), not a spec change: the column is for monitoring, and averages are
what the spec promises.

## Precision of the tensor

Recorded as a proposal in [polarizability.md](../design/polarizability.md), next to #73's decision: Drude production
tensors in double (≤ 0.24 bar vs 5–14 bar in mixed), which #73's `gpu-hip-double-pol` already implies.

## Consequences

- The bridge already conforms. It now also refuses OpenMM ≥ 8.6's `scaleMoleculesAsRigid = false` for Drude packages
  (ucmd-engine branch `claude/issue-75-barostat-drude`, test `test_a_barostat_that_scales_every_particle_is_caught`).
- A future LAMMPS or i-PI backend may not use `fix tgnpt/drude` as it is; with `drude/transform` it must dilate only
  the cores' group (`dilate`), or refuse.
- Comparisons with OPLS&Pol's LAMMPS numbers name the barostat difference.
- Not covered: whether C-rescale with Drude particles needs more than rule 1 (when the engine gets Drude dynamics), and
  a temperature group for molecular centres of mass (ADR 0026, still open).

## Questions for the author

- **Q28.1** Rule 1 (core–Drude vectors never scaled) in spec 0.2.1? *(Recommended: yes.)*
- **Q28.2** Version 0.2.1 rather than 0.3.0? *(Recommended: 0.2.1; no file changes meaning.)*
- **Q28.3** The centroid molecular pressure of OpenMM as a recorded backend deviation, not a refusal? *(Recommended:
  yes.)*
- **Q28.4** Drude tensors in double only (polarizability.md)? *(Recommended: yes, it follows from #73.)*
