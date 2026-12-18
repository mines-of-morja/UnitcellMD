# Monte Carlo barostat with cold Drude oscillators (2026-12-17, issue #75)

- **Label:** exploration, evidence for [ADR 0028](../../decisions/0028-barostat-and-drude-particles.md) (proposed). A tiny
  CPU check on OpenMM's Reference platform, no queue job.
- **Question:** may a barostat scale core–Drude vectors? LAMMPS `fix tgnpt/drude` does, OpenMM's default
  MonteCarloBarostat does not, and OpenMM ≥ 8.6 can be switched to do it (`setScaleMoleculesAsRigid(False)`).

## 1. Answer

Not with a Monte Carlo barostat. Its acceptance counts every scaled unit at the barostat's temperature T. If the cold
Drude coordinates (T_D ≈ 1 K) are among them, the atoms end at a mechanical pressure that is too low by
N_D k_B (T − T_D)/V. A polarizable ideal gas comes out at twice its volume; on the 7036-atom R0 box the error would be
about 1870 bar.

## 2. Prediction

An ideal gas of N polarizable atoms (core plus Drude particle on a spring, nothing between atoms). The MC acceptance
uses ΔU + PΔV − n k_B T ln(V′/V), with n the number of scaled units. A move by μ = (V′/V)^{1/3} turns the spring energy
U_s of the scaled core–Drude vectors into μ² U_s. The volume distribution is then p(V) ∝ V^n exp(−[PV + (V/V₀)^{2/3}U_s]/k_BT),
and its mean satisfies

    ⟨V⟩ = [(n + 1) k_B T − (2/3)⟨U_s⟩] / P.

- rigid (n = N, U_s not scaled): (N + 1) k_B T/P, the ideal gas;
- every particle (n = 2N): the ideal gas only if ⟨U_s⟩ = (3/2) N k_B T, i.e. if the oscillators are at T. With
  T_D ≪ T it is (2N + 1) k_B T/P, about twice the ideal gas.

## 3. Check

    tools/oracle/.venv/bin/python -I docs/research/barostat-drude/mc_jacobian.py docs/research/barostat-drude/mc_jacobian.json

OpenMM 8.6.1, Reference platform; 64 atoms (core 11.611 amu, Drude 0.4 amu), spring k = 418 400 kJ mol⁻¹ nm⁻²
(OPLS&Pol's K_D = 500 kcal mol⁻¹ Å⁻², k = 2 K_D, spec units.md §5); 300 K, 1000 bar; DrudeNoseHooverIntegrator
(0.5 fs; collision frequencies 0.1 ps⁻¹ for the atoms and 0.02 ps⁻¹ for the Drude oscillators, i.e. weak coupling), MonteCarloBarostat every step; 2·10⁴ steps equilibration, 10⁵ steps sampled
every 10; error from 10 blocks. About 13 min of one CPU core.

| barostat scales | T_D | ⟨U_s⟩/(N k_B T_D) | ⟨V⟩/V_ideal (10 blocks) | predicted, §2 with the measured ⟨U_s⟩ | at equipartition |
|---|---|---|---|---|---|
| molecules (OpenMM default; rule 1) | 1 K | 14.2 | **1.0007 ± 0.0012** | 1 | 1 |
| every particle | 1 K | 9.77 | **1.9620 ± 0.0021** | 1.9632 | 1.9813 |
| every particle (control) | 300 K | 0.459 | 1.6845 ± 0.0021 | 1.6834 | 1 |

V_ideal = (N + 1) k_B T/P = 2.692 nm³. The control's oscillators did not reach equipartition (weakly thermostatted, mutually
uncoupled harmonic oscillators; Nosé–Hoover is not ergodic on them); the relation of §2 holds in all rows.

## 4. Caveat

The oscillators of this test do not reach equipartition: nothing couples them to the atoms or to each other, and a
Nosé–Hoover chain is not ergodic on uncoupled harmonic oscillators. The control row (oscillators thermostatted at T)
therefore does not give the ideal gas. The formula of §2, with the measured ⟨U_s⟩, is what the test checks, and it
holds in both rows that scale every particle. In a liquid the oscillators are coupled through the fields, but the
Drude thermostat holds them at T_D, so the large error of §1 remains.
