# 2026-12-31 — What makes M1's EMC too slow? From M1 to R0 one step at a time

**Status: readings written before the runs; two of five runs complete, result provisional (§6).** Asked by the author on 2026-12-31: first find out why the viscosity is so far off, then run
dynamics for evaluation. Prepared by Claude Opus 5.6 (`claude-opus-5-6`). Every variant is a diagnostic, never a model (ADR 0027).

## 1. Question

M1's neat EMC is about 3 times too viscous. For EMC, M1 and R0 have **the same** bonds, angles, torsions, impropers, 1-4 scaling and Lennard-Jones types
(`variants.py` checks this and stops otherwise). R0 differs in the charges, the Drude particles and a factor 0.9764 on ε between EMC molecules.
Yet R0's EMC diffuses at 0.956 · 10⁻⁹ m²/s (3.23 nm box) and M1's at 0.402 (4.37 nm box, about 1 % denser). Which difference makes this factor of about 2.4?

**Known before these runs:**
- OPLS&Pol's SI Table 13, EMC, 10⁻⁹ m²/s: 0.414 (1.14·CM1A charges, as M1), 0.546 (RESP charges), 0.915 (OPLS&Pol).
- Stored 2 ns NPT runs with friction, D relative to M1 (branch `claude/viscosity-causes`): charges / 1.14 1.81; R1's q′ without Drude particles 2.81;
  ε × 0.85 1.97; ε × 0.70 3.58. They differ in density. So a strong effect of the charges is expected here.

## 2. Variants (200 EMC, R0's box and start, the same volume for all)

| name | charges | Drude particles | ε(EMC–EMC) | torsions |
|---|---|---|---|---|
| `m1` | M1 | no | × 1 | M1 |
| `m1_lj` | M1 | no | × 0.9764 | M1 |
| `q_r0` | R0 | no | × 0.9764 | M1 |
| R0 (done, [prototype](../2026-12-31_drude-com-thermostat/README.md)) | R0 | yes | × 0.9764 | M1 |
| `drude_qm1` | M1 | yes | × 0.9764 | M1 |
| `no_torsion` | M1 | no | × 1 | all proper torsion terms zero, 1-4 terms kept |

- `m1` → `m1_lj` → `q_r0` → R0 changes one thing at a time. `drude_qm1` takes charges and polarization in the other order.
- `no_torsion` is an upper bound: it shows how much the barriers can matter at all. Its conformers change too.
- The volume is R0's in all runs, so the density step between M1 and R0 is not part of the comparison.
- In the variants without Drude particles the factor on ε also acts on the 1-4 and other LJ pairs inside a molecule.

## 3. Protocol

NVT, 298.15 K, 1 fs, 5 ns with the first 0.5 ns left out, the two-group thermostat of the prototype for every variant, PME 10⁻⁵, 1.2 nm cutoff with LJ
tail. HIP mixed; `drude_qm1` in double. Start check against the same System in double precision on OpenMM's Reference platform, at the engine's check positions
(every particle displaced by a Gaussian of 0.01 nm): 10⁻⁶ in energy; in forces 10⁻⁴ for mixed and 10⁻⁵ for double. There is no engine reference for
these packages. For R0 the Reference platform agrees with the engine to 6 · 10⁻¹⁰ in energy and 4 · 10⁻¹⁴ in forces.

**The first start on 2026-12-31 was refused by this check, before any step:** `m1` 1.7 · 10⁻³ in forces, `drude_qm1` 7.0 · 10⁻⁶ in energy and 2.3 · 10⁻⁵ in
forces. The script had compared at the minimized start, where the largest force is about 100 instead of 30 000 kJ/mol/nm, so a relative limit means
something else there. The engine displaces the particles for exactly this reason. Now the script does the same; the force limits are unchanged and
the energy limit for mixed went from 10⁻⁵ to 10⁻⁶. `run.sh check` shows the differences force by force.

**Diffusion:** D of the molecule centres (MSD, 20 to 100 ps, five blocks). All runs have the same box, so no size correction enters the ratios.

**Viscosity** from the same molecule centres (stored every 1 ps) with `transverse.py` of `claude/viscosity-causes`: slope from 10 to 60 ps, as for M1's
neat EMC there, 0.5 ns skipped, 1/η linear in k² to k = 0. One 5 ns run of 200 molecules gives about 5 %. `centres_npz.py` makes its input.
This paragraph and §3.1 were added after the refused first start, before any variant had made a step.

### 3.1 R0's viscosity, from the finished prototype run

| neat EMC, 25 °C, same method and lags | η(k → 0), mPa·s | against 0.65 measured |
|---|---|---|
| M1 (3 runs, 4.37 nm box, `transverse_oemc.json`) | 2.64 ± 0.22 | 4.1 |
| M1, V-1's runs (3 runs, 4.37 nm box, `transverse_v1emc.json`) | 2.66 ± 0.25 | 4.1 |
| **R0** (1 run, 3.23 nm box, `result/transverse_r0.json`) | **1.20 ± 0.06** | **1.8** |

Errors are statistical only. R0's smallest box vector alone gives 1.11 ± 0.04. The step to k = 0 adds an uncertainty that the ± 0.06 does not contain: this
script gives 1.20, 1.22 and 1.21 for lags of 10–60, 20–100 and 40–200 ps, a second, independent evaluation of the same centres by another session 1.22, 1.32
and 1.37. **R0 is therefore quoted as 1.2 to 1.4 mPa·s, 1.8 to 2.1 times the measured value.** So R0 brings the factor from 4.1 down to about 2.
Its EMC is also still too cohesive (ΔH_vap about 47.5 against 40.35 kJ/mol).

## 4. Readings (fixed before the runs)

Share of a step = its change of ln D divided by ln(D_R0 / D_m1); LJ, charges and polarization add up to 1.

- **Main cause:** a share of 0.6 or more, with 2 SE not reaching below 0.4. Charges and polarization are judged in both orders; if the two orders disagree,
  they act together and are reported as one.
- **Shared:** no step reaches that.
- **Torsions:** a share of `no_torsion` below 0.25 means that the barriers are not the cause of M1's slowness. Above 0.6 they are a strong lever, and QM torsions
  must be tested in the liquid. In between: a secondary term.
- **Viscosity:** the same shares, computed with ln(1/η) instead of ln D. The two must name the same main cause; if they do not, the viscosity decides.
  Lags of 10–60 ps for every variant. η at the smallest box vector is reported beside η(k → 0); if the two name different main causes, the viscosity reading
  is open. (This sentence was added on 2026-12-31 while `m1` was running, before any variant was analysed.)
- **Valid only if** the centres of every run lie within 1 K of 298.15 K.

**What it cannot show:** why R0 is still about 2 times too viscous. There is no measured D for EMC, and OPLS&Pol's own DMC is still 1.65 times
too slow (1.573 against 2.60). DMC and EC need their own runs.

## 5. Running it

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as <session> --title "EMC ladder, 4 variants" -- bash <this study>/run.sh fixed
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> --title "EMC ladder, Drude with M1 charges" -- bash <this study>/run.sh drude

Then `reading.py ~/ucmd-runs/2026-12-31_emc-mobility-ladder ~/ucmd-runs/2026-12-31_drude-com-thermostat/emc_200`. Tests: `pytest` in this folder (4).
Smoke test of every variant on the CPU: done (`SMOKE=1`).

## 6. Result so far (2027-01-02, provisional)

The queue was paused on 2027-01-01. `m1` and `q_r0` are complete, `m1_lj` has 2 of 5 ns, `no_torsion` and `drude_qm1` have not started. Centres within 0.4 K of 298.15 K in all.

| | D, 10⁻⁹ m²/s | η(k → 0), mPa·s | η(k_min) |
|---|---|---|---|
| `m1` | 0.423 ± 0.006 | 2.14 ± 0.12 | 2.07 ± 0.10 |
| `m1_lj` (1.6 ns) | 0.422 ± 0.011 | 2.37 ± 0.15 | 2.33 ± 0.11 |
| `q_r0` | 0.677 ± 0.009 | 1.50 ± 0.09 | 1.47 ± 0.07 |
| R0 | 0.956 ± 0.010 | 1.20 ± 0.06 | 1.10 ± 0.04 |

| share | LJ | charges | polarization |
|---|---|---|---|
| ln D | 0.00 ± 0.04 | 0.58 ± 0.03 | 0.42 ± 0.02 |
| ln 1/η, k → 0 | −0.18 ± 0.15 | 0.79 ± 0.15 | 0.39 ± 0.14 |
| ln 1/η, k_min | −0.19 ± 0.11 | 0.73 ± 0.11 | 0.46 ± 0.10 |

**No reading by §4 yet:** the second order of the steps (`drude_qm1`) is missing. What can be said: the LJ factor does nothing measurable, and charges and Drude particles together make the whole
step from M1 to R0. Why, and what follows, is in `studies/2027-01-02_static-root-cause`.
