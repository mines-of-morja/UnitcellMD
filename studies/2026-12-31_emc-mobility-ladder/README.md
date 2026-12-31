# 2026-12-31 — What makes M1's EMC too slow? From M1 to R0 one step at a time

**Status: written before the runs; in the queue (§5).** Asked by the author on 2026-12-31: first find out why the viscosity is so far off, then run
dynamics for evaluation. Prepared by Claude Opus 5.6 (`claude-opus-5-6`). Every variant is a diagnostic, never a model (ADR 0027).

## 1. Question

M1's neat EMC is about 3 times too viscous. For EMC, M1 and R0 have **the same** bonds, angles, torsions, impropers, 1-4 scaling and Lennard-Jones types
(`variants.py` checks this and stops otherwise). R0 differs in the charges, the Drude particles and a factor 0.9764 on ε between EMC molecules.
Yet R0's EMC diffuses at 0.956 · 10⁻⁹ m²/s (3.23 nm box) and M1's at 0.402 (4.37 nm box, about 1 % denser). Which difference makes this factor of about 2.4?

**Known before these runs:**
- OPLS&Pol's SI Table 13, EMC, 10⁻⁹ m²/s: 0.414 (1.14·CM1A charges, as M1), 0.546 (RESP charges), 0.915 (OPLS&Pol).
- Stored 2 ns NPT runs with friction, D relative to M1 (branch `claude/velcheck-causes`): charges / 1.14 1.81; R1's q′ without Drude particles 2.81;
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
tail. HIP mixed; `drude_qm1` in double. Start check against the same System in double precision on OpenMM's Reference platform (10⁻⁵ in energy and
10⁻⁴ in forces for mixed, 10⁻⁶ and 10⁻⁵ for double); there is no engine reference for these packages.

**Measured:** D of the molecule centres (MSD, 20 to 100 ps, five blocks). All runs have the same box, so no size correction enters the ratios.
The centres are stored every 1 ps, so that the viscosity can be read from the same runs with the transverse-motion method of
`claude/velcheck-transport`. D is a stand-in for the viscosity, not the viscosity itself.

## 4. Readings (fixed before the runs)

Share of a step = its change of ln D divided by ln(D_R0 / D_m1); LJ, charges and polarization add up to 1.

- **Main cause:** a share of 0.6 or more, with 2 SE not reaching below 0.4. Charges and polarization are judged in both orders; if the two orders disagree,
  they act together and are reported as one.
- **Shared:** no step reaches that.
- **Torsions:** a share of `no_torsion` below 0.25 means that the barriers are not the cause of M1's slowness. Above 0.6 they are a strong lever, and QM torsions
  must be tested in the liquid. In between: a secondary term.
- **Valid only if** the centres of every run lie within 1 K of 298.15 K.

**What it cannot show:** whether R0 is right. Its viscosity is not measured yet, there is no measured D for EMC, and OPLS&Pol's own DMC is still 1.65 times
too slow (1.573 against 2.60). DMC and EC need their own runs.

## 5. Running it

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as <session> --title "EMC ladder, 4 variants" -- bash <this study>/run.sh fixed
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> --title "EMC ladder, Drude with M1 charges" -- bash <this study>/run.sh drude

Then `reading.py ~/ucmd-runs/2026-12-31_emc-mobility-ladder ~/ucmd-runs/2026-12-31_drude-com-thermostat/emc_200`. Tests: `pytest` in this folder (4).
Smoke test of every variant on the CPU: done (`SMOKE=1`).

## 6. Result

Not run yet.
