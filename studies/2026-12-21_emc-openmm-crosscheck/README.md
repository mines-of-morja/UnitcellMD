# 2026-12-21 — Cross-check: does plain OpenMM give the same EMC diffusion as our engine?

Planned 2026-12-21 on the author's request ("yes and open an issue"), as part of the force-field diagnosis
([docs/research/forcefield-diagnosis-2026-12-21.md](../../docs/research/forcefield-diagnosis-2026-12-21.md)).
This README, the scripts and their tests were committed before the first GPU run.

## 1. Question

M1's liquid is too slow:
- pure LigParGen EMC is 2.8× too viscous (V-1);
- the 1 M box is 4.2× too viscous (V-1);
- the Gruber electrolyte is 2.5–4.2× too viscous (studies of 12-08 and 12-16).

All of these were run by our engine: the Rust run loop, the bridge's OpenMM System, and the integrator and thermostat
as OpenMM CustomIntegrators.

**Question:** does an independent route give the same dynamics for the same model and the same state point?
- The System is built by `tools/oracle`.
- The integrator and thermostat are OpenMM's own `NoseHooverIntegrator`.
- There is no ucmd code in the loop.

If yes, the slowness belongs to the force field, not to the engine. D is a test quantity. No parameter is chosen
from it.

## 2. Method

**Same model and state as V-1's EMC arm**
- Packages `emc_s{1,2,3}_0p5`: 500 EMC, 7500 atoms, SC-1's mean volume.
- 1 fs, Nosé–Hoover chain of 3 with 1/τ = 1 ps⁻¹. The target is T₀ + (1/3)·ΔT_half = 300.16 K, so that the molecule
  centres sit at T₀ = 298.15 K as in V-1. V-1's own target is T₀ − (2/3)·ΔT_half = 294.121 K (`temperatures.json`,
  ADR 0020): ucmd's thermostat holds the on-step kinetic energy, OpenMM's integrator the half-step one.
  *Changed 2026-12-21 before any run, approved by the author; the first version used 294.121 K here too.*
- Centre-of-mass motion removed every 100 steps.
- PME 10⁻⁵, LJ truncated at 1.4 nm.
- The LJ tail is a constant at fixed volume and is left out of the forces.
- Maxwell–Boltzmann start at T_set.
- 600 000 steps, with a frame (unwrapped positions, velocities, box) every 1000 steps: the same as V-1.
- HIP, mixed precision, in the image `ucmd-openmm:gfx906-hip` (OpenMM 8.5).
- Seeds 20261222–20261224. These are not V-1's: the two arms are independent samples.

**What is independent, and what is not**
- **Independent:**
  - the System construction (oracle versus bridge);
  - the integrator and thermostat (OpenMM's built-in versus ucmd's operators as CustomIntegrators);
  - the run loop, the identity tracker and the output writer.
- **Not independent:**
  - OpenMM's force kernels, which both routes use on the GPU;
  - the analysis, which is deliberately the same for both arms.

  The force kernels are covered separately: validity condition 1 compares the oracle with the Rust engine's CPU
  forces.

**Files**
- `ref_run.py`: one run, inside the image.
- `run.sh`: the queue command, with Docker and the GPU reaper as in the bridge wrapper.
- `h5md_min.py`: writes the trajectory in the layout that `ucmd_analysis.io.read_h5md` reads.

## 3. Validity conditions (fixed now)

1. **Same model.** At the engine's reference configuration of each V-1 run (`out/backend-reference`), the oracle's
   energy (with the analytic tail) and forces on OpenMM's double-precision Reference platform agree with the Rust
   engine's CPU values. The check uses the bridge's metric and the tolerances stored in the reference: energy 10⁻⁶,
   forces 10⁻⁵ relative. If it fails, `ref_run.py` refuses to run.
   - **Smoke test, 2026-12-21, s1:** energy 6.1·10⁻¹⁰, forces 6.3·10⁻⁸.
2. **Same temperature.** In both arms, T_com of every run lies within 2 SE or 0.5 K of T₀ = 298.15 K (ADR 0020; V-1's
   `com_temperature`, 50 ps skipped).
   - V-1's arm passed: 298.17, 297.90 and 298.07 K.
3. **Complete runs:** 601 frames each.

## 4. Analysis (`analyze.py`, tests in `test_analyze.py`)

**Per run, after 50 ps:**
- D_EMC from `ucmd_analysis.transport.diffusion`: centres of mass, barycentric frame, 5 blocks, fit window 10–50 % of
  the block. There is no Yeh–Hummer correction: both arms have the same box.
- T_com as in V-1.

**Per arm:** the mean of the three runs, and its standard error. **Ratio:** r = D_OpenMM / D_ucmd, with first-order
error propagation.

    ucmd-analysis/.venv/bin/python studies/2026-12-21_emc-openmm-crosscheck/analyze.py --root . \
        --ref-runs ~/ucmd-runs/2026-12-21_emc-openmm-crosscheck/runs --out result.json

## 5. Readings (confirmed by the author on 2026-12-21, before any run)

| Reading | Condition | Meaning |
|---|---|---|
| **A** | \|r − 1\| ≤ 2 SE | The engine's dynamics agree with OpenMM's for this model. EMC's 2.8× viscosity and the slow transport of M1 belong to the force field. |
| **B** | \|r − 1\| > 2 SE, but ≤ 0.10 | There is an engine-side difference. It is reported and looked into, but it cannot explain a factor of 2.5–4. |
| **C** | \|r − 1\| > 0.10 and > 2 SE | The engine is suspected. Force-field conclusions from M1's transport are on hold until the difference is explained. |

- The 2 SE rule is the one T3 used.
- The 10 % boundary is our choice, confirmed by the author with the readings; it is not from a source. The question it answers is whether the engine could
  account for a factor of 2.5–4, so its exact value matters little.
- **Expected resolution**, measured on V-1's arm with this `analyze.py` on 2026-12-21, before any reference run:
  - D_EMC = 3.98, 3.91 and 3.97·10⁻¹⁰ m²/s, mean 3.952·10⁻¹⁰ ± 0.6 % (SE over runs);
  - block errors within a run are 1.5–4.6 %;
  - T_com is 298.17, 297.90 and 298.07 K.

  An SE from three runs is itself uncertain. The test resolves differences of roughly 2–5 %.

## 6. Cost and running

- **Cost:** one plain-OpenMM run without the pressure tensor is expected to take well under an hour on HIP. Each job
  stops after 110 min at a checkpoint (exit 3); the same run is then submitted again.
- **Queue:** three command jobs, `gpu-hip-mixed`, run from the UnitcellMD root:

      python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --title "EMC cross-check s1" -- \
          bash ../UnitcellMD-wtff/studies/2026-12-21_emc-openmm-crosscheck/run.sh s1

- **Data:** on ext4, under `~/ucmd-runs/2026-12-21_emc-openmm-crosscheck/runs/` (studies/README.md).

## 7. Problem found and fixed before the runs (2026-12-21): the thermostat target did not fit this integrator

**With the first commands, all three runs were expected to fail validity condition 2.** The jobs (`j20261221-091408-efa7`,
`-f81c`, `j20261221-091409-c797`) were cancelled before they started.

- **Why:** V-1's target, 294.121 K = T₀ − (2/3)·ΔT_half with ΔT_half = 6.04 K, is for a thermostat that holds the on-step
  kinetic energy, as ucmd's does (ADR 0020). `NoseHooverIntegrator` is a "middle" leapfrog integrator and holds the
  half-step kinetic energy. That one lies ΔT_half/3 above the temperature of the slow modes.
- **Effect on EMC (calculated):** T_com = 294.12 − 6.04/3 = 292.1 K, 6 K below T₀. The band is 0.5 K or 2 SE, about 1 to
  1.5 K here. D would be roughly 12–19 % low for an activation energy of 15–25 kJ/mol (an assumed range). Without
  condition 2 that would have looked like reading C.
- **Check** (`check_thermostat.py`, OpenMM 8.5 of the run image, CPU, 250 ps each; a toy liquid with T₀ = 298.15 K and
  ΔT_half = 4.9–5.0 K):

  | target | T_half-step | T_com measured | T_com expected (target − ΔT_half/3) |
  |---|---|---|---|
  | T₀ − (2/3)·ΔT_half, as first queued | 294.62 ± 0.45 K | 293.39 ± 0.61 K | 293.2 K |
  | T₀ + (1/3)·ΔT_half | 299.62 ± 0.33 K | 297.43 ± 0.60 K | 298.1 K |

- **Changed, approved by the author on 2026-12-21:** target T₀ + (1/3)·ΔT_half = 300.16 K in `run.sh`, for this arm only.
  T₀, the model, the validity conditions and the readings stay. Queued again as `j20261221-203704-2679`, `-5976` and
  `-d7f8`.

## 8. Result (2026-12-22): reading A

Jobs `j20261221-203704-2679`, `-5976` and `-d7f8` (gpu-hip-mixed, study commit `275dd34`), 600 000 steps each, exit 0.
Analysed with this folder's `analyze.py`, unchanged since the plan; the same numbers came out twice, from another session's
gate job and from a rerun on 2026-12-22. Output: [`result/result.json`](result/result.json).

    ucmd-analysis/.venv/bin/python studies/2026-12-21_emc-openmm-crosscheck/analyze.py --root . \
        --ref-runs ~/ucmd-runs/2026-12-21_emc-openmm-crosscheck/runs --out result.json

| run | D_EMC ucmd / 10⁻¹⁰ m²/s | T_com ucmd / K | D_EMC OpenMM / 10⁻¹⁰ m²/s | T_com OpenMM / K | identity, energy / forces |
|---|---|---|---|---|---|
| s1 | 3.978 ± 0.184 | 298.17 ± 0.76 | 4.022 ± 0.196 | 298.04 ± 0.68 | 6.1·10⁻¹⁰ / 6.3·10⁻⁸ |
| s2 | 3.907 ± 0.060 | 297.90 ± 0.49 | 3.935 ± 0.062 | 296.74 ± 0.73 | 2.9·10⁻¹⁰ / 8.7·10⁻⁸ |
| s3 | 3.972 ± 0.120 | 298.07 ± 0.77 | 4.110 ± 0.170 | 298.20 ± 0.90 | 1.4·10⁻⁹ / 6.6·10⁻⁸ |
| mean ± SE over runs | **3.952 ± 0.023** | | **4.022 ± 0.050** | | tolerances 10⁻⁶ / 10⁻⁵ |

D errors per run are block SEMs; T_com errors are SEs. T₀ = 298.15 K.

- **Ratio OpenMM / ucmd: 1.0177 ± 0.0140.** |r − 1| = 0.018 is below 2 SE = 0.028: **reading A** (§5). The engine's
  dynamics agree with plain OpenMM's for this model, so EMC's 2.8× viscosity and M1's slow transport belong to the force
  field.
- **Validity (§3):** all three identity checks pass, and T_com of all six runs lies within 2 SE or 0.5 K of T₀. The
  closest is OpenMM s2, 1.41 K below T₀ against a band of 1.46 K (2 SE). Without that run the OpenMM mean is 4.066, and
  the ratio would still be within 3 %.
- **The corrected target worked:** the OpenMM arm's molecule centres average 297.66 K. With the first target (294.12 K,
  §7) they were expected near 292 K, and every run would have failed condition 2. This is the first check of §7 on the
  real system.
- **Not shown by this test:** anything about the force field itself, and the ucmd arm's integrator at other time steps or
  for Drude packages.
