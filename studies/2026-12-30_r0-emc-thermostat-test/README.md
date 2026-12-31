# 2026-12-30 — Does the dual Nosé–Hoover thermostat make R0's EMC molecules too warm?

**Status: done (2026-12-31). The offset is not a time-step error (§10); the next step is the design note
[drude-thermostat.md](../../docs/design/drude-thermostat.md).** Step 1 of decision D2 in
[delegated-2026-12-29.md](../../docs/decisions/delegated-2026-12-29.md). Prepared by Claude Opus 5.6 (`claude-opus-5-6`).

## 1. Question

In C0's arm L (R0, the published polarizable model, neat EMC, 298.15 K) the molecule centres run at 303.3 K and the internal
vibrations at 296.7 K. Son et al. 2019 report this pattern for dual Nosé–Hoover thermostats with flexible Drude molecules. Is the
thermostat the cause here, or is it the bridge or the model?

## 2. Method

- **Same as arm L:** package, start, model and settings (`emc_200/T25C`, 200 EMC at OPLS&Pol's density, NVT, 1 fs), the bridge's own
  OpenMM system (`eb50e42`), HIP double. The start check against the Rust engine uses the same limits (10⁻⁶, 10⁻⁵).
- **Changed:** OpenMM's `DrudeLangevinIntegrator` instead of `DrudeNoseHooverIntegrator`. Atoms (with their Drude particle): 298.15 K,
  5 ps⁻¹. Core–Drude motion: 1 K, 20 ps⁻¹. Langevin noise acts on every particle, so heat cannot pile up in the slow motions.
- **Length:** 0.5 ns discarded, then 2 ns. A row every 0.2 ps.
- **Not a transport run:** friction changes diffusion and viscosity. Neither is read from it.

## 3. Analysis (`motion.py`, `reading.py`)

- The kinetic energy is split into molecule centres, whole-molecule rotation and internal motion. A Drude particle counts in its atom.
- Errors: ten blocks.
- **Checked on arm L's own trajectory** (`check_arm_l.py`, last 10 ns, 501 frames): centres 302.95 ± 0.72 K, rotation 302.97 ± 1.02 K,
  internal 296.79 ± 0.13 K. The 2026-12-29 check found 303.29 ± 0.27, 302.78 ± 0.47 and 296.69 ± 0.13 K with all frames.

## 4. Readings (fixed before the run, from decision D2)

| centres minus 298.15 K | reading | then |
|---|---|---|
| within 2 SE or 1 K | the dual Nosé–Hoover scheme causes the offset | design note for a thermostat with a group for the molecular centres (needs a spec change, the author's) |
| more than +3 K | the explanation is refuted | look at the bridge and the model |
| anything else | undecided | extend once, to 5 ns |

**Second use, backward step 1** ([forcefield-iteration.md](../../docs/design/forcefield-iteration.md) §8): the mean potential energy per
molecule is the liquid half of R0's heat of vaporization. Friction does not change it. It is used only if centres, rotation and
internal motion are all within 1 K of 298.15 K; otherwise the value is provisional. The gas half is a later CPU study. The limits for
that number are fixed now: **≤ 43 kJ/mol**, charges and polarization repair M1's cohesion error (M1: 54.6, target 40.5 ± 1.0);
**≥ 50**, they do not, and Lennard-Jones or torsions carry it; between, both. The density is OPLS&Pol's, not R0's own, which is
stated with the value.

## 5. Running it

From the queue's checkout, about 1.5 GPU h (estimate from arm L's 42.8 ns/day):

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> \
        --title "R0 EMC thermostat test: Langevin, 2.5 ns" -- bash <path of this study>/run.sh

Output: `~/ucmd-runs/2026-12-30_r0-emc-thermostat-test/emc_200_langevin/`. Exit 3 means the time limit: submit the same again.
Tests: `python -m pytest` in this folder. Smoke test on the CPU: `SMOKE=1` (done 2026-12-30, 800 steps with one continuation).

## 6. Result (job `j20261230-094931-6123`, 2.5 ns, the last 2 ns used)

| | Langevin | arm L (dual Nosé–Hoover) |
|---|---|---|
| centres / K | 298.37 ± 0.18 | 303.29 ± 0.27 |
| rotation / K | 298.49 ± 0.18 | 302.78 ± 0.47 |
| internal / K | **304.21 ± 0.05** | 296.69 ± 0.13 |
| potential energy / kJ/mol per molecule | −129.82 ± 0.03 | −130.83 ± 0.02 |

**By §4 the reading is "confirmed". It must not be used as such: the test was too weak.**

- **Arm L's conserved energy rises by 3.02 kJ/mol per ps** (whole box, the same in five blocks from 1 to 20 ns; from its `thermo.tsv`).
  It should be constant. If this is real heat, it could warm the centres by itself. The arm L check of 2026-12-29 did not look at it.
- **Langevin friction would hide such a source.** At 5 ps⁻¹, 3 kJ/mol/ps put entirely into the 600 degrees of freedom of the centres
  raises them by only 0.12 K. So "centres at the target" fits both explanations: heat pile-up in the thermostat scheme, and a heat
  source in the integration or the forces.

**The internal motion, 6 K too warm, is an error of this test's integrator, not of the model.** OpenMM's `DrudeLangevinIntegrator`
makes a vibration of angular frequency ω too warm by 1/(1 − (ωΔt/2)²): 8.8 % at 3000 cm⁻¹ and 1 fs (`step_response.py`;
`LangevinMiddleIntegrator` does not). With R0's own EMC frequencies (`modes.py`) that gives 305.3 K if every mode keeps its own
temperature and 300.5 K if they exchange heat fast. The measured 304.2 K lies between. The time step does **not** explain arm L: with the
Nosé–Hoover integrator it would make the centres 2 K too cold, not 5 K too warm.

**Heat of vaporization (§4, second use):** internal motion is not within 1 K, so −129.82 kJ/mol is **provisional**. The stiff modes carry
about 1.0 kJ/mol per molecule too much potential energy. A gas run with the same integrator and step should cancel most of it.

## 7. Next: where the 3 kJ/mol/ps come from (`drift.py`, `drift.sh`; readings fixed before the run)

Four runs of 200 ps from arm L's last frame, HIP double, about 30 min together; slope after 20 ps, five blocks.

| case | changed against arm L |
|---|---|
| `nh_1fs` | nothing; must give 3.0 ± 0.5, otherwise the test is not valid |
| `nve_1fs` | no thermostat |
| `nh_05fs` | half the time step |
| `nh_1fs_weak_drude` | Drude thermostat ten times weaker (0.5 ps) |

- **`nve_1fs` above 1.5:** the forces or the plain time step make heat. Look at the bridge's forces first.
- **`nve_1fs` within ±0.5, `nh_05fs` below 1.0:** an error of the thermostat integration that shrinks with the step. Then arm L is repeated
  at 0.5 fs, and only if its centres are still too warm is a thermostat for the molecular centres worth a design note.
- **`nve_1fs` within ±0.5, `nh_05fs` above 2.0:** the thermostat's work or its bookkeeping, not the step. `nh_1fs_weak_drude` shows whether
  the Drude bath carries it.
- **Anything else:** undecided; stated as such.

Without a thermostat the Drude motion warms up during `nve_1fs`; its temperature is reported. A short CPU test (5 ps) could not
resolve the slope: the energy scatters by about 30 kJ/mol. Smoke test: `SMOKE=1 bash drift.sh` (done, exit 0).

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> \
        --title "R0 EMC energy drift, 4 x 200 ps" -- bash <path of this study>/drift.sh

## 8. Result of the drift runs (job `j20261230-212505-1fcb`)

| case | slope after 20 ps / kJ/mol/ps | five blocks |
|---|---|---|
| `nh_1fs` | **3.01** (arm L: 3.02, so the test is valid) | 2.9, 3.2, 3.3, 3.0, 3.3 |
| `nve_1fs` | 3.66, not steady | 5.7, 4.6, 3.6, 2.7, 1.3 |
| `nh_05fs` | **0.71** (mean of the blocks 0.54 ± 0.05) | 0.4, 0.5, 0.6, 0.5, 0.7 |
| `nh_1fs_weak_drude` | 3.43 | 3.3, 3.5, 3.4, 3.5, 3.5 |

- **By the letter of §7,** `nve_1fs` above 1.5 means: the forces or the plain time step make heat.
- **The forces are not the cause.** Halving the step cuts the drift by a factor of 4 to 5, close to the 4 of an error that goes with Δt².
  An error in the forces would not shrink with the step.
- **`nve_1fs` was a badly chosen case (seen after the run).** It starts with Drude motion at 1 K, which then takes heat from the atoms and
  reaches about 200 K. From 5 ps on the slope is 0.20 to 0.24 of the Drude motion's gain in kinetic energy, and falls with it. So it
  follows the heat flow into the Drude motion and is no evidence of a heat source in equilibrium.
- **Why the Drude motion is sensitive:** R0's core–Drude springs vibrate at about 5,500 cm⁻¹, a period of 6 fs. At 1 fs (ωΔt/2)² is 0.27,
  against 0.08 for a C–H stretch.
- **A large heat flow exists besides the drift:** at the start of `nve_1fs` the Drude motion takes up about 27 kJ/mol/ps of kinetic energy, so
  about 55 in all if its potential energy grows alike. With thermostats the cold Drude bath removes such a flow all the time and the
  atoms' thermostat replaces it. That is the pile-up explanation of §1.

**Still open:** whether arm L's 5 K come from the time step or from this heat flow, and whether the drift is real heat or an error in the
bookkeeping. Arm L's settings at 0.5 fs decide the first: at 1 fs the drift is 4 to 5 times larger, so centres near the target mean the
step, and centres still about 5 K too warm mean the heat flow. 5 ns cost about 5 GPU h (measured: 24 ns/day): §9.

## 9. Arm L's EMC run at 0.5 fs (`half_step.sh`; approved by the author on 2026-12-30; readings fixed before the run)

- **Same as arm L:** the bridge program itself (`eb50e42`), HIP double, start, seed, both thermostats and their relaxation times, the check
  against the engine's reference. `half_step_toml.py` writes the `run.toml` from arm L's and stops if a line is not as expected.
- **Changed:** time step 0.5 fs; 5 ns, of which the first 0.5 ns are left out (arm L's centres were at 303 K after 0.1 ns). Intervals
  in steps are doubled, so they keep their length in time; a trajectory frame every 1 ps instead of 4 ps.
- **Expected:** arm L's centres are 5.1 K too warm. If the step causes this like the drift, about 1.2 K remain. If the heat flow into the
  cold Drude bath causes it, about 5 K remain. The error should be near 0.5 K (from arm L's scatter).

| centres minus 298.15 K | reading | then |
|---|---|---|
| −2.2 to +2.2 K | the time step | R0 and R1 liquids run at 0.5 fs or less; no new thermostat; EMC's D is run again |
| +4.0 K or more | the heat flow | design note for a thermostat with a group for the molecular centres (spec change, the author's) |
| between | undecided, or both | extend once, to 10 ns |
| below −2.2 K | not foreseen | look at the run |

Before the reading is used, the drift must be between 0.3 and 1.0 kJ/mol/ps, as in `nh_05fs`. Smoke test: `SMOKE=1` (done: 40 steps
and a continuation on OpenMM's Reference platform, energy within 6·10⁻¹⁰ of the engine's).

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> \
        --title "R0 EMC at 0.5 fs, 5 ns (about 5 h)" -- bash <path of this study>/half_step.sh

## 10. Result at 0.5 fs (job `j20261230-230333-7b6e`, 5 ns, the last 4.5 ns used)

| | 0.5 fs | arm L, 1 fs |
|---|---|---|
| centres / K | **304.10 ± 0.56** | 303.29 ± 0.27 |
| rotation / K | 304.03 ± 0.33 | 302.78 ± 0.47 |
| internal / K | 296.54 ± 0.10 | 296.69 ± 0.13 |
| drift / kJ/mol/ps | 0.72 | 3.02 |
| potential energy / kJ/mol per molecule | −130.84 ± 0.01 | −130.83 ± 0.02 |

- **Reading (§9): the heat flow.** The centres are 5.9 ± 0.6 K too warm, above the limit of 4.0 K. The drift lies in the required range.
- **Steady:** five sections of 0.9 ns give 305.4, 304.4, 301.7, 304.8 and 304.2 K.
- **The drift does not make the offset:** it falls to a quarter and the offset stays. So the time step stays at 1 fs for this question.
- **What this shows and what not:** the time step and, through §8, the forces are excluded. The heat flow itself was not measured in these runs;
  it is the remaining explanation, and Son et al. 2019 describe the same pattern.
- **§6 is settled with it:** the Langevin run was too weak a test, but its reading was right.
- **Next:** [drude-thermostat.md](../../docs/design/drude-thermostat.md), for the author's approval.
