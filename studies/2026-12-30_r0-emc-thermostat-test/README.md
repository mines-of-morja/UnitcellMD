# 2026-12-30 — Does the dual Nosé–Hoover thermostat make R0's EMC molecules too warm?

**Status: written and tested before the run; run in the queue (§5).** Step 1 of decision D2 in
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

## 3. Analysis (`motion.py`, `read_test.py`)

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

## 6. Result

Not run yet.
