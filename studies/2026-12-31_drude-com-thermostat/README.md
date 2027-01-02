# 2026-12-31 — Prototype: a thermostat group for the molecule centres in Drude runs

**Status: run on 2026-12-31, passed (§6).** Option A of
[drude-thermostat.md](../../docs/design/drude-thermostat.md), prototype first, approved by the author on 2026-12-31.
Prepared by Claude Opus 5.6 (`claude-opus-5-6`). No change to `spec/` or to the bridge.

## 1. Question

R0's neat EMC runs with molecule centres 5 to 6 K too warm, because the atoms' thermostat sees only the mean temperature
([study](../2026-12-30_r0-emc-thermostat-test/README.md) §10). Does a separate thermostat for the molecule centres, as in
[Son et al. 2019](https://doi.org/10.1021/acs.jpclett.9b02983) and in OPLS&Pol, put them at the target?

## 2. Method (`groups.py`, `liquid.py`)

- **Same as arm L:** package, start, seed, the bridge's own OpenMM system (`eb50e42`), 1 fs, HIP double, Drude motion at 1 K with 0.05 ps, and the
  start check against the engine with its limits (10⁻⁶, 10⁻⁵).
- **Changed:** OpenMM's thermostat on the atoms is switched off (relaxation time 10⁶ ps). Instead, every 10 steps, one Nosé–Hoover chain acts on the
  molecule centres (597 degrees of freedom) and one on the motion inside the molecules (8400). Both: 298.15 K, 0.2 ps, length 3, as arm L's.
- **How:** the velocities are read, scaled and written back between steps. The core–Drude relative velocity is not touched.
- **Conserved energy:** potential and kinetic energy, OpenMM's chains and our two.

## 3. Checks before the run

- **Unit tests** (`test_groups.py`): the kinetic energy splits exactly; each chain scales its own motion only; momentum stays zero; the state survives
  a restart. The chain conserves energy, with an error that goes with Δt², and gives canonical fluctuations. Eight runs of 150 ps on harmonic
  oscillators: mean 299.1 ± 0.6 K for 300 K, fluctuation 52.6 K for a canonical 53.0 K.
- **Box without Drude particles** (`plain_box.py`, 216 bent molecules, 400 ps, second half used, target 298.15 K):

| seed | centres / K | rotation / K | internal / K | drift / K/ns |
|---|---|---|---|---|
| 1 | 297.7 ± 0.4 | 296.7 ± 1.1 | 300.0 ± 1.0 | +10.7 |
| 2 | 298.2 ± 0.3 | 298.4 ± 1.3 | 297.1 ± 1.4 | +5.4 |
| 3 | 298.4 ± 0.4 | 299.4 ± 1.1 | 298.4 ± 1.3 | +3.2 |

  The first 20 ps are not usable: the start is a minimum, and rotation and vibration exchange heat slowly there. The small drift was not
  traced; arm L's is about 80 K/ns in the same unit.
- **Smoke test of the EMC run** on OpenMM's CPU platform, with continuation (`SMOKE=1`): the energy and forces of the start agree as before.

## 4. Test and limits (from the design note, fixed before the run)

5 ns of neat EMC, the first 0.5 ns left out, ten blocks.

- **Passed:** centres within 1 K or 2 SE of 298.15 K, and the drift not larger than arm L's 3.0 kJ/mol/ps. For the drift, 3.5 is the
  limit in `reading.py`, because arm L's own 0.2 ns blocks scatter from 2.9 to 3.3.
- **Failed:** anything else. If the centres miss by less than 3 SE, the run is extended once, to 10 ns.
- **Reported, no limit:** rotation and internal motion. The design note expects that they can still differ, because they share a group.
- **Also stored:** the positions of the molecule centres every 1 ps, for a first look at D against arm L's 9.86 ± 0.33 · 10⁻¹⁰ m²/s.
  No limit: 5 ns are short for D.

## 5. Running it

From the queue's checkout, about 3 GPU h (estimate: arm L's speed and some transfer of velocities):

    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> \
        --title "R0 EMC, thermostat group for the centres, 5 ns" -- bash <path of this study>/run.sh

Output: `~/ucmd-runs/2026-12-31_drude-com-thermostat/emc_200/`. Exit 3 means the time limit: submit the same again. The scripts use `motion.py`
of the study of 2026-12-30.

## 6. Result (job `j20261231-100810-45e6`, 5 ns, the last 4.5 ns used): passed

| | prototype | arm L (old thermostat) | target |
|---|---|---|---|
| centres / K | **298.49 ± 0.08** | 303.29 ± 0.27 | 298.15 |
| rotation / K | 299.53 ± 0.16 | 302.78 ± 0.47 | |
| internal / K | 297.79 ± 0.05 | 296.69 ± 0.13 | |
| Drude motion / K | 1.09 | 1.09 | 1.0 |
| drift / kJ/mol/ps | 2.93 | 3.02 | ≤ 3.5 (§4) |
| potential energy / kJ/mol per molecule | −130.89 ± 0.01 | −130.83 ± 0.02 | |

- **Passed:** the centres are 0.34 K above the target, inside 1 K, and the drift is inside its limit. The 0.34 K are more than 2 SE, so small but real.
- **Rotation** is still 1.4 K too warm, as the design note expected for a group shared with the vibrations, but much less than before (4.6 K).
- **Speed:** 41 ns/day, against arm L's 43.
- **D of EMC** (one box of 3.23 nm, no size correction, lags 20 to 100 ps; the same script for all runs): 0.956 · 10⁻⁹ m²/s, against 0.991 for arm L and
  1.005 for the 0.5 fs run. The old thermostat made D about 4 % too high here. The design note estimated 10 to 12 %, so that estimate was too large.
