# Does the old thermostat order explain the 280.6 K? One run on the engine from before the fix (2026-12-28)

- **Label:** exploration, one run, reported only. No gate and no other study waits for it.
- **State:** the run is prepared and **not run**. A trial in a small box (2026-12-28) supports the explanation: see "Trial".
  The reading below was written before the trial.
- **Approved by the author on 2026-12-28:** a separate run with the old engine (about 30 CPU minutes) through the
  workstation's queue, to check whether the defect explains the 280.6 K. Prepared by Claude Opus 5.6 (`claude-opus-5-6`).

## Question

The cancelled NaCl run (`2026-11-27_a17-nacl-jc-spce`: 3 mol/kg in rigid SPC/E, Nosé–Hoover, 2 fs) showed 280.6 K instead of
298.15 K, so it was 17.55 K too cold. Until ucmd-engine#28 the thermostat counted velocities along the constraints that
RATTLE then removed ([E2.5 §7](../../docs/design/E2.5.md)). That predicts an on-step temperature of

    T_on = T₀ − T_c/2,   T_c = (Δt²/4) ⟨Σ |F_c|²/m⟩ / (N_dof k),   F_c the constraint forces.

The size was never measured in rigid water. The target-2 study (`2026-12-27_a17-nacl-jc-spce-baoab`) runs this arm only on
the fixed engine and keeps one build per study (its §4.3 and §8). Hence this study.

## The run

- **Engine:** ucmd-engine `6d00bc2`, `main` directly before the merge of #28 (`b2611e2`). In code the two differ only by that
  fix. `old_engine.py` refuses any other build.
- **Everything else is the target-2 study's `step0_nhc`:** 2000 water and 108 NaCl, start from the last frame of its GPU pilot,
  20 ps on the CPU engine, Nosé–Hoover chain with τ = 0.1 ps, 2 fs, no barostat, frames every 0.1 ps. The inputs are generated
  by that study's `control.py`; a test compares them.
- So `step0_nhc` is the same run with the fix, and the pair shows its effect.

## Reading (fixed before the run)

First 2 ps left out, errors from 10 blocks, T_c from the same frames (`rigid.py` of the target-2 study).

1. **Does the order explain this run?** Yes if T_on − (T₀ − T_c/2) lies within the largest of 0.5 K, 2 SE and 10 % of T_c/2.
   This is the target-2 README's own rule for the old order (§4.3).
2. **Is the deficit as large as the cancelled run's?** Yes if T₀ − T_on differs from 17.55 K by no more than the largest of
   0.5 K, 2 SE and 10 % (1.8 K). The allowance is a choice, made here. It covers what differs: twice the water, constant
   pressure, τ = 1 ps, the GPU engine.

| 1 | 2 | conclusion |
|---|---|---|
| yes | yes | the old order explains the 280.6 K within the allowance |
| yes | no | the defect is real in rigid water but does not explain all of the 17.55 K; the rest stays open |
| no | – | the deficit has another or an additional cause; report, change nothing |

The ± 2.5 K given for the cancelled run is taken as the scatter of single rows, not as an error of the mean: 25 293 degrees
of freedom at 280.6 K scatter by 2.5 K.

## Trial: a small box (2026-12-28)

A test of the scripts, and the first measurement of the effect in rigid water. 500 water and 27 NaCl (3 mol/kg) in a fixed
2.505 nm box, on the author's other computer (CPU). Minimized, 6 ps of Langevin, then 6 ps of the run above with each engine from
the same start and the same input. 2 ps left out, so 4 ps count.

| | `6d00bc2` (old order) | `b2611e2` (fixed) |
|---|---|---|
| T_on (T₀ = 298.15 K) | 282.2 ± 1.4 K | 299.0 ± 1.2 K |
| T_com, molecule centres | 282.8 ± 2.2 K | 301.5 ± 2.1 K |
| T₀ − T_on | 15.9 ± 1.4 K | −0.9 ± 1.2 K |

- **T_c/2 from the old engine's frames: 17.53 ± 0.04 K.** The cancelled run was 17.55 K too cold.
- **Both readings are "yes":** T_on − (T₀ − T_c/2) = 1.6 ± 1.4 K (allowance 2.8 K); 17.55 K − 15.9 K = 1.6 K (allowance 2.8 K).
  Without only the first 1 ps, the answers are the same.
- **So the old order very probably explains the 280.6 K.** The molecule centres are as cold as the display: the system was
  cold, not only its thermometer.
- **Limits:** a quarter of the run's water and 4 ps. The errors come from blocks of 0.4 ps and may be too small. The run above
  has about four times the degrees of freedom and 18 ps, and remains the check.

Recipe, script and numbers: `trial/` (`trial.py`, `result.json`). The run used a scratch version of `trial.py`; its input
files are identical to those the committed script writes.

## Running it

On the compute workstation, from the UnitcellMD root, after `step0_nhc` of the target-2 study is done (it makes the start
package, and it is the other half of the comparison):

    python3 studies/2026-12-28_nhc-order-rigid-water/old_engine.py build      # its own clone in ~/.cache; ucmd-engine/ is not touched
    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> --after <id of step0_nhc> \
        --title "Nose-Hoover on the engine before ucmd-engine#28 (about 30 min)" \
        -- python3 studies/2026-12-28_nhc-order-rigid-water/old_engine.py run

The id of `step0_nhc` is in the target-2 study's `jobs.json`. Result: `result/result.json`. About 50 MB of run data.

Tests: `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-28_nhc-order-rigid-water`.
