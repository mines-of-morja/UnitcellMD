# I2 stage A: how neat EMC reacts to each of 14 force-field parameters

- **Label:** exploration (one run per ε value, engine not a tagged release).
- **State:** prepared 2026-12-27, **not run**. Method, checks and readings were written before any result.
- **Question:** M1's EMC is too cohesive. Which single parameter could be the cause, and which cannot?
- **Design:** [ucmd-inverse, docs/design-i2.md](https://github.com/mines-of-morja/ucmd-inverse/blob/claude/i2-design/docs/design-i2.md),
  stage A approved by the author on 2026-12-27 ("continue, agreed"). Its rules R8 and R9 read the result, in `ucmd-inverse`.
- **Diagnosis only.** No parameter is chosen from this (ADR 0027). Prepared by Claude Opus 5.6 (`claude-opus-5-6`).

## Input

| | runs | state |
|---|---|---|
| liquid | `2026-12-07_sc7-step1a`: `emc_e100`, `emc_e085`, `emc_e070` (every EMC ε × 1.00, 0.85, 0.70) | exist on the compute workstation; 2 ns, a frame every 10 ps |
| gas | `study.toml` here: SC-7's nine gas runs again, now with a frame every 10 ps | **to run**, CPU |

The gas runs use SC-7's packages, protocol, study seed and run names, so they also get SC-7's seeds (checked with
`ucmd_study.py plan`). With the same engine build they should repeat the same trajectories.

## Method, fixed

1. **Parameters:** ln ε and ln σ of carbonyl C, carbonyl O, ester O, alkyl C and H; the overall charge factor; charge moved from
   O to C in C=O, from the ester O to the carbonyl C, and from alkyl C to its H.
2. **∂U/∂θ of every stored frame** (`gradient.py energies`).
   - LJ: with geometric mixing, the sums of r⁻¹² and r⁻⁶ per pair of atom classes give all ten derivatives exactly. The 1–4 pairs
     and the tail correction are included, because they depend on ε and σ too.
   - Charges: the Coulomb energy is quadratic in them, so differences of PME energies are exact for any step.
3. **Slopes** (`gradient.py slopes`), window 0.5 ns to the end as in SC-7:

       ∂ln ρ/∂θ   = β cov(V, ∂U/∂θ) / ⟨V⟩
       ∂ΔH_vap/∂θ = [⟨∂U/∂θ⟩ − β cov(U, ∂U/∂θ)]_gas − (1/N) [the same]_liquid

   U and V are the run's own `thermo.tsv` rows. ΔH_vap in the logarithm is SC-7's.
4. **Errors:** leave out one block at a time; 10 blocks for the liquid, 5 per seed for the gas. The covariance of the two slopes
   is stored as well, because R9 needs it.

## Checks: if one fails, no result is written

| check | tolerance |
|---|---|
| frames after the skip | exactly 150 (liquid) and 950 (gas) |
| recomputed energy against the run's own, first and last frame of all 12 runs | 2 % of the standard deviation of U in that run |
| all atoms of a class have one ε and one σ; geometric mixing; no pair overrides | exact |

**Why 2 % of the standard deviation:** a covariance feels errors only relative to the fluctuations. A wrong frame or a missing term
is off by about one standard deviation or more.

## Readings

R8 and R9 of the design, evaluated by `ucmd-inverse gradient`:

- **R8:** do the slopes for all ε together agree with SC-7's explicit runs? If not, or if they are too noisy, no single parameter is
  read.
- **R9:** which single parameters cannot move ρ and ΔH_vap in the needed proportion?

**It may read "too noisy".** 150 frames give a slope to 12 % at best. R9 can then just rule out the known failure, all ε together.

## Running it

On the compute workstation, from the workspace root, with this study on its `main`:

    gas=$(python3 tools/queue/ucmd_queue.py submit study 2026-12-27_i2a-emc-gradient --needs cpu --as SESSION \
        --title "I2 stage A: EMC gas with frames (about 46 min)")
    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as SESSION --after "${gas%% *}" \
        --title "I2 stage A: slopes of 14 parameters (about 40 min)" -- \
        bash studies/2026-12-27_i2a-emc-gradient/run.sh

- **Needs:** `ucmd-analysis/.venv`, `tools/oracle/.venv`, and SC-7's packages and liquid runs. `run.sh` first reads every input to
  its last byte and names what is missing.
- **Cost:** the gas took 46 min in SC-7. The energies take 4.4 s per liquid frame (7680 atoms, 4 threads, another and busy
  computer), so about 33 min for 450 frames, and 0.6 GB of memory.
- **Output:** `result/gradient.json`, never over an existing one. Intermediate files go to `~/ucmd-runs`.

**Afterwards:** commit `result/gradient.json`, then renew the snapshot in `ucmd-inverse` and run `ucmd-inverse all`.

## Tests

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-27_i2a-emc-gradient

- **Energy and all 14 derivatives** against `tools/oracle` with changed parameters, in a periodic box and for one molecule.
- **Slopes** against exact reweighting of the same frames; **errors** against the scatter over 300 made-up repeats.
- **The whole chain** on made-up runs. This part needs h5py and `ucmd_analysis` in the same venv and is skipped otherwise.

## Result

Not run yet.
