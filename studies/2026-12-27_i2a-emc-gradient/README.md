# I2 stage A: how neat EMC reacts to each of 14 force-field parameters

- **Label:** exploration (one run per ε value, engine not a tagged release).
- **State:** prepared 2026-12-27, **not run**. Method, checks and readings were written before any result.
- **Question:** M1's EMC is too cohesive. Which single parameter could be the cause, and which cannot?
- **Design:** [ucmd-inverse, docs/design-i2.md at commit 1feb658](https://github.com/mines-of-morja/ucmd-inverse/blob/1feb658c82ba6f9572b2ab5111234c96b7c45528/docs/design-i2.md).
  Stage A was approved by the author on 2026-12-27, in the session that wrote it: "continue, agreed", in answer to the question
  whether stage A is approved. Its rules R8 and R9 read the result, in `ucmd-inverse`.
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

R8 and R9 of the design at the commit above, evaluated by `ucmd-inverse gradient`. The limits, so that they stand here too:

- **R8, does the method work?** The slopes for all ε together against SC-7's explicit runs, six comparisons.
  - An error above **25 %** of any of the six slopes: "too noisy".
  - Otherwise, any difference above **3.36 combined SE**: "disagrees".
  - In both cases no single parameter is read.
- **R9, single causes.** A parameter that misses the needed proportion of Δln ρ and Δln ΔH_vap by more than **2.91 SE** at both
  ε × 1.00 and × 0.85 is "ruled out as the only cause".

**How far this can be trusted, known before the run:**

- **R8 may disagree by chance, in about 5 % of cases.** The errors come from 10 blocks (Student's t, about 9 degrees of freedom).
  The limit was 2.64 SE at first, which gives about 15 %; the author raised it to 3.36 SE before any result existed (design §6,
  question 4). A real disagreement between the two limits now passes.
- **It may read "too noisy".** 150 independent frames give a slope to 12 % at best. If V and ∂U/∂θ stay correlated in time, it gets
  worse. For a correlation of 0.65 between the two, one density slope exceeds the 25 % limit in 3 % of cases at 10 ps correlation
  time, 20 % at 20 ps and 56 % at 40 ps.

## Running it

On the compute workstation, from the workspace root, with this study on its `main` and the rules, with R8's limit of 3.36 SE, on
the `main` of `ucmd-inverse`:

    tools/study/runs_on_ext4.sh studies/2026-12-27_i2a-emc-gradient    # run data go to the Linux disk (studies/README.md)
    bash studies/2026-12-27_i2a-emc-gradient/run.sh liquids            # seconds: are SC-7's liquid files still readable?

    gas=$(python3 tools/queue/ucmd_queue.py submit study 2026-12-27_i2a-emc-gradient --needs cpu --as SESSION \
        --title "I2 stage A: EMC gas with frames (about 46 min)")
    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as SESSION --after "${gas%% *}" \
        --title "I2 stage A: slopes of 14 parameters (about 40 min)" -- \
        bash studies/2026-12-27_i2a-emc-gradient/run.sh

If the second command does not end with "the liquid runs are readable", stop there: the gas runs would be for nothing.

- **Needs:** `ucmd-analysis/.venv`, `tools/oracle/.venv`, and SC-7's packages and liquid runs. `run.sh` first reads every input to
  its last byte and names what is missing.
- **Cost:** the gas took 46 min in SC-7. The energies take 4.4 s per liquid frame (7680 atoms, 4 threads, another and busy
  computer), so about 33 min for 450 frames, and 0.6 GB of memory.
- **Threads:** 4, or `OPENMM_CPU_THREADS`.
- **Output:** `result/gradient.json`, never over an existing one, with commit, versions and the SHA-256 of every input.
  Intermediate files go to `~/ucmd-runs`.

**Afterwards:** commit `result/gradient.json`. The study folder is then a link, and git does not add files behind a link: copy the
file into another checkout or worktree. Then renew the snapshot in `ucmd-inverse` and run `ucmd-inverse all`.

## Tests

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-27_i2a-emc-gradient

- **Energy and all 14 derivatives** against `tools/oracle` with changed parameters, in a periodic box and for one molecule.
- **Slopes** against exact reweighting of the same frames; **errors** against the scatter over 300 made-up repeats.
- **`run.sh`** through a link to another disk, as `runs_on_ext4.sh` leaves it.
- **The whole chain** on made-up runs. This part needs h5py and `ucmd_analysis` in the same venv and is skipped otherwise.

## Result

Not run yet.
