# I2 stage A: how neat EMC reacts to each of 14 force-field parameters

- **Label:** exploration (one run per ε value, engine not a tagged release).
- **State:** prepared 2026-12-27, **run 2026-12-30** ([result](#result)). Method, checks and readings were written before any result.
- **Question:** M1's EMC is too cohesive. Which single parameter could be the cause, and which cannot?
- **Design:** [ucmd-inverse, docs/design-i2.md at commit 1feb658](https://github.com/mines-of-morja/ucmd-inverse/blob/1feb658c82ba6f9572b2ab5111234c96b7c45528/docs/design-i2.md).
  Stage A was approved by the author on 2026-12-27, in the session that wrote it: "continue, agreed", in answer to the question
  whether stage A is approved. Its rules R8 and R9 read the result, in `ucmd-inverse`.
- **Diagnosis only.** No parameter is chosen from this (ADR 0027). Prepared by Claude Opus 5.6 (`claude-opus-5-6`).

## Input

| | runs | state |
|---|---|---|
| liquid | `2026-12-07_sc7-step1a`: `emc_e100`, `emc_e085`, `emc_e070` (every EMC ε × 1.00, 0.85, 0.70) | exist on the compute workstation; 2 ns, a frame every 10 ps |
| gas | `study.toml` here: SC-7's nine gas runs again, now with a frame every 10 ps | run 2026-12-30, CPU |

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

Run on 2026-12-30 as two CPU queue jobs; written by Claude, for the author to check. File: `result/gradient.json`. All checks above
passed: the recomputed energies match to 0.04 % of the standard deviation of U or better (limit 2 %).

**The method works, and no single parameter is named as the cause.** Seven of 14 are ruled out as the *only* cause, seven are not
resolved, none reads "possible".

**R8: "agrees".** Slopes for all ε together:

| ε × | ∂ln ρ/∂ln ε here | SC-7's map | apart, SE | ∂ln ΔH_vap/∂ln ε here | SC-7's map | apart, SE |
|---|---|---|---|---|---|---|
| 1.00 | 0.234 ± 0.029 | 0.219 ± 0.006 | +0.5 | 1.064 ± 0.067 | 1.061 ± 0.016 | +0.0 |
| 0.85 | 0.225 ± 0.034 | 0.272 ± 0.002 | −1.4 | 1.098 ± 0.099 | 1.043 ± 0.007 | +0.6 |
| 0.70 | 0.420 ± 0.066 | 0.334 ± 0.004 | +1.3 | 1.195 ± 0.101 | 1.023 ± 0.024 | +1.7 |

The largest error is 16 % (limit 25 %), the largest difference 1.7 combined SE (limit 3.36; the earlier limit of 2.64 would read the
same).

**R9, single causes.** The question is narrow: can *one* parameter, changed alone, move ln ρ and ln ΔH_vap in the proportion that neat
EMC needs (−0.031 and −0.299)? "Ruled out as the only cause" needs a miss of more than 2.91 SE at **both** ε × 1.00 and × 0.85.

| parameter | miss in SE at ε × 1.00 / × 0.85 | reading |
|---|---|---|
| ε, carbonyl C | −3.6 / −5.0 | ruled out as the only cause |
| ε, carbonyl O | +0.4 / −0.3 | not resolved |
| ε, ester O | −4.8 / −5.0 | ruled out as the only cause |
| ε, alkyl C | −4.4 / −3.7 | ruled out as the only cause |
| ε, H | −1.1 / −0.7 | not resolved |
| σ, carbonyl C | +1.7 / +2.1 | not resolved |
| σ, carbonyl O | +3.7 / +3.6 | ruled out as the only cause |
| σ, ester O | +1.2 / +0.7 | not resolved |
| σ, alkyl C | +3.8 / +4.8 | ruled out as the only cause |
| σ, H | +4.1 / +4.8 | ruled out as the only cause |
| overall charge factor | −4.0 / −3.5 | ruled out as the only cause |
| charge from O to C in C=O | −2.4 / −1.3 | not resolved |
| charge from ester O to carbonyl C | +0.7 / +1.7 | not resolved |
| charge from alkyl C to its H | −3.0 / −1.4 | not resolved |

**What this does not say**

- **"Ruled out as the only cause" does not mean "right".** Each of the seven may be wrong together with others. Combinations are
  not tested, and neither are torsions, many-body effects or the form of the potential.
- **"Not resolved" does not mean "possible".** With the errors of these seven, the test would also have passed a proportion known to
  be wrong, at one or both points. So the small miss of ε(carbonyl O) is no evidence for it.
- **Lennard-Jones or charges stays open:** both kinds are in both groups.

**How far to trust it**

- **The 14 readings are not independent.** All slopes at one ε come from the same 150 liquid frames.
- **R9's limit assumes normal errors, but these come from 10 blocks.** Chance exceeds 2.91 SE more often than the intended 5 %. With
  Student's t (9 degrees of freedom) the limit for one point and 14 parameters would be 3.91 SE; only ε(ester O) and σ(H) exceed that
  at both points. The rule stands as fixed.
- **R8 tests the formula, not the runs:** SC-7's map comes from the same liquid runs. The parabola through three points has no check
  on its own shape.
- **The slopes are local and the needed change is large.** It also contains the measured ΔH_vap, with ±1 kJ/mol.
- **One liquid run per ε.**
- **No parameter is chosen from this** (ADR 0027).

**Provenance.** `gradient.json` names umbrella commit `5154fe1`, the hash of `gradient.py` (the file at that commit) and the SHA-256 of
every input. On 2026-12-31 the trajectories and thermo tables still had these hashes. The nine gas runs repeat SC-7's `thermo.tsv` byte
for byte (engine build `d4aefdc`, as in SC-7). The file records the version of ucmd-analysis (0.0.0) but not its commit. The readings were computed by `ucmd-inverse gradient` from `gradient.json` at commit `1a1f88b`.
