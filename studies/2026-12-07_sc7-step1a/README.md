# SC-7 step 1a — the ε map of the EMC refit

- **Design:** [docs/design/SC-7-emc-refit.md](../../docs/design/SC-7-emc-refit.md), approved by the author on
  2026-11-28 ("for SC-7 I take the recommendations"). This is step 1a of §6 item 1, in the order of §7.
- **Why now:** trial T4 decided on 2026-12-07 that the solvent is too viscous (V-1: η ×2.8 for pure EMC, ×4.2 for
  1 M). The next step is M2, which is SC-7. The design queued its GPU work behind the V tasks, and those are done.
  The author asked on 2026-12-07 to keep the GPU working on the project's scope.
- **The conditions of Q1 hold before this run:**
  - the Clausius–Clapeyron script is committed (`tools/thermo/goldberg_dh.py`, with tests);
  - Goldberg 2026 is read: its ledger entries `goldberg2026_table3_emc_vapour_pressure` and
    `goldberg2026_table4_antoine_emc` have `checked_vor: true`;
  - its Antoine fit gives 40.35 kJ/mol, inside the target band of 40.5 ± 1.0, so the target is unchanged.

  The density target is the ledger entry `oh2018_table1_emc_density_nd` (1.00688 g/cm³, `checked_vor: true`).

## Question

How do ρ and ΔH_vap of LigParGen EMC move when every EMC Lennard-Jones ε is multiplied by s_ε ∈ {1.00, 0.85, 0.70}, at
s_σ = 1.00? The answer places step 1b's single σ point (s_σ = 0.98 at the s_ε where ΔH_vap meets the target) and gives
the ε column of the Jacobian for the solve. **The factors are map points, not parameters.** Nothing here chooses a
force-field value. That is the solve (design §4 item 3), after step 1b, with the three-seed confirmation (§4 item 4).

## Protocol

| | liquid (`2026-12-07_sc7-step1a`, GPU) | gas (`2026-12-07_sc7-step1a-gas`, CPU) |
|---|---|---|
| system | SC-1's minimized 500-EMC box (`2026-11-25_timestep-emc-1fs`, `emc_500_s1`), EMC.* ε × s_ε | the first molecule of the same scaled package, centred, not periodic |
| dynamics | ADR 0020 statics: Langevin BAOAB, γ = 1 ps⁻¹, MC barostat at 1.01325 bar, 1 fs | Langevin BAOAB, γ = 1 ps⁻¹, 1 fs |
| length, window | 2 ns, 0.5–2 ns analysed (design §4, SC-1's length) | 10 ns, 0.5–10 ns, three seeds per s_ε |
| interactions | PME 10⁻⁵, cutoff 1.4 nm, LJ tail correction | all pairs, direct Coulomb |
| temperature | 25 °C | 25 °C |

- **What the scaling changes.** The factor goes on the ε of every `EMC.*` atom type, which is the design's option A. The
  1–4 LJ pairs are built from the same types (scale 0.5), so they scale as well. Charges and bonded terms are untouched.
  Liquid and gas packages come from one scaled force field (`make_packages.py`). The package's `provenance.transform`
  records each factor.
- **Corner s_ε = 1.00.** It is rerun here, not taken from SC-1 or step 0. Step 0 mixed a BAOAB gas with a Nosé–Hoover
  liquid and came out about 1.4 kJ/mol low (design, protocol note).
- **Deviation, stated before the runs:** step 0 used γ = 5 ps⁻¹ in the gas phase; here γ = 1 ps⁻¹. That is the statics
  scheme the protocol note asks for "liquid and gas". At fixed Δt, BAOAB's configurational averages do not depend on γ to
  leading order, so only the sampling speed changes.

## Analysis

```sh
ucmd-analysis/.venv/bin/python studies/2026-12-07_sc7-step1a/analyze.py studies/2026-12-07_sc7-step1a/result/step1a.json
ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-07_sc7-step1a/test_analyze.py   # 8 tests
```

- ΔH_vap = ⟨U_gas⟩ − ⟨U_liq⟩/N + RT, as step 0. ρ is the package mass over ⟨V⟩.
- Errors: the liquid from 5 blocks of its window, the gas over its three seeds.
- The script reports s_ε at the ΔH_vap target (linear and quadratic through the three points) and the s_ε at which
  σ × 1.00 would meet the density target. When the two interpolations count as "visibly non-linear" (design §4
  item 3) is fixed below, under "Step 1b placement".

**Cost:** 3 liquids of about 32 min on the GPU, and 9 gas runs on the CPU (they took 46 min in all).

## Step 1b placement (rule fixed 2026-12-07, before any liquid result)

`chain_1b.sh` runs as a queue CPU job after the liquids (job `9bc9`, `--after fc9a`). It runs `analyze.py`, then
`place_1b.py` (5 tests), and then either submits step 1b or stops:

1. **Go:** step 1b is one point at s_σ = 0.98 (design §6 item 1). Its s_ε is where the linear interpolation of
   ΔH_vap(s_ε) through step 1a's points meets 40.5 kJ/mol, rounded to three decimals. Its packages are made by
   `make_packages.py --tag 1b …` into `studies/2026-12-07_sc7-step1b` (liquid, GPU, p3) and `…-gas` (CPU, p3), with the
   same protocol as step 1a.
2. **Stop, outside the map:** ΔH_vap does not reach 40.5 between s_ε 0.70 and 1.00. One more map point comes first
   (design §4 item 3).
3. **Stop, visibly non-linear:** the linear and quadratic crossings differ by more than 0.02 in s_ε. The design's "one
   more map point" comes first.
   - **Why 0.02:** step 0 and the ε × 0.7 estimate of §6 put the slope near 40 kJ/mol per unit of s_ε. So 0.02 in s_ε is
     about 0.8 kJ/mol in ΔH_vap, just inside the ±1.0 kJ/mol tolerance of Q1.
   - A larger disagreement means the straight line cannot place step 1b inside the target band.

A stop submits nothing. The reason is written to `result/place_1b.json`. The placement chooses no parameter: the solve
(design §4 item 3) uses steps 1a and 1b together, and its result goes through the three-seed confirmation (§4 item 4).

## Solve (rule fixed 2026-12-07, before any liquid result)

On a go, `chain_1b.sh` also queues `chain_solve.sh` (CPU, p3, `--after` both step-1b jobs). It runs `solve.py` (5 tests
in `test_solve.py`, plus one of `analyze_point`) and writes `result/solve.json`. It starts no run.

1. **Local linear model** at the base point (s_ε of step 1b, s_σ = 1.00). Its ρ and ΔH_vap and their s_ε derivatives come
   from the step-1a segment that contains step 1b's s_ε. This is the same piecewise-linear interpolation that placed
   step 1b. The s_σ derivatives are the finite difference between step 1b and the base point.
2. **Solve** the 2 × 2 system for both targets: ρ from the ledger and ΔH_vap = 40.5 kJ/mol. The result is rounded to three
   decimals, as step 1b was.
3. **Candidate or next map point:**
   - **Candidate:** the solution lies inside the map, s_ε within 0.70–1.00 and s_σ within 0.98–1.00.
   - **Next map point:** the solution lies outside the map (design §4 item 3). It is not a candidate.
   - **Stop:** the Jacobian is singular.
4. **Uncertainty:** a Monte Carlo over the standard errors of the three points used. The draws are independent normals with
   4000 samples and the fixed seed 20261274. The correlation of ρ and U_liq within one run is ignored.

**The three-seed confirmation** of the candidate (design §4 item 4, liquid and gas) was the author's step. The author
asked for it on 2026-12-08 ("run the EMC refit again"), so it is chained now; rule in "Confirmation" below. Then come the
held-out checks of §7 Q6, in this order: ρ(T), DMC with the same factors, the 3:7 solvent at c → 0, and η against Logan
2018. The linear model cannot see curvature in s_σ (only one s_σ point exists); the confirmation is the test of it.

## Confirmation (rule fixed 2026-12-08, before the solve had a result)

`chain_confirm.sh` runs as a queue CPU job after the solve. It runs `confirm.py make` (tests in `test_confirm.py`):

1. **No candidate** (`solve.json` says outside the map, or a singular Jacobian): nothing is submitted, and the reason is
   written to `result/confirm.json`. The next map point is then a new decision, not automated.
2. **Candidate:** three identical liquids `emc_c_s1..s3` (different names, so the study driver gives each its own seed)
   in `studies/2026-12-08_sc7-confirm` (GPU, p3) and three gas copies `gas_c_s1..s3` in `…-confirm-gas` (CPU, p3), with
   `make_packages.make_point` and the protocol of steps 1a and 1b. Then `confirm.py analyze` as a CPU job after both.
3. **Analysis:** per liquid seed ρ and U_liq/N over 0.5–2 ns; U_gas the mean of the three gas seeds over 0.5–10 ns;
   ΔH_vap per liquid seed. The judged values are the means over the three liquid seeds (standard error over the seeds,
   gas SE in quadrature). Per-seed values are reported, not judged.
4. **Accepted if** |ρ/ρ_target − 1| ≤ 0.3 % **and** |ΔH_vap − 40.5| ≤ 1.0 kJ/mol (design §4 item 4, Q1), on the means.
   Accepted, (s_ε, s_σ) becomes the EMC model of the empirical track (SC-7's M2) and goes to the held-out checks; not
   accepted, it is reported with its numbers and the next step is the author's.

**Cost:** 3 liquids of about 32 min on the GPU (one study job) and 3 gas runs on the CPU.

## Result

**Gas phase (done 2026-12-07, 13:13–13:59Z, 9 runs, exit 0).** Mean ⟨U_gas⟩ over three seeds, 0.5–10 ns, kJ/mol:

| s_ε | 1.00 | 0.85 | 0.70 |
|---|---|---|---|
| ⟨U_gas⟩ | −21.88 ± 0.04 | −23.68 ± 0.04 | −25.51 ± 0.09 |

The corner s_ε = 1.00 at γ = 1 ps⁻¹ agrees with step 0's three γ = 5 ps⁻¹ runs (−21.81, −21.91, −21.81). That supports
the stated deviation: the friction does not move the average.

**Liquids:** job `fc9a`, started about 19:55 CET after T3; at 44 ps/min, the three are done about 21:35 CET on 2026-12-07.

**Step 1a map (`result/step1a.json`), s_σ = 1.00.** Targets ρ 1.00688 g/cm³ (Oh 2018), ΔH_vap 40.5 kJ/mol:

| s_ε | ρ (g/cm³) | ρ vs target | ΔH_vap (kJ/mol) |
|---|---|---|---|
| 1.00 | 1.0389 | +3.2 % | 54.59 |
| 0.85 | 0.9983 | −0.85 % | 46.02 |
| 0.70 | 0.9412 | −6.5 % | 37.65 |

ΔH_vap meets its target at s_ε = 0.751 (linear; quadratic 0.752), and ρ meets its target at s_ε ≈ 0.88. One s_ε cannot
meet both. Hence the go for step 1b at (0.751, 0.98) (`result/place_1b.json`).

**Step 1b (jobs 39e3 liquid, 245d gas) at s_ε 0.751, s_σ 0.98:** ρ 0.9899 ± 0.0006 g/cm³ (−1.7 %), ΔH_vap
39.91 ± 0.06 kJ/mol.

**Solve (job 8cb2, `result/solve.json`): no candidate.** The 2 × 2 solution is s_ε 0.766 ± 0.001, s_σ 0.972 ± 0.001.
s_σ lies below the map (0.98–1.00), so by rule 3 it is the next map point, not a candidate.
- The confirmation chain (job 471d) submitted nothing (`result/confirm.json`), as fixed before the solve.
- Whether to map further is a new decision for the author. Nothing is queued.
- Recorded 2026-12-09 from the result files, by another session than the one that ran SC-7.
