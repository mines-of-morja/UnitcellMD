# Cohesion step 2: B1 and B2 as relaxed liquids

Written by Claude on 2026-12-31, for the author to check. Proposal B, step 2. The author approved the run on
2026-12-31 ("B1/B2 relaxed liquids").

**Question.** Step 0b judged the variants at fixed structure, on M1's frames (`studies/2026-12-23_cohesion-step0`,
"Result"). It allowed 2 kJ/mol for the relaxation that a changed force field would cause. That allowance is
proposed, pending the author. Here the variants run as liquids of their own, to answer three questions:
- How large is the relaxation?
- Does the allowance hold?
- Can the charges alone bring ΔH_vap to its target?

Every package here is a diagnostic, never a model.

## Plan

| study | systems | T | runs | where |
|---|---|---|---|---|
| `2026-12-31_cohesion-step2` | `emc_b1`, `emc_b2`, `dmc_m1`, `dmc_b1`, `dmc_b2`: 500 molecules each | 25 °C | 5 liquids, NPT 2 ns | GPU, gpu-hip-mixed |
| `2026-12-31_cohesion-step2-gas` | one molecule of each, three seeds | 25 °C | 15, 10 ns | CPU |
| `2026-12-31_cohesion-step2-ec` | `ec_m0`, `ec_b1`: 1000 molecules each | 39 °C | 2 liquids, NPT 2 ns | GPU, gpu-hip-mixed |
| `2026-12-31_cohesion-step2-ec-gas` | one molecule of each, three seeds | 39 °C | 6, 10 ns | CPU |

**Variants** (`make_packages.py`):
- **m1 / m0:** the source force field unchanged. These are the controls.
- **B1:** every charge divided by 1.14. This removes the factor of LigParGen's 1.14·CM1A-LBCC (Dodda et al. 2017),
  which every source package names in its provenance.
- **B2:** R1's permanent charges q′ (`tools/qm/pol_r1_params.py`), placed on M1's LJ and bonded terms, with no Drude
  particles.
  - `ucmd-build` writes a one-molecule template from `recipes/<species>_b2.toml`. Only its charges are copied.
  - The script first checks that everything else equals M1: the atoms, the bonded terms, the LJ of the molecule's
    types and the 1-4 scaling. It also checks that the q′ sum to zero within 10⁻⁹ e.

**Sources.** Each source box is the one whose run gave step 0's frames:
- EMC: SC-1's minimized 500-molecule box.
- DMC: `2026-11-17_solvent-densities-tail-on`, dmc_pure.
- EC: M0's LigParGen EC, `2026-11-20_ec-opls-test`, ec_ligpargen_1000.

All variants of a species start from the same minimized positions. The gas copies are the first molecule, centred.

**Controls.**
- **EMC's M1** is SC-7 step 1a's e100 point (`studies/2026-12-07_sc7-step1a/result/step1a.json`): the same source box,
  the same protocol, 54.59 ± 0.06 kJ/mol. It is not rerun.
- **DMC's M1 and EC's M0 are rerun.** The runs that gave their frames did not use the protocol below: DMC used the
  on-step Nosé–Hoover chain with τ 0.1 ps, and EC used a Nosé–Hoover chain with τ 1 ps.

**Protocol** (as SC-7 step 1a, ADR 0020 statics):
- Liquids: Langevin BAOAB with γ = 1/ps, the c-rescale barostat at 1.01325 bar, 1 fs, 2 ns. PME at 10⁻⁵ with the LJ
  tail. The cutoff is 1.4 nm, except 1.1 nm for EC, as in the run of step 0's EC frames.
- Gas: one molecule, Langevin with γ = 1/ps, direct Coulomb, 10 ns.
- Windows: 0.5–2 ns for the liquids and 0.5–10 ns for the gas. The liquid error comes from 5 blocks; the gas error
  is the spread over the three seeds.

**Fixed-structure values** come from step 0's `result.json`. EC's B1 was not computed in step 0. Scaling every charge
by s scales every Coulomb energy by s², so EC's B1 is −(u_Coul/1.14² + u_LJ) + RT of M0's terms, which gives 56.56.
`test_step2.py` checks that this rule reproduces step 0's EMC and DMC B1 values to 10⁻⁹ kJ/mol. The engine's single
points of the packages show the same s² scaling: −108.483 → −83.474 for a DMC molecule in the gas, and
−57382.20 → −44153.74 kJ/mol for the DMC liquid. The LJ and bonded terms are unchanged.

## Rules

These rules were fixed on 2026-12-31, before any step-2 number. **They are proposed, pending the author.**
`analyze.py` applies them, and gives verdicts only when every run is in.

- **R2a, the relaxation allowance.**
  - Definition: r_v = ΔH_vap(fixed, step 0) − ΔH_vap(MD, here), for B1 and B2 of EMC and DMC.
  - Verdict: the 2 kJ/mol allowance of step 0b "holds" if every |r_v| ≤ 2, else it "does not hold".
  - Reported beside it, without a verdict:
    - the same r for EC's B1 and for the controls;
    - the differential d_v = [fixed(v) − fixed(control)] − [MD(v) − MD(control)], which cancels the difference
      between the protocols of step 0's frames and of these runs.
- **R2b, B2 against the target** (T7 band ± 1 kJ/mol, `targets.json`). B2's relaxed ΔH_vap can fall in three places:
  - **within the band:** R1's charges alone could repair ΔH_vap;
  - **above:** part of the excess lies in the LJ or another term;
  - **below:** R1's charges overshoot.
- **R2d, EC as the control.** If EC's B1 falls below its target − 1 while EMC's and DMC's B1 stay above theirs + 1,
  then no single charge factor fits the three carbonates.
- **R1 re-read** (no verdict): R1's step-0 value minus B2's r, assuming R1 relaxes as B2 does (B2 has the same q′).
  This shows what step 0b's R1 verdicts become with a measured relaxation in place of the allowance.
- **Not here (R2c):** conformer populations of B1 and B2, from the stored trajectories with the tool of
  `studies/2026-12-21_m1-conformers-qm`. That follows the result.
- **Density:** reported against T7 (± 1 %), without a rule.

## Run

1. **Prepare** (CPU, seconds, already done on 2026-12-31). This writes the four study folders, with their plans and
   packages, to `$HOME/ucmd-runs`:

   ```sh
   UCMD_TOOLS=<UnitcellMD root> UCMD_DATA=<UnitcellMD root> bash studies/2026-12-31_cohesion-step2/prepare.sh
   ```

2. **Queue.** Four command jobs, plus the analysis after them. Each job checks that its plan equals this checkout's:

   ```sh
   python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as <session> -- bash <checkout>/studies/2026-12-31_cohesion-step2/run.sh liquid
   python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as <session> -- bash <checkout>/studies/2026-12-31_cohesion-step2/run.sh ec
   python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> -- bash <checkout>/studies/2026-12-31_cohesion-step2/run.sh gas
   python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> -- bash <checkout>/studies/2026-12-31_cohesion-step2/run.sh ec-gas
   python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> --after <the four ids> -- \
       ucmd-analysis/.venv/bin/python <checkout>/studies/2026-12-31_cohesion-step2/analyze.py --studies $HOME/ucmd-runs
   ```

3. **Cost.** The estimates come from SC-7's EMC liquid (27 min for 2 ns) and gas runs (5 min for 10 ns):
   - GPU about 3 h: EMC 2 × 27 min, DMC 3 × 22 min, EC 2 × about 30 min.
   - CPU about 1.5 h: 21 gas runs.
   - This is more than the 2.5 h of the proposal, because DMC's and EC's controls are rerun (see "Controls").

**Checks:** `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-31_cohesion-step2/test_step2.py`, then ruff.

## Result

Run on 2026-12-31, all 28 runs complete. The numbers are in `result/result.json` (`analyze.py --studies $HOME/ucmd-runs`).
The rules gave the verdicts below; the rules themselves are **proposed, pending the author**. Written by Claude, for the
author to check.

**ΔH_vap in kJ/mol.**
- "fixed" is step 0's value at fixed structure on M1's frames.
- "MD" is the variant's own liquid and gas runs.
- r = fixed − MD, the relaxation.
- d = r minus the control's r (the differential of R2a).

| species | model | fixed | MD | r | d | MD − target | ρ (g/cm³) | ρ vs T7 |
|---|---|---|---|---|---|---|---|---|
| EMC (target 40.35, derived) | M1 (SC-7 e100) | 55.01 | 54.59 ± 0.06 | +0.41 ± 0.06 | — | +14.25 | 1.0389 | +3.18 % |
| | B1 | 51.63 | 49.52 ± 0.06 | **+2.11 ± 0.06** | +1.70 | +9.17 | 1.0188 | +1.19 % |
| | B2 | 47.96 | 46.04 ± 0.04 | +1.92 ± 0.04 | +1.51 | +5.69 | 1.0061 | −0.07 % |
| DMC (target 38.02 ± 0.19, measured) | M1 | 51.52 | 51.37 ± 0.03 | +0.15 ± 0.03 | — | +13.35 | 1.0926 | +2.75 % |
| | B1 | 47.67 | 45.71 ± 0.10 | +1.96 ± 0.10 | +1.81 | +7.69 | 1.0659 | +0.24 % |
| | B2 | 43.22 | 41.52 ± 0.10 | +1.71 ± 0.10 | +1.56 | +3.50 | 1.0486 | −1.38 % |
| EC (target 60.96 at 39 °C, quoted) | M0 | 62.55 | 62.79 ± 0.07 | −0.23 ± 0.09 | — | +1.83 | 1.2839 | −2.80 % |
| | B1 | 56.56 (derived) | 55.09 ± 0.05 | +1.47 | +1.70 | −5.87 | 1.2599 | −4.63 % |

Errors: MD from 5 liquid blocks and the spread of 3 gas seeds; r adds step 0's error of u_inter. EC's derived B1 value
has no error, so its r has none either. The densities have standard errors of at most 0.0006 g/cm³. The density targets are EMC 1.00688 and DMC 1.06333 (measured, 25 °C),
and EC 1.321 (quoted, 39.85 °C).

**Verdicts under the proposed rules.**
- **R2a: the 2 kJ/mol allowance does not hold, narrowly.** EMC B1 relaxes by 2.11 ± 0.06, which is 0.11 above the allowance.
  - The other three variants relax by 1.71 to 1.96.
  - All five values of d lie between 1.51 and 1.81, EC's B1 included. So whenever the charges change,
    the liquid relaxes by about 1.5–2 kJ/mol more than the control does.
  - In this sample, 2 kJ/mol is about the right size but not an upper bound.
- **R2b: B2 is above the band for both species,** EMC by +5.69 and DMC by +3.50. R1's charges alone, on M1's LJ, do
  not repair ΔH_vap; by the rule, part of the excess lies in the LJ or another term.
  - B2 brings the density into T7's ± 1 % band for EMC (−0.07 %), but not for DMC (−1.38 %).
- **R2d: no single charge factor fits the three carbonates.** B1 leaves EMC (+9.17) and DMC (+7.69) above their
  targets but takes EC 5.87 below its own.

**R1 re-read** (no verdict): R1's step-0 value minus B2's r gives EMC 43.42 (+3.07) and DMC 38.55 (+0.53). If R1
relaxes as B2 does, step 0b's DMC "in" survives without the allowance, and EMC stays out.
- This rests on R1's current q′ and self-induction. #197 and #199 have put both in question, so the re-read would be
  redone after the author decides on R1's charges.

**Protocol check.** The BAOAB controls lie above the values of the runs that gave step 0's frames: DMC 51.37 against
50.23 with the on-step Nosé–Hoover chain, and EC 62.79 against 62.00. That is the direction ADR 0020 predicts for an
on-step Nosé–Hoover chain, whose slow modes run warm.

**Run notes.**
- **Engines:** liquids with ucmd 2ea7e82 (the queue's gpu-hip-mixed build, the same as SC-7; OpenMM 8.5, HIP mixed,
  Radeon VII); gas runs with ucmd a404a1d on the CPU.
- **dmc_b1** was stopped by SIGTERM at step 462,175 (job 915b) and continued from that checkpoint.
- **dmc_b2** was killed with SIGKILL at 1372 ps. The GPU had gone idle 4.5 min before, while a ROCm container outside
  the queue (`rocm-mi50-714v5`) was using the same GPU. The study driver's watchdog was not involved. The run
  continued from its 1 ns checkpoint (job ee4e), and its thermo table has every row once.
- **The driver exited 0 despite that failure.** `run.sh` now fails the job unless every run of the plan is done.
- **Reported temperatures:** the liquids report 292.3–292.7 K (EC: 307.1 K) for 298.15 K (312.15 K), as SC-7's e100
  did (292.20 K). This is the on-step kinetic temperature of BAOAB at 1 fs, which ADR 0020 measured to lie ΔT_half
  below T₀ while the molecular centres sit at T₀ (V-3: T_com − T₀ = +0.22 ± 0.32 K). It is not a fault of these runs.

**Not done here:** conformer populations of B1 and B2 (R2c), from the stored trajectories.
