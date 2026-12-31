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

Not run yet.
