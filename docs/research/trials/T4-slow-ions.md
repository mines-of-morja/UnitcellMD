# T4 — why are the ions slow: the solvent, or Li⁺ binding?

## Why it is contested

κ is a factor 2.0 below experiment and κ_NE a factor 1.8, so the ions move too slowly; association
does not explain it. Two causes are defensible and lead to different fixes:

- **(a) the solvent is too viscous** (LigParGen EMC is 2.9 % too dense): fix the solvent (M2).
- **(b) Li⁺ sticks to its shell** (ion charges, Li⁺–O): fix the ion side (M3).

## Plan (fixed 2026-11-21; needs spec 0.1.1, the pressure tensor in the thermo table, which the
author has not approved yet)

- **Runs:** Green–Kubo shear viscosity of pure EMC and of the 1 M electrolyte (the T2 winner), 25 °C,
  NVT at the NPT density, pressure tensor every step, enough length for the integral to plateau
  (about 9 GPU hours in total; the method is validated on SPC/Fw water,
  `studies/2026-11-20_water-spcfw-viscosity-cpu`).
- **Reference:** Logan et al. 2018, Fig. 3a (LiPF₆ in EC:EMC 30:70 w:w, 0–2 mol/kg, 10–40 °C) and the
  pure-EMC row of their Table I; values read off the figure go into the ledger with their reading
  error.

**Decision rule** (viscosity is a property of the solvent model, not a transport target of the
model choice; still, nothing is fitted to it here):

1. η(EMC) and η(1 M) both more than 25 % above experiment: cause (a); the next step is M2.
2. Both within 25 %: cause (b); the next step is M3 (ζ from n_D, then Li⁺–O).
3. Pure EMC right but 1 M too high: the excess comes from the ions; cause (b), M3 first.
The 25 % margin is a proposal for the author; it is wider than the expected statistical error of
Green–Kubo viscosity (10–20 %).

## Amendment 2026-11-27 (author: margin approved; time step 1 fs)

- **The 25 % margin is approved** ("lets try the 25 % margin"). The decision rule above stands
  as written.
- **Time step:** 1 fs (ADR 0017). SC-1 puts D about 5–10 % high at 1 fs against 0.5 fs; the
  viscosity is expected to shift by a similar amount the other way, well inside the 25 %
  margin, and is reported with that band.
- **What blocks the runs:** the GPU backend refuses `pressure_tensor` (spec 0.1.1), because
  OpenMM has no virial. The CPU engine computes the tensor, but runs the 1 M box at about
  1.2 ns/day (70 ms per step on 16 threads, `validation/m2a`), too slow for Green–Kubo.
- **Route found:** OpenMM 8.5's `MonteCarloFlexibleBarostat.computeCurrentPressure` returns
  all six tensor components (finite-difference derivatives of the energy with respect to the
  box matrix; atomic virial with `scaleMoleculesAsRigid = false`). Implemented in the bridge,
  it would let the GPU fill the six columns of spec 0.1.1 without a spec change.
- **Step 0, measurement only:** `docs/research/viscosity/bench_tensor.py` (queue job, after the
  3 M map) times one tensor against one MD step on the 1 M box and on pure EMC, in mixed and
  double precision. The cost decides the sampling interval and whether the route is affordable.
  The bridge change itself needs a design note and the author's approval (CLAUDE.md, phases).

## Result (2026-12-07): cause (a), the solvent is too viscous. **Decided; the author confirmed it.**

**Author's confirmation:** "Confirm, close #9", 2026-12-07.

- **Runs and analysis:** task V-1, `studies/2026-11-28_v1-viscosity-gk`.
  - Green–Kubo with the pressure tensor from the GPU bridge (ADR 0022).
  - Analysed by queue job `j20261204-195505-661c`.
  - Every number below is a field of `studies/2026-11-28_v1-viscosity-gk/result/viscosity.json`; the study's §6 has
    the command, the validity conditions and the fit details.

| | model η | Logan 2018 | ratio | ±2 SD interval against 1.25 × reference |
|---|---|---|---|---|
| pure EMC, 25 °C (3 runs, 1.5 ns analysed) | 1.80 ± 0.13 mPa s | 0.65 cP | 2.77 | 1.53–2.06 against 0.81 |
| M1, 1 M (1.0 mol/kg), 20 °C (6 runs, 5.4 ns) | 12.8 ± 1.7 mPa s | 3.05 cP | 4.20 | 9.35–16.26 against 3.81 |

**Rule 1 applies.** Both values are more than 25 % above experiment, and neither ±2 SD interval reaches its
1.25 × reference line, so the verdict is not "undecided at 2σ" (V-1 §5).
- **Next step:** M2, i.e. SC-7, the EMC refit, then V-1 again on the refit solvent.
- **If, after the refit,** the solvent passes and the 1 M box stays more than 25 % high, rule 3 applies, cause (b),
  and M3 starts. Jo proposed this in #9; it is the plan's rule 3 applied to the next V-1.

**Deviations from the plan, and bands:**
- **Temperature of the 1 M box:** the plan said 25 °C for both systems. The 1 M box ran at 20 °C, to match Logan's
  3.05 cP at 1.0 mol/kg (about 1.04 M).
- **Sampling interval:** the tensor was sampled every 2 fs, not every step. This was decided before any run (V-1 §3a);
  at 2 fs the result differs from 1 fs sampling by 0.23 % (EMC) and 0.26 % (1 M).
- **Time step:** 1 fs (amendment of 2026-11-27). η is expected about 6–13 % low against 0.5 fs (SC-1, ADR 0020).
  That is small against ratios of 2.8 and 4.2.
- **Model-free plateau check:** for the 1 M box it gives 9.49 ± 0.72 mPa s (×3.1), below the fit's 12.8. The verdict
  is the same.
- **The references** scatter 15–25 % between laboratories. Logan's 1 M value is a transcription, not yet checked
  against the paper.

**Kept on record for (b), not used here:**
- The salt raises the model's viscosity by more than experiment does: η(1 M)/η(EMC) = 12.8/1.80 = 7.1 in the model,
  against 3.05/0.65 = 4.7 measured (Jo, #9).
- This is arithmetic across two temperatures (20 and 25 °C) and not a test.
- After the EMC refit, the 1 M excess may not close completely. The next V-1 decides that.

**Reported, not used (trials rule 2):** V-2's box-size slope does not resolve η (lower bound 9.0 mPa s), which is
consistent with V-1 but does not check it.
