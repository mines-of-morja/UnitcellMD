# Status

Last update: 2026-12-31.

- **Gate 0 is approved.** Spec v0.1.0 is tagged `spec-v0.1.0`, and `phase-0` is merged into
  `main` ([gates/gate-0.md §7](gates/gate-0.md)).
- **Gate E1 is approved** (2026-11-12, after the author's hands-on tests). `e1` is merged into
  `main` of ucmd-engine ([gates/gate-e1.md §7](gates/gate-e1.md)).
- **B1 design approved** ([design/B1.md](design/B1.md)); working horse in
  [ADR 0009](decisions/0009-working-horse-force-field.md).
- **Gate E2 core is approved** (2026-11-13, "take the recommendations";
  [gates/gate-e2-core.md §7](gates/gate-e2-core.md)). `e2` is merged into `main` of
  ucmd-engine and of this repo.
  - Milestone M2a: the builder's 1 M LiPF₆ EC:EMC box is minimized and runs NVT with PME and
    Nosé–Hoover chains; single points match OpenMM to 10⁻¹³ (`validation/m2a/REPORT.md`).
  - [ADR 0010](decisions/0010-swappable-hardware.md): bitwise identical on every machine and
    for any thread count.
- **Gate B2a is approved** (2026-11-28, after the hands-on tests; closed formally 2026-12-08,
  [gates/gate-b2a.md §7](gates/gate-b2a.md)). The `b2a` branches are merged into `main` and gone. The spec
  question of its §6 Q3 is task SPEC-B2a.
  - `ucmd-build gui`: build a box, look at it, run it with the engine, watch T and E live,
    play the trajectory. Hands-on: [testing.md](testing.md) §9.
- **After B2a** (PLAN.md §3): the barostat E2.7, then OpenMM on the GPU (E3.7), A1, and the
  first state point.
- **Gate B1a is approved** (2026-11-28; closed formally 2026-12-08, [gates/gate-b1a.md §6](gates/gate-b1a.md)).
  - The builder makes Lehnert's 1 M LiPF₆ EC:EMC box (7036 atoms) from a recipe; OpenMM runs
    it.
  - EC and EMC agree with OpenMM's reading of the LigParGen originals to 10⁻¹².
  - Branches: `b1` of ucmd-builder, `b1a` of this repo (oracle v1).

## Current

- **2026-12-31 — why M1 is too viscous** (branch `claude/viscosity-causes`; five studies on stored runs, written by Claude, not yet reviewed by the author).
  - **The number:** V-1's Green–Kubo fit reads too low because its window ends before the stress has relaxed. From the motion of the molecule centres M1 has 4.9, 8.8, 17, 35 and
    about 125 mPa s at 45, 25, 10, −5 and −20 °C, that is 2.5 to about 11 times the measured values. A1's reported values are **not** changed; that is the author's decision.
    [Study](../studies/2026-12-31_velcheck-transport/README.md).
  - **Not the cause:** molecule speeds (right within 0.02 %), clock, pressure tensor, masses, inputs, the known bugs
    ([speeds](../studies/2026-12-31_velcheck-velocities/README.md), [vibrations](../studies/2026-12-31_velcheck-vibrations/README.md), [inputs](../studies/2026-12-31_velcheck-inputs/README.md)).
  - **The cause so far:** the force field of DMC and EMC. With R1's charges on M1's other terms, neat EMC diffuses 2.81 and neat DMC 2.85 times faster. Only diffusion was measured, not yet
    viscosity, and without polarization ([causes](../studies/2026-12-31_velcheck-causes/answer.md)).
  - **Ready, not queued; both wait for the author's yes:** M1's neat DMC against published values, about 3 GPU h ([plan](../studies/2026-12-31_m1-neat-dmc/README.md)), and DMC with one
    term changed at a time, about 11 GPU h, diagnostics and never a model ([plan](../studies/2026-12-31_m1-dmc-sensitivity/README.md)).

- **2026-12-31 — two confirmation calculations planned and queued** (branch `claude/confirm-1231`; readings fixed before the runs, no result yet).
  - **T_com of M1 at −20 °C:** three more 1 ns checks with new seeds, same build as the failed one. ADR 0020's own rule on their mean decides
    whether the thermostat target stays. [Study](../studies/2026-12-31_m1-Tm20-tcom-repeat/README.md).
  - **Li⁺(EC)₄:** the stored flat cluster has S₄ symmetry, so its optimizer could not leave a saddle point. New start with twisted rings, then the same
    single point. [Study](../studies/2026-12-31_li-ec4-twisted/README.md). Open, the author's: a frequency calculation (about 10 h of CPU).

- **2026-12-31 — R0's EMC is too warm because of the thermostat scheme, not the time step.** At 0.5 fs the molecule centres are still 5.9 ± 0.6 K
  above the target (5.1 K at 1 fs) ([study](../studies/2026-12-30_r0-emc-thermostat-test/README.md) §10). A thermostat with a group for the molecular
  centres is proposed: [drude-thermostat.md](design/drude-thermostat.md), three questions for the author. Until then no further R0 or R1 liquid run.
- **2026-12-31 — the start check subtracts the 32-bit charge offset (D1); the refused DMC start now passes on the GPU.** ucmd-engine branch
  `claude/start-check-float32`; note in [ADR 0012](decisions/0012-precision-tiers.md). Limits unchanged. It explains 20 of 20
  recorded GPU starts; DMC's rest is 1.3·10⁻⁸. Open: the build of the `-pol`
  queue tags. C0 stays held (D2).

- **2026-12-31 — BW-3, more DMC and EMC pairs: part 1 is running (CPU queue, about 62 h), the trimers wait.** Written by Claude, for the author to check. Plan, code,
  tests and geometries: `studies/2026-12-31_bw3-pairs-trimers`.
  - **Pairs:** 47 DMC and 13 EMC pairs bring 2 SE below 0.10. Recommended: 48 new DMC and 16 new EMC pairs, 62 h of the CPU worker. The reading
    comes from the new pairs alone.
  - **Trimers (all bands proposed):** three-body energy by MP2/aug-cc-pVDZ plus damped ATM. R0, R1 and ATM expect +1 to +2 kJ/mol per molecule
    against an excess of 12 to 14, so the three-body term is not expected to carry it. This is a model estimate, not QM.
  - **Decided 2026-12-31** ([record](decisions/author-2026-12-31.md)): 48 + 16 new pairs, read without the old ones; R1 keeps its own q′.
  - **Waiting for the author:** whether and how part 2 runs (README §11).

- **2026-12-31 — M1 control A1 is finished and analysed (GRU-4, its M1 half).** `studies/2026-12-21_gruber-m1-control-A1` §6,
  `result/result.json`, `analyze.py` with a test. Written by Claude, for the author to check.
  - **Density** within 0.4 % of Gruber at all five temperatures. **Viscosity** 2.3 (45 °C) to 4.6 times (−20 °C) too high; the
    −20 °C value passes its rule only just.
  - **Conductivity** 0.48(9) of the measured value at 25 °C and 0.63(14) at 45 °C. At 10, −5 and −20 °C the ions are not diffusive in
    30 ns, so no transport is reported there.
  - **Undecided:** whether the viscosity alone explains the low conductivity (Walden ratios 1.09(22) and 1.36(33) against ± 15 %).
  - **Against the older, twice as large box at 25 °C:** the same η, σ and ion D within 2 SE; ρ, D of DMC and the free Li⁺ fraction differ.
  - **Next:** nothing for M1. R1 waits for neat EMC and DMC (entry below).

- **2026-12-31 — R1's two misses diagnosed; R1's charges now sum exactly.** [research/r1-misses](research/r1-misses/README.md), written by
  Claude, to be checked.
  - **q′:** OPLS&Pol's printed EC charges give 1.27 times our gas-phase ESP, but fit the ESP in a water continuum. So they look like the charges
    of a polarized molecule (inference). By the rule fixed before the runs, DMC and EMC are inconclusive; EMC misses the band in water too.
  - **α:** the split between carbonyl C and O is not determined to 10 % by the molecular tensors or by EC's response to fields and charges.
  - **Fix:** DMC, EC, VC and PF₆⁻ were 1–3·10⁻⁶ e off after rounding, so the builder refused boxes of them.
  - **Open, the author's:** four questions (§7 there), first R1's or R0's q′. No band and no choice of value changed.

- **2026-12-31 — three finished calculations written up** (branch `claude/finished-results-1230`; no new runs).
  - **M1 at −20 °C, 100 ns** (`studies/2026-12-16_gruber-vc-nvt-Tm20-long`, "Result"): upper limits by its criterion. D(Li⁺) ≤ 3.4 (was 4.0),
    D(PF₆⁻) ≤ 6.6 (was 6.2, so not tighter) in 10⁻¹² m²/s; κ_NE ≤ 0.477 mS/cm. T_com fails its check (252.33 ± 0.32 K).
  - **R1 checks and L5** (`studies/2026-12-22_r1-l5-and-checks` §4): the B3LYP variant and the field step do not explain R1's misses. EMC
    misses the q′ band too. 12 off-axis Li⁺ points are stored as held-out data.
  - **Li⁺ cluster energies for L7** ([T6](research/trials/T6-li-carbonyl-correction.md), stage 1b): −523 to −542 kJ/mol, counterpoise only
    for n = 0 and 4. The n = 4 cluster is probably not a minimum.
  - **Open, the author's:** repeat the T_com check at −20 °C; optimize the n = 4 cluster again; R1's or R0's value for the misses.

- **2026-12-31 — INV-1 and INV-2 have run; `ucmd-inverse` has read them by the rules fixed before.** Branch `claude/inv-results` in both
  repositories. No parameter is chosen from this (ADR 0027).
  - **t₊ of M1** (solvent frame, 1 M EC:EMC 3:7, 20 °C): **0.295 ± 0.023**. Which ion M1 gets more wrong (R1): **not resolved**. The
    limit is the measured t₊, 0.16 ± 0.1. [Study](../studies/2026-12-24_m1-tplus-v2/README.md#result).
  - **Neat EMC, 14 parameters:** the fluctuation method agrees with SC-7's runs (R8). Seven parameters are ruled out as the *only*
    cause of EMC's cohesion error, seven are not resolved, none is named (R9).
    [Study](../studies/2026-12-27_i2a-emc-gradient/README.md#result).
  - **Open, the author's:** stage B (Lennard-Jones or charges; about 5 h of GPU).

- **2026-12-31 — cohesion step 0 (proposal B step 0): run; R1 passes 0b for DMC, not for EMC.** Branch
  `claude/cohesion-step0-result` (#186; tools in #182); job `j20261230-212440-b78f` (author's yes 2026-12-30).
  - `tools/oracle` reads spec 0.2 packages (Drude particles, K_LJ); it matches `ucmd singlepoint` eb50e42 to 5·10⁻¹⁴.
  - `tools/ffcheck/fixed_structure.py`: intermolecular Coulomb, LJ and induction per molecule on stored frames, with an
    SCF for the Drude particles, plus gas-phase single points and minima. It reproduces D2 exactly.
  - Result (`studies/2026-12-23_cohesion-step0` README, "Result"): 0a is "no" (DMC's LJ-only bound 33.71 against
    37.02), so the charges stay in play for DMC. 0b at fixed structure: DMC R1 40.26 against 38.02, "in" (window 1 + 2);
    EMC R1 45.34 against 40.35, "out"; every fixed-charge variant is out for both. DMC's pass needs the proposed
    allowance and R1's positive induction (+2.09 kJ/mol); EMC's LJ alone comes within 0.9 kJ/mol of its target.
  - Open: the EMC rule, the 2 kJ/mol allowance, R1's or R0's value for the recorded misses, and whether step 3 waits
    for the induction check against QM (B step 5c).

- **2026-12-30 — new order of work: solvents first, then backwards to the QM (author).** No R1 electrolyte run before neat EMC and DMC are
  judged. Plan and first steps: [forcefield-iteration.md](design/forcefield-iteration.md) §8, tasks BW-1 to BW-3. The 1 M Gruber data count as
  seen: [held-out-data.md](research/held-out-data.md), ADR 0027 amended. The queue runs again.

- **2026-12-29 — the DMC start check is explained, Drude runs stay in double, C0 is held for a thermostat test.** Decided by Claude
  Opus 5.6 under the author's delegation: [delegated-2026-12-29.md](decisions/delegated-2026-12-29.md).
  - **DMC start check:** OpenMM's GPU code stores charge products in 32 bits, also in double. This alone predicts −0.211 kJ/mol; measured
    −0.209. The limit stays; the check should subtract the computed offset (engine change, to do).
  - **R0, neat EMC:** the molecule centres run 5.1 K too warm. A short Langevin run tests whether the Nosé–Hoover scheme is the cause;
    until then no further R0 or R1 liquid run, and D is provisional.
  - **#73:** mixed precision misses the force criterion, so it is not pursued. ADR 0029 is withdrawn.
  - **Submitted (CPU, waiting for the paused workers):** INV-1, INV-2 and the L₊₊ check.
  - **Open, the author's:** unpausing the workers; the `ucmd-engine` update after `j20261221-214019-8bb2`.
- **2026-12-27 — the G3 check, which gates the QM Raman derivatives, is defined as a proposal (not approved).**
  [design/pol-g3-vibration-check.md](design/pol-g3-vibration-check.md): one C1 replica, 60 ps with 2 fs frames (about
  5.1 GB); EC's 893 → 904 cm⁻¹ band decides; candidate rule Δν − 2 SE ≥ ½ Δν_exp, with an inconclusive branch. A
  synthetic estimate says one replica resolves it for band widths up to 12 cm⁻¹. polarizability.md rows C1, D5 and D8
  point to it. Open for the author: its questions Q1–Q8 (§8); task text for POL-D5 or a POL-D8 is not yet in
  tasks.toml.

- **2026-12-27 — decisions, review tasks and merges.**
  - The author's answers, the delegated decisions, the merged pull requests and what is left to the author:
    [delegated-2026-12-27.md](decisions/delegated-2026-12-27.md).
  - **Thermostat defect, fixed (ucmd-engine#28):** with constraints, the Nosé–Hoover chain and CSVR held molecules too cold
    (278 K instead of 300 K in the new tests). Runs without constraints are not affected, so all runs with flexible bonds stand.
    Design and evidence: E2.5 §7 and `docs/research/nhc-rattle-order` (#168).
  - **Restart with other energy terms (ucmd-engine#27, fixed in #29):** `--restart --force` with other providers lost new terms
    without a message, in the thermo table and in the trajectory. It now stops with an error before any file is touched, and
    it can go on under new file names.
  - **Done:** RV-5 (what a configurational thermometer reads), RV-12 (ledger entries for the references the wiki cites),
    RV-14 (R0 and R1 pin their library templates).
  - **Partly done:** RV-4 (the source of ν per solvent is the author's), RV-7 (harmonic MSD tests), RV-10 (points 2 and 6).
  - **Next, on the workstation's queue:** the CPU job of `2026-12-07_sc2-a15-gk-velocities` README §10 E; the NaCl pre-test
    (`2026-12-27_a17-nacl-jc-spce-baoab`, Step 0 only); after it `2026-12-28_nhc-order-rigid-water`, the same Nosé–Hoover run
    on the engine from before ucmd-engine#28 (does the defect explain the 280.6 K?).
  - **Trial of that run in a small box (2026-12-28, CPU):** rigid water with NaCl at 298.15 K reads 282.2 ± 1.4 K on the old
    engine and 299.0 ± 1.2 K on the fixed one. The predicted deficit is 17.5 K; the cancelled NaCl run had 17.55 K. So the
    defect very probably explains the 280.6 K.
  - **Build without HDF5 (ucmd-engine#31):** `--no-default-features` had linked HDF5 anyway; fixed, with a check in CI.

- **2026-12-27 — bug hunt over all repos: 22 issues, each with a fix and a test that failed before it.** One PR per repo,
  branch `claude/bug-hunt-fixes`.
  - **Force field and dynamics** (ucmd-engine#11–#25, ucmd-ff#1): Ewald and PME for slabs, α ≤ 0 and the k range in skewed
    cells; the minimizer's step back; the state after a failed step; providers in a composite; package velocities with a
    drift, NaN in the conformance check and the emergency checkpoint of the OpenMM bridge.
  - **Stops:** SIGKILL made a trajectory unreadable, and `timeout` could cause one (it signals twice). Now 60 of 60 runs
    under `timeout` stop with their checkpoint (before: 34 of 60), and 45 of 45 killed runs restart with every frame.
  - **Builder, analysis, tools** (ucmd-builder#10, #11, ucmd-analysis#26, #155–#157): ions from XYZ and PDB files,
    `#else` of POSRES blocks, uneven thermo rows in the viscosity, a stop during a build, lost cancels in the queue.
  - **Not affected:** energies and forces of fully periodic, orthorhombic boxes with default settings.
  - **Queue test `[timeout-wrapper]` (#157):** it now asks for a clean stop with a checkpoint (author's decision, #166).
  - **ucmd-ff `v0.1.1` (2026-12-28):** ucmd-engine now uses the ucmd-ff fix for exactly linear angles (ucmd-engine#30).

- **2026-12-27 — `ucmd-inverse` phase I2: Lennard-Jones or charges in EMC, and on which atoms? Stage A prepared, not run.**
  - **Design** (`ucmd-inverse` pull request 1): stage A approved by the author. Stage B needs about 5 h of GPU and waits for D5, R1 on
    neat EMC and DMC.
  - **Study** `studies/2026-12-27_i2a-emc-gradient` (#158, task INV-2): the slopes of ρ and ΔH_vap for 14 parameters from SC-7's liquid
    frames and nine gas runs. CPU only, about 1.5 h. An independent review found a path error that would have stopped the job
    after the gas runs; fixed, with a test.
  - **It may not decide.** 150 frames per run are just enough at best ("too noisy").
  - **R8's limit is now 3.36 SE, not 2.64** (author, 2026-12-27, before any result). 2.64 gave about 15 % false alarms, not the
    intended 5 %. The rule is on `main` of `ucmd-inverse` (#3).
  - **ADR 0030:** one sentence added on invariant 2, approved by the author.
  - **Waiting for the compute workstation:** this job and INV-1 (t₊ of M1).

- **2026-12-24 — new repository `ucmd-inverse`: the measurements modelled backwards (author's request).**
  - **Question:** what should the MD produce, why does it not, and which mistakes does the force field make? Diagnosis only,
    no parameter ([ADR 0030](decisions/0030-inverse-component.md), accepted 2026-12-24). Published 2026-12-27:
    https://github.com/mines-of-morja/ucmd-inverse
  - **Result, from committed data, no new MD** (`ucmd-inverse/docs/findings.md`, commit `501c6d5`):
    - **Transport inverts uniquely** where κ, t₊, D± and the TDF are measured. Target at 1 M, 20 °C: L⁰₊₋/√(L⁰₊₊L⁰₋₋) =
      0.41 ± 0.13. M1's PF₆⁻ is too slow by a factor of about 2 or more, unless its t₊ is negative.
    - **Gruber electrolyte, 0–45 °C:** no ion error is resolved beyond the viscosity; one below a factor of 1.3–1.6 would not
      show.
    - **Force field:** the change that neat EMC would need predicts a gain of 0.80 ± 0.24 in ln κ at 1 M, against a gap of
      0.88 ± 0.14. Over two untested assumptions the share runs from about one third to all of the gap. EMC's cohesion is
      M1's clearest error; it is not shown to be the only one.
    - **The good density at 1 M is where two errors cancel** (ln ρ +2.8 % at 0 M, −2.0 % at 3 M). It hints at a second error
      between salt and solvent.
  - **Evidence:** 154 tests, CI green; an independent agent review re-derived the headline numbers and had the first conclusion
    weakened. The author has not reviewed it.
  - **Next, approved 2026-12-24 (author: "go ahead"):** t₊ and L_ij of M1 from the existing V-2 trajectories, task INV-1. The
    study `studies/2026-12-24_m1-tplus-v2` is prepared and tested on synthetic runs only; the job has to be submitted on the
    workstation (command in its README, a few minutes of CPU, about 6 GB of memory). It may not settle which ion is worse:
    the measured t₊, 0.16 ± 0.1, names an ion only if M1's is at least 0.48.
  - **After that:** the gradient with respect to every LJ type and charge, entry of 2026-12-27 above.
  - **Open for the author:** review `ucmd-inverse/docs/design.md` and the findings.

- **2026-12-24 — Agents worked on the five open ucmd-analysis issues; the results are in pull requests, for the
  author.** State 2026-12-28: all are merged. #1, #3 and #9 are closed; #2 and #10
  stay open.
  - **#9 (A9) and #1 (A1.5):** every acceptance criterion is met; closed 2026-12-27. RV-4, found on #1, goes on in the
    next point.
  - **RV-4, t₊ in the VOL frame with two solvents:** holds. Eq. 3 splits the solvent between EC and EMC by mass,
    the volume average by volume. On the T1 pilot δ = −0.023 ± 0.019: above the A/B band of 0.010, not resolved.
    - Estimate: `docs/research/vol-two-solvents/`. Dated notes in A1.5 §2.2 and ADR 0013.
    - ucmd-analysis: an opt-in `t_plus_VOLsp_A/B` with a partial molar volume per solvent; no default changes.
    - Merged: #149 (here) and ucmd-analysis#21. Eq. 3 stays, with δ stated beside each value (delegated decision D1 of
      2026-12-27). Open: the source of ν per solvent, the author's choice.
  - **#2, the L₊₊ gap (Green–Kubo − Einstein, 3.7 SEM):**
    - Not the thermostat: the bridge writes velocities whose trapezoid integral is the positions, so both
      estimators see one trajectory. An NVE segment cannot test the gap.
    - Not the frame interval: aliasing can only raise Green–Kubo.
    - The window weighting explains 0.82 of the 1.33; the rest is consistent with statistics at 5 blocks.
    - One CPU job on the existing trajectory decides it: study `2026-12-07_sc2-a15-gk-velocities` README §10 E,
      verdict rule fixed before it runs. A one-frame shift of the "same window" Einstein fit is fixed in
      ucmd-analysis. Merged: #150 (here) and ucmd-analysis#22.
  - **#3, the TDF:** option (c) is written up. A1.7 §9 proposes Mester & Panagiotopoulos 2015 (JC/SPC/E NaCl,
    Γ at 1–3 mol/kg) as a new study, after a Step 0 that answers the 280.6 K question; about 1–4 GPU days. No MD
    TDF of LiPF₆ in carbonates exists. Merged: #151; reference and criterion accepted by the author. The issue was closed on 2026-12-27 as "method delivered"; its
    acceptance is not met and moved to ucmd-analysis#25. Until that passes, every electrolyte TDF stays "not validated".
  - **#10, Raman:** still blocked on D8.
    - The four open points of 2026-12-22 are answered: three opt-in commits in ucmd-analysis, and a NaN in the
      per-block depolarization ratio of an empty block fixed.
    - D8 material in A10-raman.md §13: R0's Drude α does not follow the QM α at liquid geometries. Recommended:
      the QM route at D1's level, after a bound/free VDOS check. Merged: #152 (here) and ucmd-analysis#23.

- **2026-12-23 — The project wiki is written, reviewed and published; the review's findings are fixed in pull
  requests or filed as RV-1 to RV-14.**
  - **Wiki:** https://github.com/mines-of-morja/UnitcellMD/wiki, 27 pages. They cover the project and its spec, the
    mathematical model (force field, Ewald and PME, integrators, thermostats and barostats, constraints, pressure,
    the time-step temperature offset, Drude polarization), transport and structure theory, the components,
    validation, the science programme, reproducibility and the process. An AI statement (the author's): the code is
    fully AI-generated; the results are reviewed by AI and by humans. Source: the wiki's own git repo
    (`UnitcellMD.wiki.git`); the author pushes.
  - **Review:** nine agents checked every page against the spec, the ADRs, the design docs, this file and the
    component code, and re-derived the equations (finite differences for the bonded terms, Ewald and PME). All 911
    formulas pass GitHub's whole path: markdown renderer, DOMPurify, blocked macros such as `\operatorname`,
    MathJax 4.1.3. A raw `<` in a ```math block is eaten by the sanitizer, so the wiki writes `\lt`.
  - **On ucmd-engine `main` since 2026-12-23** (4cd6148, by a direct push rather than a pull request: the branch
    tracked `origin/main`; CI passed):
    - `claude/pme-grid-restart`: a restart built its providers from the checkpoint's state. Under NPT the automatic
      PME grid, and the anchors of `harmonic-tether` with `anchor = "initial"`, then differed from the continuous
      run (invariant 8). Now they come from the package's state. Tests
      `restart_with_pme_under_npt_keeps_the_automatic_grid` and `restart_keeps_the_initial_tether_anchors` failed
      before the fix; fmt, clippy, all tests and the architecture check pass. The tether change is a behaviour
      change.
  - **Fixed in pull requests** (opened 2026-12-27; open when this was written):
    - Documentation only:
      - ucmd-engine#10: theory.md §5.4, §6.8, §15.1; the "spec 0.2.0 proposal" wording;
        the README; the bridge's tolerance text; the Suzuki–Yoshida order; dated notes in two validation reports.
      - ucmd-builder#9 and ucmd-analysis#24: READMEs, the
        lp57 comment, the units docstring.
      - This repo, #153: E2.5's rigid-dimer kinetic pressure is 5/3, not 2, N_mol k_BT/V; E2.7's
        noise wording, with notes on the PME grid and the water rung; R0's and R1's EC is LigParGen's, not Caleman's.
  - **Open for the author:**
    - Tasks RV-1 to RV-14 in tasks.toml, each with evidence and a recommendation.
    - `validation/e37-precision/REPORT.md` never existed, and the committed evidence is not enough to write it.
      `validation/nenepo-vv/REPORT.md` can be written from committed evidence (ucmd-engine a27fe36,
      `make_golden.py`, `golden.txt`, gate-e1.md §2) if wanted.

- **2026-12-23 — Set B of #105: DMC–DMC and EC–EC pairs agree with SAPT2+ within the band.**
  - **Result:** Σ E_M1 / Σ E_SAPT2+/aDZ over 12 pairs each: DMC 1.188 ± 0.099, EC (M1's Caleman EC) 0.803 ± 0.120. Both
    inside the band fixed before the run, so README §5's last row applies: pair energies do not explain the excess
    cohesion; look at many-body effects and structure (D5, R1 on neat EMC and DMC). Evidence:
    `studies/2026-12-22_m1-dmc-ec-pairs/README.md` §8 and `result.json`.
  - **Limits:** DMC's point estimate is above EMC's (1.15, D3), but its pairs scatter twice as much, so 12 pairs cannot
    resolve 19 %. For the record (no rule): linear carbonates on the overbinding side, EC on the underbinding side
    (ρ_DMC − ρ_EC = 0.38 ± 0.16).
  - **Parts:** all three carbonates, EC included, show D3's pattern (charges 29–64 % of elst + ind, LJ 4–7 kJ/mol too
    attractive), so the parts do not name a faulty term.
  - **Open for the author:** a second, larger DMC set (about 8 h CPU for 12 pairs; not queued), and whether the cluster's
    set B (LRZ-22) keeps its place.

- **2026-12-22 — D3 of #105: M1 overbinds EMC–EMC contact pairs.**
  - **Result:** over 12 pairs from M1's liquid, Σ E_M1 / Σ E_SAPT2+/aDZ = 1.154 ± 0.052, beyond the band fixed before the
    run (0.10 or 2 SE). SAPT2+/aDZ itself underbinds by up to about 8 %, so M1's share is 7–15 %, against 31–35 % in
    ΔH_vap. Evidence: `studies/2026-12-21_m1-emc-pairs-qm/README.md` §6 and `result.json`.
  - **Parts:** M1's charges give a third of SAPT's elst + ind; its LJ is 7 kJ/mol more attractive than exch + disp. Charge
    penetration keeps this from naming the LJ. Set B (EC as control, DMC): read 2026-12-23, entry above.
- **2026-12-22 — the open issues over the holidays (#73, #105, #117): prepared, nothing decided; what waits for the
  author on return (about 2026-12-27).** One agent per issue; none chose a parameter or changed a criterion.
  - **#105:** D3 has 6 of 12 SAPT2+ pairs (about 2 h each, no failure); set B's 48 QM jobs follow the last pair. The
    reports run by themselves at priority 1: D3 `a1e7`, `90bb` (early 12-23), set B `3778`, `99ca`, `cfcc`, `d085`,
    `b78f` (late 12-23). PR #139 adds set B's README §5 table (`pairs_setb.py table`).
    - The QM output lives only in the worktrees `UnitcellMD-wtff` and `UnitcellMD-wtsetb` until it is copied to the run
      folders; do not remove them before.
    - In `UnitcellMD-wtff`, `pairs_qm.py` has an uncommitted `--limit` patch, so the results name `113fd6d`, which does
      not contain the code that ran (the `qm` function is the same as on main).
  - **#73:** job `a50c` checked ready; it runs after `81c0` (about 12-23, 10 min), and `bb65` writes `summary.md` after
    it. PR #138 (summary script), draft PR #140 (outcome rows A–D with options and campaign cost, draft ADR 0029),
    draft PR #142 (P1, force deviation per particle; not submitted, beyond the 2026-12-19 approval).
  - **#117:** no queued job loses data. Only `81c0` lacks velocities (known); `ecbc` gives its T_com (about 12-24). C0
    and the M1 control run builds that write every output they ask for (A1 checked with a short CPU run). PR #143:
    `ucmd_queue.py preflight` (build and outputs per open job).
    - Until `81c0` ends, nobody changes `queue.toml` (a worker restart would stop it at resume). While A1 runs
      (into January), nobody pulls or rebuilds `ucmd-engine/`: A1 and `ecbc` run what is built there.
  - **Queue:** GPU full into January (C0 behind its gates, then the M1 control at p-1). CPU free from about 12-25
    apart from the LRZ and R1 jobs. The mail outlook now times commands by their twins and stated durations (#137).
    `soricel-pc` is off over Christmas.
  - **For the author on return:**
    1. #105: merge #139 and run `table`. If DMC overbinds while EC agrees, judge README §5's "mainly LJ / mainly
       Coulomb" row (no rule is fixed for "mainly").
    2. #73: read `summary.md`, pick a row in #140 (closes #73); P1 yes or no; merge #138.
    3. #117: `81c0` option A (recommended once `tcom.json` passes) or B (a new 100 ns, 43–71 GPU h); move
       `gpu-hip-mixed` to a pinned `aecf2c0` build (recommended; about 30 min CPU, 30 min GPU) or to `eb50e42`; merge
       #143.
    4. New queue work, each with a study README and criteria first: M1 neat DMC η and D at 25 °C (5–10 GPU h;
       references in the ledger); D4, salt-free EC:EMC 3:7 at 20 (and 10) °C (0.5–1 GPU day each; Logan 2018 in the
       ledger); EC–EC at SAPT2+(3)δMP2/aTZ at home (about 3 CPU days) only if the cluster run does not happen.

- **2026-12-22 — the engine is not the cause of M1's slow transport (D1 of #105, reading A).**
  - **Result:** neat EMC run again in plain OpenMM with the same model: D_OpenMM / D_ucmd = 1.018 ± 0.014, within 2 SE.
    Evidence: `studies/2026-12-21_emc-openmm-crosscheck/README.md` §8 and `result.json`. This is the reading the gate of
    the M1 control A1 waits for.
  - **D3 (EMC–EMC pairs against SAPT2+):** 4 of 12 pairs done, the rest queued one pair per job.
  - **Set B (F4):** 12 DMC and 12 EC pairs with M1 energies, seed 20261222 confirmed by the author; QM queued behind D3
    (PR #131).
  - **Next:** read D3, then set B; update the suspects in `docs/design/forcefield-iteration.md` §2.

- **2026-12-22 — the open issues of 2026-12-21 are decided. Decided (PyProgMo, 2026-12-21, and Claude Opus 5.5,
  `claude-opus-5-5`, 2026-12-22 under the author's delegation).**
  Every decision, its reason and what would change it: [delegated-2026-12-22.md](decisions/delegated-2026-12-22.md). It
  separates the author's three answers on D1 from what Claude chose under the delegation.
  - **D1 (#105):** reading A (entry above). The author's three answers that set it up (target 300.16 K, readings A/B/C
    with 10 %, priority 1) are Part A of the log; the M1 control's gate job read the same and started the control.
  - **Decided under the delegation:** ADR statuses, 0025 and 0023 accepted, 0020 item 2 amended (#125); the Li⁺
    SAPT(DFT) results are invalid, a Psi4 fault (#118, #126); a shared completion check for runs (#120, #127); the open
    points of #82 (ucmd-analysis#17, #129); V-1's analysis averages only runs with a passed T_com check, M1 at 25 °C is
    7.2 ± 1.4 mPa s (×2.55) (#119, #130); a backend refuses an output it cannot write (#117, ucmd-engine#9, #132).
  - **Spec:** 0.1.2, 0.1.3 and 0.2.1 are tagged (`spec-v0.2.1` at `ef1e288`); the CHANGELOG still calls them "not yet
    tagged".
  - **Waiting:** #73 for the GPU job `j20261219-145501-a50c`, queued behind the −20 °C run `81c0`; #105 for D3 (entry
    above); C0 and the M1 control run in the queue (entry of 2026-12-21).
  - **Open, the author's:**
    1. **Queue (#117):** move `gpu-hip-mixed` to `eb50e42` after `81c0` ends (recommended; steps in
       `tools/queue/docs/agents.md`), and choose option A or B for `81c0` (its study README). Until then the tags
       `gpu-hip-mixed` and `gpu-hip-double` drop requested velocities and forces.
    2. **Dang 1992** (J. Chem. Phys. 96, 6970, and the erratum 97, 1614) into `../Lit`: the source of R1's Li⁺ pairs that
       are not fitted; needed before POL-D6 and any R1 production run.
    3. **spec/CHANGELOG:** the "not yet tagged" lines (ADR 0018).
    4. **Queue token:** rotate it; ADR 0019 records no rotation.
    5. **CLAUDE.md:** the `tools/qm` row still says "validation"; with R1 it is also the QM source of the polarizable
       model's parameters (ADR 0027, POL-R1, read via `r1_params.json`).
    6. **Optional:** a comment on psi4/psi4#3681 with the Li⁺ numbers; and, after #130, rebuilding the local copy of the
       2026-12-20 summary.

- **2026-12-21 — GPU work queued for the holidays: the rest of C0 and the M1 control, each behind a gate job.**
  - **Author's go (2026-12-21):** C0 stages 1 and 2 may start without the author if arm L passes; the M1 control of
    set A1 may start once the engine check (#105 D1) passes. Both are decided by queue jobs, not by a session.
  - **C0:** arm L → `gate.py arm-l` → stage 1 → `gate.py density` → packages → stage 2. The gates apply README §4 and §5
    unchanged; anything but a clear pass exits non-zero and leaves the rest waiting.
  - **M1 control A1** (`studies/2026-12-21_gruber-m1-control-A1`): 1 M at -20, -5, 10, 25, 45 °C, 3 packings, NPT 3 ns,
    NVT 30 ns, Green–Kubo 6 × 1–2 ns per point, design §6. Its gate runs D1's `analyze.py` and passes only on
    reading A. Priority -1: it fills the GPU only when nothing else is ready. 7.5–12.8 GPU days.
  - **Together** about 15–23 GPU days behind the jobs already queued, into the first half of January.
- **2026-12-21 — force-field iteration: plan approved, torsions checked for the first time.**
  - **Approved by the author, F1–F4 as recommended:** [forcefield-iteration.md](design/forcefield-iteration.md) lists the variants, their
    scorecard against experiment, what QM can check, and five gates from cheap to expensive. It extends ADR 0027 and
    does not change it. In short: no fit to viscosity or conductivity; R1 is finished as designed, checked against the
    conformers and run on neat EMC and DMC before the electrolyte; DMC and EC pairs against QM follow D3 (issue #111).
  - **Result:** M1 misses the QM conformer gaps of EMC and DMC by 6 to 16 kJ/mol (limit 4.2, fixed before the run); mostly
    the C–O–C–O torsion term. R1 keeps that term. It probably does not explain the over-cohesion. Evidence:
    `studies/2026-12-21_m1-conformers-qm/README.md`; energies reproduced by `ucmd singlepoint` to 10⁻¹³ kJ/mol.
  - **Next:** D1 and D3 (#105) and C0, all in the queue.
- **2026-12-21 — a remote worker can work on a studies folder that is read-only apart from the results.**
  A client with write access to the whole studies folder could change scripts (`analyze.py`, `run.sh`) that
  are run later on the server. Now the study driver writes only `runs/`, `systems/` and `logs/` with
  `run --no-index`; `status --json` prints the index without writing it; the lock moved to `logs/driver.pid`
  (the old place is still honoured by the driver, `stop` and the dashboard). A worker with `write_index = false`
  uses both. How the server shares a study that way: `tools/queue/docs/connect.md`, step 4. Evidence: 3 new
  tests (`tools/study`: 41 passed, `tools/queue`: 107 passed). — next: the server-side share (machine set-up,
  not in the repo), then one test study on the second computer.
  - **First test on the second computer failed, fixed:** the driver copied a ready package with
    `shutil.copytree`, which also copies times and modes. On the NTFS share the files have a fixed
    owner, so the worker's own account may write data but not set times: the data was copied, then
    `copystat` failed (EPERM). The driver now copies only the contents (`copy_package`); a test
    simulates the refusal (`tools/study`: 42 passed). Engine and builder set no times or modes.
  - **Share test passed (2026-12-22):** job `j20261221-203504-e571` on the second computer (worker
    `soricel-pc`, engine c2cc427, `write_index = false`) ended `done` in 5 min. `thermo.tsv` is byte
    identical to the 2026-11-25 run (SHA-256 `cb64e0bd…a8210d6`); `study.toml` and `README.md` are
    unchanged and nothing outside `runs/`, `systems/` and `logs/` was written
    ([2026-12-21_soricel-share-test](../studies/2026-12-21_soricel-share-test/README.md)). The
    worker stays paused; a study is shared for a job and unshared after it (machine set-up, not in
    the repo).
- **2026-12-20 — queue: mail reports and a list of failed jobs (for the unattended Christmas run).**
  - **Mails:** a Notifications tab on the dashboard (address, on/off, test button). Each finished job sends a PDF report
    and a PDF outlook of how long CPU and GPU stay busy. The sender account is set up once on the server machine and
    kept outside the repository ([notifications.md](../tools/queue/docs/notifications.md), design §9a).
  - **Failed jobs** stay on "Failed, to look at" until a decision is recorded (`ucmd_queue.py failed`, `triage JOB
    ok|requeue|issue|close`); nothing is requeued automatically (design §9b, [agents.md](../tools/queue/docs/agents.md)).
  - **Decided on the failed jobs:** the GK runs T0_s1–s3 (2 M steps) and T25_s1–s3, T45_s1 are complete; the check in
    `run.sh` expected the last thermo row at `steps − 1`, but rows come every 3 steps (fixed). So item 5 of 2026-12-19
    is done: `j20261217-193041-2a38` ran on 2026-12-20. The SAPT DMC-DMC probe ran out of memory (18.4 GB asked, 14 GB
    allowed): closed, it becomes the first cluster job (HPC-0). 18 failures from before 2026-12-17 were closed without
    a new look.
  - **HPC-0:** EC-EC at SAPT2+(3)dMP2/aTZ took 21,512 s with 16 threads on 8 physical cores, about 48 core-h (736 basis
    functions, 12.9 GB), against about 40 core-h per dimer assumed in the compute request. Tasks HPC-0 to HPC-6 are now in `docs/tasks.toml`.
  - **Open, the author's:** after the merge, move the checkout the queue runs from to `main` at a quiet moment; the
    server already runs this code from its working tree.

- **2026-12-19 — the open issues are decided. Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).**
  Every decision, its reason and what would change it: [delegated-2026-12-19.md](decisions/delegated-2026-12-19.md). It
  separates what the author adopted from what Claude chose under the author's delegation.
  - **Decided:** #72 (campaign: only the anchor point is committed), #73 (Drude runs in HIP double; diagnosis started),
    #74 (start state of C1), #75 (ADR 0028, spec 0.2.1), #76 (R1 choices), #77 (C0 gate), #78 (queue starts at boot), #80
    (ADR 0027 accepted as amended), #82 (one IR intensity column), #10 and #11 (T5 and T6 superseded). #83 and #84 are
    done: the M1 replicate does not reproduce V-2's D of EMC (+6.0 %, 2.7 combined SE; the other three species agree).
  - **Engine of the `-pol` queue tags:** configured for ucmd-engine `eb50e42` (Drude NPT and pressure tensor). The bridge
    suite passes on it (128 tests). It takes effect at the next restart of the GPU worker.
  - **#73 diagnosis:** the CPU part is done. On OpenMM's CPU platform 99–100 % of the energy deviation is in PME direct space,
    not in our Thole kernels. Volume moves are within the limit set before the run; the forces of the relaxed
    configuration are not (6.4·10⁻⁴ against 2·10⁻⁴). The GPU part (`j20261219-145501-a50c`) decides for HIP mixed.
  - **Open, the author's:**
    1. **#79, the 87 unreadable files:** done 2026-12-21, all 87 rescued without a reboot (block below).
    2. **After the merge of #78:** copy the changed units again, `daemon-reload`, and restart the workers at a quiet
       moment. The same restart activates the new `-pol` engine.
    3. **Tag `spec-v0.2.1`** after the merge of ADR 0028 (ADR 0018: the author tags).
    4. **Review of R1** (POL-D6) once its parameters are complete.
    5. **The M1 viscosity analysis of 2026-12-16** (`j20261217-193041-2a38`) waits for jobs that are marked failed, so it
       will not start by itself. Runs of that study at 0, 25 and 45 °C ended with exit 0 but at step 999 999 of 1 000 000.
       Someone has to accept the missing step and submit the analysis again without `--after`. GRU-3 closes with it.
    6. **CLAUDE.md** calls `tools/qm` "validation only", but it becomes a parameter source with R1 (ADR 0027).
  - **Open, the work:**
    - R1: the r_CoM run (K_LJ of the solvent–PF₆⁻ pairs), the Li⁺ override fit, the diagnosis of the missed q′ and α
      bands, `r1_params.json`.
    - C0: arm L can be submitted now; stages 1 and 2 after the restart of the GPU worker.
    - L7: the cluster reference energies are being computed (`j20261219-145646-a1fd`, CPU).
    - #82: the VDOS subtracts each atom's block mean, although the note asks for the system's centre of mass only. Jo or the
      author decides. The remaining review points of A9 and A10 are in their design notes.
    - Jo's branches without a pull request: `jo/gru1-point-script` (the per-point script GRU-1 still needs),
      `jo/82-a9-a11-notes` (a design entry for A11, and an A9 update that touches the same lines as the A9 status of #82)
      and `jo/status-12-14` (a status entry that calls #72, #73 and #77 decided; today's entry replaces that point).
    - ADR numbers: 0027 and 0028 are taken. ADR 0023 and 0025 are still proposed.
    - Left over: temporary `tmp_pack` files in the data disk's git folders. Not touched; whether to delete them is the author's call, after the rescue.
  - **#79, result (2026-12-21): all 87 files rescued, no reboot.** Done by the author with Claude Code
    (Claude Opus 5.5, `claude-opus-5-5`).
    - **How:** kernel 6.12 was not needed. 8 files came from older zips (a deleted `studies.zip` of 2026-12-05 in the
      data disk's trash, and the zip in `send/`). The other 79 were read with `ntfscat --force` (ntfs-3g, user space)
      through a read-only loop device of the data disk, run as root by the author; nothing was written to the disk, and
      Windows' disk check was not run. `--force` only skips the refusal of a volume marked dirty.
    - **Checks, per file:** size equal to the list; every 4 KiB block outside the old unreadable ranges equal to the
      original (read under 7.3.4); no NUL bytes; every `thermo.tsv` line has the header's column count and the steps
      are evenly spaced (85 of 85); the zip copies also pass their CRC. 87 of 87 pass.
    - **Where:** `~/ucmd-runs/rescued/<path below Akkus>` with `SHA256SUMS` (87 lines). The scripts are in the machine's
      notes (`workstation-ops-notes/ntfscat_all.sh`, `ntfscat_verify.py`).
    - **Covered:** Gruber viscosity `2026-12-08_gruber-vc-viscosity-gk` s1–s3; V-1 (6 files); the Gruber 1 M NVT
      25 °C thermo files (5) and the probe without VC; the 646 MB water viscosity file; `engine-rerun` (9);
      both Psi4 logs. `ai1_s66.out` ends inside an SCF, as does the original: that Psi4 run never finished.
    - **Still true:** the originals on the data disk stay unreadable under 7.3.4, so an analysis has to read the
      rescued copy. New run output stays on ext4. `ntfscat` is the way to read such a file again.
    - **Now possible, none of it blocking:**
      - `2026-11-29_engine-rerun`: `compare.py` has no result yet; it can now run on the rescued originals instead of
        rerunning 9 runs. The engine has moved on since dea7ebd, so its value is lower than when it was planned.
      - `2026-12-08_gruber-vc-viscosity-gk`: all 9 segments can be analysed (the cited 6.4 ± 1.4 mPa·s used 3). It
        would be a second 25 °C set beside `2026-12-16_gruber-vc-viscosity-gk-T` (GRU-3), which stays the primary one.
      - Gruber 1 M NVT 25 °C: the thermo checks (T_com, energy, pressure) of s2, s3 and the `-b` runs can be made.
      - Every other study keeps the result it reported before 2026-12-11; nothing has to be rerun.

- **2026-12-12 — open branches integrated, Jo's work merged (author: "make good decisions that fit the project and push
  as much as possible, so we can merge into main and also merge Jo's work").**
  - **UnitcellMD:** AI-1c result (#68); POL-R1 monomer results (#69: VC, EC, DMC, PF₆⁻ minima, VC snapshots; EMC is
    partial, its job lost its container and is queued again as `35e8`, resuming from the file); the complete AI-1b
    table and the Gruber summary builder of 2026-12-08 (#71). Jo's nine branches (ADR ab-initio-first, design notes
    A9, A10, R5/R6, `tools/qm` polarizability, ζ, RESP, charges, dimers, LJ fit, `tools/ffcheck` R4 Li⁺ pair fit,
    session summary) are on `main` as `fea1831`; a sync pushed the integration branch there before its pull request.
    Jo's ADR is renumbered **0027** (#70), because 0024 is the ζ ADR.
  - **ucmd-engine:** POL-D3p is in. Jo's #7 was merged first (by the author), then #6 on top. Where they overlap #6's
    code is kept, because it also shifts the probe system's Thole/PME cutoffs. Jo's four tests pass against it (bridge 128).
    The missing validation report is written: `validation/pol-d3p-npt/REPORT.md` (GPU job `ce16`).
  - **ucmd-builder:** source `qm-pol` (#6 via #7, author). It ships no R1 parameters and refuses every molecule until
    `r1_params.json` exists.
  - **ucmd-analysis:** Jo's A9 (VDOS, IR), A10 (Raman) and A11 (D±) (#13; 140 tests).
  - **Not pushed, on purpose:** `claude/26-dang-li-original` (its history holds 625 MB trajectories; everything newer
    than `main` on it is in #71 or was older than `main`), personal queue notes, run data.
  - **Open for the author:**
    1. ADR 0027: sign-off and Q27.1–Q27.8.
    2. POL-D3p: the barostat moves a Drude particle with its core (rigid molecules), which the spec leaves open; the
       tensor in mixed precision is 5–14 bar off.
    3. scipy: `tools/ffcheck/test_li_pair_fit.py` needs it, `tools/oracle/requirements.txt` lacks it, so
       `tools/oracle/.venv/bin/python -m pytest tools/ffcheck` fails at collection.
    4. The design notes A9, A10 and R5/R6 are on `main` as Jo wrote them ("for review"); merging them approved nothing.

- **2026-12-11 (evening) — spec 0.2.0 approved; the queue runs again; some large run files cannot be read on kernel 7.3.4.**
  - **Author's decisions (2026-12-11):** spec 0.2.0 approved with ADR 0026 choice 8 changed (Drude particles start
    relaxed); K_LJ of PF₆⁻–PF₆⁻ "a reasonable scaling" → 1.0, our assumption; neat EC at 20 °C (a supercooled liquid:
    no experiment to compare with). The answers are in [design/polarizability.md](design/polarizability.md) §8.
  - **Machine:** since the reboot of 2026-12-11 15:08 the data disks use the new `ntfs` driver of kernel 7.3.4. Symlinks,
    venvs and file modes work, and `git fsck` of the four repositories finds nothing. **But large, heavily fragmented files
    give `Input/output error` over one contiguous region:** at least 17 `thermo.tsv` files of 20–650 MB, among them V-1's
    and the Gruber viscosity runs. The disk's error counter does not move, so the driver is the suspect, not the disk.
    Whether the same files read on 6.12 is not tested. Do not delete, rewrite or "repair" them.
  - **Consequence:** the Gruber viscosity analysis (job `ed34`) failed on it. Run output goes to the Linux disk for now:
    `studies/2026-12-08_m1-box-replicate` links to `~/ucmd-runs/`, and the GPU worker mounts that folder
    (`UCMD_OPENMM_MOUNTS`).
  - **2026-12-12, inventory:** every file of the workspace (195 000) was read: **87 fail**, 85 `thermo.tsv` of 1–646 MB
    and two Psi4 outputs, all written 2026-11-20 to 12-08 by appending; 85 of the 176 `thermo.tsv` above 1 MB. Git
    objects, study packages and systems, trajectories and checkpoints read in full. `filefrag` fails on exactly the
    unreadable files (likely cause: the driver cannot map heavily fragmented files). Affected among others: all three
    Gruber viscosity runs, six V-1 runs, the Gruber 1 M NVT thermo files. The list and a rescue script for a boot
    into 6.12 (`ntfs3`, not tested yet whether it reads them) are in the machine's disk notes, outside the repo.
    `tools/study/runs_on_ext4.sh` moves a study to `~/ucmd-runs` before its first run; the study driver now keeps
    `../` paths of a symlinked study (PR #62). The queue units are installed as systemd user units (enabled, start
    at the next boot; they wait for a writable data disk).
  - **Queue:** server and both workers restarted. The M1 replicate (`183d`) continues from its checkpoint; HIP on the new
    kernel passes the conformance check (energy 1.4·10⁻⁷, forces 7.4·10⁻⁶).

- **2026-12-11 — Iteration 2: the first six agent tasks are done, all as open pull requests; nothing is merged.**

  | task | pull request | evidence | waits for |
  |---|---|---|---|
  | D1 spec 0.2.0 | UnitcellMD #59 | 113 validator tests, CI green | author: ADR 0026, eight choices |
  | D2 builder `opls-pol` | ucmd-builder #5 | 244 tests, CI green; the 7036-atom box validates | #59 tagged, then its pins; author: PF₆⁻–PF₆⁻ K_LJ |
  | D3 bridge | ucmd-engine #5 | 109 tests, CI green; Li–EC against M4-0 to 10⁻¹⁴ | #59; GPU timing job (queue down) |
  | D3e Rust forces | ucmd-engine #4 | 178 tests, CI green; bridge and engine agree to 2·10⁻⁹ in energy (an earlier bridge commit, Reference platform) | #59 |
  | D6 R1 design | UnitcellMD #57 | design only | author: Q1–Q8 of the design |
  | POL-T reference data | UnitcellMD #58 | 20 tests | author: T4 and T5 bands, EC temperature |

  - **Not yet possible:** viscosity (T2), because the bridge refuses the pressure tensor for Drude packages. **Untested:**
    NPT (T1 and the D4 gate need it), every GPU platform, mixed precision. New task POL-D3p covers the first two.
  - **Drude particles must not start on their cores:** the 7036-atom box went NaN at step 22 (the 1 K Nosé–Hoover chain,
    not the model). The bridge relaxes them first; choice 8 of ADR 0026 has to change.
  - **Plan corrected** (polarizability.md §3): the spring is K_D d², not ½ K_D d²; Li⁺ has a Drude particle.
  - **Reference gaps** (POL-T): no D₊, D₋ for EC:EMC 3:7 (T6), no ε for EMC (T8), η only at 0 and 1 mol/kg (T2).
  - **Machine:** after the reboot of 2026-12-10 the data disks are mounted as fuseblk, so every venv on them is broken; the
    queue server and workers are down (port 8765 is taken by another program). Both wait for the author.

- **2026-12-09 — Iteration 2 planned: a polarizable model against the measurable set (author: "add polarizability to
  the force field, recalibrate the force field and re-run the dynamics … reproduce … the measurable quantities").**
  Plan: [design/polarizability.md](design/polarizability.md), **approved the same day** ("I take your recommendations";
  answers in its §8, Q4 and Q6 recorded as the plan proposes). Implementation starts with D1–D3 and D6.
  - **Why:** M1 misses η ×4.2 and κ at 41 % (with ζ = 0.75), and SC-7's solve found no EMC LJ scaling for ρ and ΔH_vap
    together (s_σ 0.972, outside the map).
  - **Model:** OPLS&Pol's form, which is also AI-2 §2.1: LJ with pair scaling, Drude on heavy atoms, Thole, Li⁺
    damping, ions at ±1, dual Nosé–Hoover.
  - **Parameters:** R0 published OPLS&Pol (the reproduction step) → R1 recalibrated from our own monomer and Li⁺ QM
    (covers VC, PC) → R2 AI-2. The M1 model stays as the control arm.
  - **Targets T1–T8** with proposed bands: ρ, η, κ (Onsager, ions at ±1), t₊, TDF, D, neat ρ/ΔH_vap/η, ε, over c and T.
  - **Steps:** D0 approval → D1 spec v0.2.0 → D2 builder `opls-pol` and D3 bridge + reference forces → D4 neat reproduction
    gate → D5 1 M box → D6 R1 → D7 campaign. Tasks POL-D0…D6 in [tasks.toml](tasks.toml).
  - **Open for the author:** Q1–Q8 in the plan.
  - The earlier α-for-Raman plan is kept as [design/polarizability-property.md](design/polarizability-property.md) (Part B).
  - **Also today:**
    - all open PRs were merged (#48–#54; #53 and #54 brought the S0 decision and the SC-7 results from local branches);
    - the workers were not restarted (author).

- **2026-12-09 — AI-1b decided: no SAPT(DFT) variant passes gate 2; the fitting level for AI-2 is
  SAPT2+(3)δMP2/aTZ, no longer provisional.** [tools/qm/README.md](../tools/qm/README.md), AI-1b, "Outcome".
  - At aTZ, S66-20 is +1.20 to +1.41 kcal/mol off (band 0.50) and Li⁺ EC +1.13 to +1.18 (band 1.05); aDZ fails
    more. SAPT(DFT) underbinds throughout, and the deviation halves from aDZ to aTZ.
  - The verdict cannot change: jobs 62bd (S66-44) and 22c0 (Li⁺ DMC aTZ, EMC, PC) only complete the table.
  - IPs: the focal-point variants passed their checks (fp 0.00092, fp-vdz 0.0022 hartree; bound 0.004). The
    N-methylacetamide IP (S66-4) takes 6.5 min with fp-vdz instead of 10.8 h.
  - Li⁺ job a557 hit an intermittent SVD failure in Psi4's SAPT(DFT) dispersion for bare Li⁺; the same input
    succeeded on a rerun. A failed level is now run once more and the retry recorded.
  - *(Corrected 2026-12-22, #118, #126: the Li⁺ numbers above are invalid; Psi4's SAPT(DFT) dispersion collapses for bare
    Li⁺ (psi4/psi4#3681). The verdict stands on S66-20 alone at aTZ, and S66-44 overbinds there, so "underbinds
    throughout" is withdrawn. A failed level is no longer retried: the result is flagged and the job stops.
    [tools/qm/README.md](../tools/qm/README.md), AI-1b.)*

- **2026-12-08 — AI-1c done: SAPT2+(3)δMP2 passes gate 2 against the core-consistent reference.**
  [tools/qm/README.md](../tools/qm/README.md), AI-1c, Result.
  - `cbs-cv` (Li 1s correlated) lies 1.21–1.28 kcal/mol below `cbs` on all four Li⁺ systems (job `…-f011`).
  - Judged against it, SAPT2+(3)δMP2/aug-cc-pVTZ passes: largest deviation −0.46 kcal/mol (Li-PC, band 1.08),
    EC − DMC −0.37 (limit 0.5). SAPT0, sSAPT0 and SAPT2+ fail.
  - **The fitting level is not final.** AI-1b's rule picks a cheaper SAPT(DFT) variant if one passes. Its jobs are
    unitcellmd-48's focal-point runs (`0e9d` → `62bd` → `d8e5`).
    *(2026-12-09: AI-1b decided, no variant passes; SAPT2+(3)δMP2/aTZ is final, entry above.)*
  - **Bug fixed:** the report named AI-1's level as soon as `cbs-cv` existed, with AI-1b only partly run. It now says
    "pending" until every system has both SAPT(DFT) runs (test added).

- **2026-12-08 — S0 decided, NaCl cancelled, SC-7 confirmation chained, Gates B1a/B2a closed (author: "cancel the NaCl
  runs, make the decisions to integrate S0 into the project. Run the EMC refit again and finish 4").** Decisions in
  [decisions/delegated-2026-12-08-s0.md](decisions/delegated-2026-12-08-s0.md), open to overrule.
  - **S0:** the interaction-group run (`e732`) puts SAPT-FF + Drude at 5.24× LJ (groups 6.97×), above the 4× rule.
    AI-2's model is therefore **LJ + Drude** (2.31×, about 99 ns/day for the 1 M box), with C6 and C12 fitted to
    separate SAPT components, QM-fitted Li⁺ pair overrides and the Li⁺–Drude damping term
    ([design/AI-2](design/AI-2-qm-derived-force-field.md) §2.1). The complete model is timed again before S3 (≤ 4×). The
    spec extension shrinks to Drude sites. QM level: SAPT2+(3)δMP2/aTZ (AI-1b decided 2026-12-09, above).
  - **NaCl (A1.7 target 2) cancelled:** nothing was queued; the stopped run is marked `failed` locally (reason: cancelled)
    so that the study driver never continues it. Data kept.
  - **SC-7:** step 1b runs (`39e3` GPU, `245d` CPU), the solve is chained (`8cb2`), and the three-seed confirmation is
    now chained after it (`j20261208-092006-471d`, `chain_confirm.sh`, rule in the step-1a README "Confirmation", fixed
    before the solve). It submits runs only on a candidate.
  - **Gates B1a and B2a closed formally;** the leftover spec question is task SPEC-B2a (author).
  - Branch `claude/s0-decision-gates-nacl`, merged 2026-12-09. The confirmation scripts and study plans are also copied into
    the root tree as untracked files, because the queued jobs run from there.

- **2026-12-08 — AI-1b: focal-point IPs instead of days of CCSD(T)/aTZ (author: "find smarter solutions … results in
  hours").** [tools/qm/README.md](../tools/qm/README.md), AI-1b, "Faster IPs".
  - The IPs for the GRAC shift, not SAPT(DFT), set the cost: 10.8 h for N-methylacetamide, about 8 days for pentane, a
    week more for the Li⁺ solvents. The result needs them to about 0.1 eV.
  - New IPs: CCSD(T)/aDZ + MP2 basis increment to aTZ. Gated by `ip-check` against every direct IP (≤ 0.004 hartree,
    fixed before the check). Smoke test, water: +0.00016 hartree in 6 s.
  - Queued at p2: check `0e9d` → S66 `62bd` → Li⁺ `d8e5`, a few hours in all. **The author cancels `ee8a` and `7779`**
    (the agent's cancel was refused by the permission check); then SC-7's `9bc9` runs first and the GPU gets step 1b.

- **2026-12-08 — open branches integrated (author: "a good point to commit and merge open branches").**
  - Merged into `main` with `--no-ff`: `claude/26-ai1b-s0-followup` (AI-1b IP fix, S0 follow-up; was only on the
    local `main`), `claude/sc7-solve` (SC-7 solve, chained after step 1b), `claude/ccsdt-summary-2026-12-07`,
    `claude/publication-roadmap`. Plus `tools/abinitio/results/s0_cost_hip_ig.json`, which the S0 README already
    names and which was only in the root tree. SC-7 tests (19) and the tool tests pass.
  - **Not merged: `claude/26-dang-li-original`,** the branch of the root checkout. Session `overnight-gruber` works on it
    tonight (Gruber question), its queued jobs read study files there, and it carries run outputs up to 0.6 GB per
    file. Its remaining text (Gruber results, summary_260412, AI-1 notes) comes to `main` path by path when that
    session ends, never by merging the branch. Note: it has its own `decisions/delegated-2026-12-08.md`, a different
    file from the one on `main`; it needs another name when it comes over.
  - The root's uncommitted SC-7 files are identical to what `main` now has. The step-1b `study.toml` files there are
    written by SC-7's chain and stay with it.
  - GPU hang guard (`~/.cache/ucmd-overnight/gpu-telemetry.sh`) restarted 2026-12-08 at the author's request.

- **2026-12-08 — V-6's two findings fixed (author: "make informed decisions to fix the issues"; decisions D1–D2 in
  [decisions/delegated-2026-12-08.md](decisions/delegated-2026-12-08.md)).** Merged with PR #41.
  - **ADR 0020 item 5 corrected in place:** the 1 fs D bias for +3.4 K is +8 to +13 % (Ea 16–25 kJ/mol), not +6 to
    +9 % (that is the factor for 2.55 K). Copies corrected in the V-3 README, trial T3 and `tasks.toml`. No decision
    changes.
  - **Logan 2018 (A21) η checked against the paper:** all nine ledger values match Tables I–V as printed (2 %
    uncertainty). `checked_vor: true`. V-1's η ×4.2 stands. Lehnert's fit is 5–8 % above the tables, and the cause is
    on their side (they fit A3350's figures).

- **2026-12-07 — CCSD(T) summary (author: "did the CCSD(T) computations lead to any new results? … a summary with date
  and CCSDT in the name").** [research/summary_2026-12-07_CCSDT/](research/summary_2026-12-07_CCSDT/summary_2026-12-07_CCSDT.md),
  generated by its `build.py` from the AI-1 result files. AI-1c's `cbs-cv` job (`f011`) is done, and its result file is
  committed with the summary.
  - S66 reproduced within 0.003 kcal/mol. Li⁺ `cbs-cv`: EC −52.64, PC −53.93, EMC −46.35, DMC −45.52 kcal/mol; EC − EMC
    −6.29, so MP2's selectivity holds at CCSD(T).
  - SAPT2+(3)δMP2/aTZ passes gate 2 against `cbs-cv`; provisional until AI-1b (SAPT(DFT), jobs `ee8a`, `7779`) is in.
    AI-1 stays with session `unitcellmd-ai`; the summary decides nothing.

- **2026-12-08 — the roadmap to the first paper is public: [docs/publication/](publication/README.md)** (author: "summarize
  this … so other agents can also read the road map or work on it in smaller steps").
  - Steps PUB-0.1 … PUB-5 with gates G0–G4, the G0 options (A diagnosis, B error map, C fixed model), the inventory and the
    novelty check.
  - Open for agents now: `PUB-0.2b` (novelty, full texts) and `PUB-1.4` (ledger). Author: `PUB-0.3` (coordination before
    anything is published), then G0.
  - The Landesfeind 2019 scope (κ, t₊, TDF, D±, ρ, η over c and T) stays (PLAN.md A2).

- **2026-12-07 — trial T3 decided: rule 2 (author: "go ahead"; #8 closed).** Result section in
  [trials/T3-density-protocol.md](research/trials/T3-density-protocol.md), numbers in `trials/T3/t3_result.json`.
  - **Arm (b)** (3 NVT runs at 1.1817 g/cm³) against **arm (a)** (V-2 1x, 1.1941 g/cm³):
    - D up: Li⁺ +25.6 % (4.0σ), EC +23.4 % (7.3σ), EMC +25.0 % (5.1σ). PF₆⁻ +6.3 % (1.1σ, not resolved).
    - V-2's check window gives the same three.
    - Pressure −227 ± 4 bar, against −1 ± 10 (predicted "of order −100").
    - Li⁺ first shell unchanged.
  - **Rule 2:** the density error is a force-field defect for transport. It is fixed on the fit side by M2, i.e. SC-7,
    which is already next after T4, so no new task. Production stays at the model's own density.
  - **Sensitivity:** d ln D / d ln ρ ≈ −21. The reference's ±0.6 % is worth about ±13 % in D.
  - **Settled with the confirmation** ([SC-7 design §8](design/SC-7-emc-refit.md)):
    - the refit model's 1 M NPT density against 1.1817 becomes a fifth held-out check;
    - SC-7's 1.5 % solvent criterion stays, because the mixture also carries EC's own error;
    - transport results of a refit model carry a D range of 21 × |Δρ/ρ|, never a correction.

- **2026-12-09 — A1.5 Q2 closed: the Green–Kubo window 5–10 ps holds in a 1 ns NVT run**
  ([study README §9](../studies/2026-12-07_sc2-a15-gk-velocities/README.md), `result/sc2_a15_long.json`; rule fixed
  in §8 before the run).
  - **C3:** drifts in the window are inside 2 SEM: L₊₊ −3.1 ± 1.6, L₋₋ +0.8 ± 3.8, L₊₋ −2.0 ± 1.1 (10³⁶ (J m s)⁻¹).
    The 205 ps segment's L₋₋ drift was noise.
  - **C2: pass,** but GK − Einstein for L₊₊ is −1.33 ± 0.36 (9 %, 3.7 SEM), admitted by the bound's 2 % term. The same
    sign showed in the 205 ps NVT segment. **Open for the author:** a 1 ns NVE segment (about 70 min GPU) would show
    whether the thermostat causes it. It matters only if Green–Kubo becomes a production estimator.
  - **C6:** a 40 fs frame interval inflates L₊₊ 7.2-fold; 10 fs (−2.8 % at 20 fs) stays.
  - Run: 1 ns in 67 min (21.9 ns/day at a frame every 10 fs), 17 GB.

- **2026-12-08 — SC-2 done: the bridge's velocities pass the label check on HIP; A1.5 Q2's Green–Kubo agrees with
  Einstein** ([study README §7](../studies/2026-12-07_sc2-a15-gk-velocities/README.md), `result/sc2_a15.json`;
  criteria fixed 2026-12-07 before the runs).
  - **C1 (SC-2):** stored centre-of-mass velocities against the central difference of positions, every molecule and
    frame: RMS residual Li⁺ 0.029 (the integrator's own error), others 0.003–0.006; none above one thermal speed. Pass
    in NVT (HIP mixed) and NVE (HIP double).
  - **C2 (A1.5):** GK − Einstein over the same window within 1.9 SEM for L₊₊, L₋₋, κ, t₊ (pass). **C4:** NVT and NVE
    agree (thermostat does not change the current correlation at τ 0.1 ps).
  - **C3:** the fixed 5–10 ps window is flat in NVE but not in NVT (L₊₊, L₋₋ at 2.5 SEM, opposite signs). By the
    pre-set rule a longer NVT segment follows: 1 ns, frames every 10 fs (C6: ≤ 1.1 % effect), same window, planned
    in README §8 before it runs; two GPU jobs at p0 behind the queued work, then the analysis.
  - Output, not the GPU, sets the speed at a frame every 5 fs: 7.7–9.8 ns/day against about 110.
  - The `gpu-hip-double` worker profile pointed to the removed `ucmd-engine-constraints`; it now uses the scan's bridge
    (machine config, outside git; backup kept).

- **2026-12-07 — the S6 / T5 charge-scaling plan approved and fixed; runs not submitted (they wait for M2).**
  - Reading of the approval: the plan (arms ζ_ECC = 0.721 and ζ = 0.75; 3 replicas × 30 ns; pass criteria κ ±15 %
    of 0.84 S/m and κ maximum ±0.2 M), written in [trials/T5](research/trials/T5-charge-scaling.md) and the S6 row of
    [forcefield-strategy.md](research/forcefield-strategy.md).
  - **Why not submitted:** T4 decided M2 (SC-7) comes first; the strategy's S5/S6 order and principle 2 say the ζ test
    is a last resort on the chosen model. Release: when SC-7 has a passing refit and V-1 has been run again on it.
  - ADR 0024 **accepted** by the author on 2026-12-07 ("accept and merge"), together with PR #40.

- **2026-12-07 — M3-zeta (issue #27) merged and documented (author: "push and merge into main"; "make good decisions … keeping the documentation up to date").**
  - **Result:** ζ_ECC = 0.721 at 25 °C for EC:EMC 3:7 w:w and EC:DMC:EMC 30:35:35 vol % (Lorentz–Lorenz; linear n² within 0.0001), against Lehnert's fitted 0.75. Note [research/zeta-ecc.md](research/zeta-ecc.md); script and 9 tests in `research/zeta-ecc/`; PR #34 merged; task `M3-zeta` done in [tasks.toml](tasks.toml).
  - **Decisions:** index n_D at 589 nm; Lorentz–Lorenz mixing with linear as check; EC at 25 °C is supercooled (melts near 36 °C), so its index is an estimate (1.4258 from the 45 °C ledger value and the DMC slope). Written as [ADR 0024](decisions/0024-zeta-from-refractive-index.md), **accepted** 2026-12-07.
  - **Not decided:** the ζ value of any run; the 1 M κ sensitivity run (strategy S6, about 40 GPU h, needs the author's approval and the queue).
  - **Open:** primary EC n_D at 25 °C (not found in four searches); the two NIST EC points at 313–323 K are listed on the static page but not readable there; a dispersion-based index (Sellmeier over the visible) is not done.
  - **Cross-check (2026-12-07):** Leontyev & Stuchebrukhov 2011, read in `../Lit`, give ε_el = n² and 1.7–2.2 for organic materials; the mixture's 1.92 is inside it (ledger `leontyev2011_eps_el_organic_range`).
  - **Strategy:** [forcefield-strategy.md](research/forcefield-strategy.md) M3 row and §8 step 1 now point to the result.

- **2026-12-07 — V-6 done: the successor of the 26 November summary answers Jo's feedback** (author: "continue as far as
  u can"). [research/summary_261207/](research/summary_261207/README.md); PDF built locally, not sent (decision 12).
  - **All 15 points of Jo's sections 1–5 answered:** 14 corrected and 1 kept with a reason (t₊: no pass band tighter
    than ±0.1). `build.py` checks each quoted old text verbatim against the 26 November page, which it renders from
    its own template and the same sources. Every new number comes from V-1 to V-4, `check.json` or the SI's measured
    points (`landesfeind-density/fig_s1_points.json`, new).
  - **What changes in the picture:**
    - M1 has a collective κ: 0.35 ± 0.05 S/m, 41 % of measured.
    - The box (+6 to +17 %) and the 1 fs bias (−8 to −13 %) nearly cancel on κ_NE.
    - κ/κ_NE = 0.66, so "the gap is in the mobilities" is withdrawn.
    - At 3 M the model is −1.7 % against the SI's measured point, not −2.0 % against the line.
    - ζ* at 1 M is 0.92.
  - **For the author:**
    - ADR 0020 item 5 gave "D +6 to +9 %" for the +3.4 K. That range follows from Jo's 2.55 K; +3.4 K gives +8 to
      +13 % (E_a 16–25 kJ/mol). Corrected 2026-12-08 (entry above).
    - The Logan 2018 η transcription behind V-1's ratio: checked 2026-12-08, it matches (entry above).

- **2026-12-07 — the Gruber chain finished; SC-7 step 1a started; local work integrated (author: "make the decisions with
  the scope of the project in mind and keep the documentation up to date").** Decisions N1–N11:
  [decisions/delegated-2026-12-07.md](decisions/delegated-2026-12-07.md).
  - **Gruber EC:DMC:EMC + VC, 1 M, 25 °C: complete** ([study README §7](../studies/2026-12-03_gruber-ecdmcemc-vc-25C/README.md)).
    - ρ +0.05 %; κ 0.545 ± 0.071 S/m, −51 %, over six 20 ns segments; the Stefan–Maxwell 1/Đ are not resolved.
    - The summary `research/summary_260412/build.py` states the Yeh–Hummer correction as an upper bound, given V-1's η ×4.2.
    - A viscosity run of this mix is deferred until after SC-7 (N9).
  - **SC-7 step 1a running** (M2, next after T4): `studies/2026-12-07_sc7-step1a` (3 liquids, GPU) and `…-gas` (9 runs,
    CPU), s_ε 1.00/0.85/0.70 at s_σ 1.00. These are map points, not parameters. The gas runs are done; the liquids end
    about 21:35.
    - Step 1b follows automatically by a rule fixed before the result (N12; job `9bc9`): s_σ 0.98 at the ΔH_vap
      crossing, or a stop if the crossing is outside the map or the map is non-linear.
    - The solve (design §4 item 3) is computed after step 1b by a rule also fixed in advance (N13; `solve.py`, README
      "Solve"). It gives a candidate inside the map, or the next map point, and starts no run.
    - The three-seed confirmation is not automated; the candidate goes to the author.
  - **#27 merged** (PR #34): ζ_ECC = 0.721 ± 0.001 against the fitted 0.75. The S6 / T5 plan was approved later the
    same day; its runs wait for M2 (entry above).
  - **#26 done:** Q-A0.4 was answered "yes" on 2026-12-05; the Dang 1992 reading arrives with the integration (N11).
  - **Integration (N11):** 14 unpushed commits of 12-03…07 are replayed onto main without about 2 GB of run outputs. New
    `.gitignore` rules keep such outputs out. Sessions on `claude/26-dang-li-original` should continue from `main`.
  - **Withdrawn:** a resubmission of the NaCl run (N8). The author had put it on hold the same day; it was cancelled
    before it ran.
  - **Open for others:** Psi4 jobs 2826 and a46b failed (DF-CCSD not converged in 50 iterations). 6c23, which waited
    on a46b, was cancelled later that day ([board decisions](decisions/delegated-2026-12-07-board.md) D5). Fixing the
    convergence and resubmitting all three is left to session `unitcellmd-ai` (AI-1). Also open: the Raman design
    (parked until SC-7) and the queue token (rotate).
  - **Task file made consistent (follow-up):** AI-0 done (acceptance checked: 6 tests, generated table). SC-7
    `claimed`, no longer `blocked`, since step 1a is queued. AI-1's `waits_for` names the failed and cancelled jobs.

- **2026-12-07 — trials T3–T6 (issues #8–#11; author: "try to resolve the trials 3-6 and merge them").** Author's
  answers: T4 confirmed; T3 with Jo's saving; T5 and T6 keep their order.
  - **T4 decided (#9 closed):** cause (a), the solvent is too viscous (V-1: η ×2.8 pure EMC, ×4.2 1 M, both
    outside the 25 % margin at 2 SD); next M2 (SC-7), then V-1 again. Result section in `trials/T4-slow-ions.md`.
  - **T3, Amendment 2, before any arm (b) run:**
    - V-2's three 1x NVT runs are arm (a);
    - arm (b) is the same packings at 1.1817 g/cm³, protocol unchanged (Nosé–Hoover at T₀ in both arms, so ADR
      0020's +3.4 K cancels);
    - rule 2 fires if any species' D moves by more than 2 combined SE.
    - Study `studies/2026-12-07_t3-density-nvt` (3 GPU runs, about 6.5 h); analysis `trials/T3/t3_analyze.py`
      (3 tests); `tools/study/package_from_run.py --density-g-cm3` (2 tests).
  - **T5, T6:** not run; status comments on #10 and #11.
    - T5 needs a model that passes T4, so M2 comes first.
    - T6's ωB97M-V single points stay off until the author decides (sensitivity scan: side result).
  - **Next:** T3 arm (b) runs, then `t3_analyze.py` and the author's confirmation on #8 (analysed: entry above).

- **2026-12-07 — task board sorted, five decisions under delegation** (author: "1 to 5 make the decisions with the
  scope of the project in mind"). Record: [delegated-2026-12-07-board.md](decisions/delegated-2026-12-07-board.md).
  It builds on the same day's `delegated-2026-12-07.md` (N1–N10, another session, not yet committed) and reverses
  none of it.
  - **D1:** #35 merged. V-1 and V-2 are done (results merged in #29), and V-6 is released.
  - **D2:** SC-2's HIP label check and the A1.5 Q2 Green–Kubo table are now one study,
    `studies/2026-12-07_sc2-a15-gk-velocities`.
    - Two 225 ps segments: NVT in mixed precision, NVE in double.
    - The engine is pinned to engine main.
    - Criteria C1–C6 were fixed before the runs; 4 tests pass.
    - Queued at p4, directly after T3: about 1 GPU h, then the analysis on the CPU.
  - **D3:** SC-9 is blocked. The supplier density is not accepted as its criterion; the next step is the full text
    of Choi & Joncich 1971 (the author's library access). No GPU run until then.
  - **D4:** SC-7 stays resumed (N7, step 1a queued at p3). IM-A0 A0.3 stays on hold until SC-7 has its EMC.
  - **D5:** the stuck AI-1c job `…-6c23` is cancelled: its predecessor had failed on DF-CCSD convergence. The fix
    and the resubmission belong to AI-1's owner.
  - **Found:** the queue's `gpu-hip-double` profile points to a removed worktree; GPU telemetry is stale. Both are
    machine settings for the author.

- **2026-12-06 — task issues #22, #23, #24 worked (author: "go through the issues and add solutions to resolve them").**
  Each on its own branch from `main`, as one pull request; none merged. #26 and #27 were left to the sessions that hold
  them (unpushed work on `claude/26-dang-li-original` and `claude/27-m3-zeta-literature`); the trial issues #8–#11 are
  discussions for the author.
  - **#24 → PR #29 (documentation):** Result sections in the V-1 and V-2 study READMEs, every number from
    `result/viscosity.json` and `docs/research/finite-size/v2.json`, with the producing queue command.
    - V-1 validity conditions: 1, 3 and 4 held. Condition 2 failed at 4 fs, so the runs sampled every 2 fs (§3a).
    - V-2 readings: R1 unresolved (η > 9.0 mPa s), R2 not held (χ² 16.6), R5 no size dependence of κ, R6 held.
    - Gaps: V-2's R3 (the 2× residual) is not computed by `analyze.py`. V-1 ran without `--transport`, so the
      corrected D and κ of its §5 are not in the JSON.
  - **#23 → PR #30 (second reading of the OPLS&Pol SI figures, 600 dpi):** every value of SI Figs. 2, 5 and 6b is
    confirmed, so `lj.json` and the ledger are unchanged.
    - **SI Fig. 1 settles the EMC labels, and it shows an error:** the two methyl H labels in `label_atoms` were
      swapped (H43 belongs on the O-CH₃, H42 on the ethyl CH₃; q' 0.0772 against 0.0711 e). Corrected; 33 ffcheck
      tests pass.
    - EMC E_bind with the paper's q' moves by +0.16 to +0.19 kcal/mol: line (4) −44.40 → −44.23, and EC − EMC
      −12.27 → −12.44 (`tools/ffcheck/results/li_binding_drude_2026-12-06.json`). The M4-0 outcome (partial, not a
      pass) is unchanged.
    - **Open for the author:** the fixed-charge EMC dipole moves from 0.92 to 0.63 D, against the paper's 0.98 ± 0.29
      (SI Table 9). The figure was followed; the tension is recorded in `docs/research/opls-pol/second-reading.md`.
    - Stale by that 0.2 kcal/mol once #30 is merged: the 2026-12-04 M4-0 entry below (−44.4, −12.3) and lines 19–20
      of `design/IM-A0-li-lj-and-charges.md` (left alone: the #26 session edits that file).
  - **#22 → PR #31 (SC-9 VC literature):**
    - ΔH_vap: ledger entry `nist_webbook_vc_dhvap`, secondary (`checked_vor: false`). It holds 41.3 ± 2.1 kJ/mol from
      vapor pressures at 308–400 K (Choi and Joncich 1971) and 46.9 at 323 K (Stephenson and Malanowski 1987), both
      read in the NIST WebBook. No value exists at 298 K.
    - Density: no peer-reviewed or evaluated measurement of neat VC found. The supplier values (1.355 g/mL at 25 °C,
      1.36 at 20 °C) are noted in `research/vc-neat-liquid.md` and not entered.
    - So SC-9's 2 % density criterion has no measured value to apply to. Using the vendor band is the author's call.
    - The 1971 paper (ACS), the ECHA dossier and DETHERM refuse automated access; the paper in `../Lit` would allow a
      `checked_vor` entry.
  - **Git (same session):** `git fsck` reported the empty tree `4b825dc…` missing in all four repos. It was referenced
    only by reflog entries of an empty root commit removed in the 2026-11-12 rebase. Written with
    `git mktree </dev/null`; fsck is clean in all repos and worktrees, and no history was rewritten.
  - **ucmd-analysis #8 → ucmd-analysis PR #11 (A8.2, A8.3):**
    - A8.2: a synthetic trajectory with prescribed Đ, n = 3 and 4. L is built by an independent route (the friction
      balance solved as a response problem), with correlated OU collective velocities. `stefan_maxwell` recovers every
      Đ_ij and 1/Đ_ij within 3 block errors.
    - A8.3: new `stefan_maxwell_green_kubo()` gives the Green–Kubo L_ij of all species, next to the Einstein form over
      the same lags. Both forms meet the A1.5 criterion for every L_ij, and they differ by at most 0.13 % (limit 1 %).
    - 78 tests pass, ruff check and format are clean, no new dependency.
    - Margin: the largest A8.2 deviation is 2.7 SEM with 5 blocks (4 degrees of freedom), so another seed could fail
      a check by chance. Criteria and seeds were fixed before the run; more blocks or a longer run is the author's
      call.
  - **Not taken:** the `needs-design` and `blocked` task issues (ucmd-analysis #1–#3, #9, #10; ucmd-builder #4) wait for
    designs or decisions by the author.

- **2026-12-05 — IM-A0.1, the Li⁺ (σ, ε) sensitivity map (issue #25; author answered Q-A0.4 "yes").** Gas phase, our
  charges and solvent LJ, only the Li⁺ LJ varied: σ 0.12–0.30 nm × ε 0.002–0.8 kJ/mol (16 log steps), q_Li = 1 and 0.75,
  EC (M1), EMC, DMC (M0); 1824 points in 4 CPU minutes. Li–O = 1.76 ± 0.02 Å is a narrow line, set by √ε σ⁶ (the Li–O
  repulsion coefficient); the paper's Li⁺ lies on it, JJ06 does not. Along the line EC − EMC stays at −0.15 kcal/mol
  (q_Li = 1; −0.20 at 0.75) against −6.24 (MP2), and no grid point reaches −6.24: the Li⁺ LJ cannot supply the EC/EMC
  discrimination with our charges. No parameter chosen. Evidence: `tools/ffcheck/README.md` section A0.1,
  `tools/ffcheck/results/li_lj_map_2026-12-05.{json,png}`; 33 ffcheck tests pass (the four cited corners reproduce the
  README table to the printed digit), ruff clean. Next: A0.3 (liquid, GPU) stays with the author.

- **2026-12-04 — engine branches merged and cleaned up (author: "continue as suggested", then "push if the tests pass").**
  ucmd-engine `main` now contains `theory-and-fixes` (docs/theory.md, constrained-Langevin heat bookkeeping, start
  temperature, i-PI server rewrite, ADR 0023) and `v1-bridge-pressure-tensor` (bridge pressure tensor from strain finite
  differences; its water Green–Kubo check was still pending when merged). Evidence on the merged `main`: fmt, clippy
  `-D warnings`, architecture check, `UCMD_REQUIRE_SPEC=1 cargo test --workspace` and the 55 bridge tests all pass;
  `validation/argon` re-run through the queue (job j20261204-133909-d9fb) passes all criteria with numbers identical to the
  2026-11-27 run. Pushed (`b14845d`). Deleted, being contained in `main`: the engine branches `e37-identity`,
  `sc2-bridge-velocities`, `v3-consistency`, `v3-machine-profile`, `ucmd-ff-provider`, `theory-and-fixes`,
  `v1-bridge-pressure-tensor` and the builder branches `vc-molecule`, `claude/a17-nacl-spce`, `v3-xh-constraints`, with
  their worktrees. Remaining worktrees: `ucmd-engine-rerun` and `ucmd-engine-scan` (detached, used by study jobs). Older
  entries below that call these branches "not merged" or "not pushed" are history. No polarizable force field exists in
  the engine yet (strategy rung M4 only; `research/forcefield-strategy.md`, `research/ion-model/route-plan.md` route C).
- **2026-12-04 — Q7 decided and polarizable sources checked (author: "answer Q7, apply the changes, start with literature and licence check").**
  Trigger for route C: [decisions/delegated-2026-12-04.md](decisions/delegated-2026-12-04.md) (finite-size-corrected κ more than
  max(25 %, 2 × SEM) low after route A, or a shell/fourth-term failure; today not fired, not evaluable before V-1 and V-2). Sources and
  licences: [research/polarizable-sources.md](research/polarizable-sources.md): APPLE&P by request only, CL&Pol and OPLS&Pol unverified (the
  OPLS&Pol paper and SI now in `../Lit` and read: open (CC BY 4.0, parameters in the SI), covers Li⁺, PF₆⁻, EC, EMC, DMC but **not VC**; validated for neat densities and solvation, not for electrolyte density, Onsager κ or viscosity; LAMMPS only), OpenMM Drude present in our builds, GPU kernels untested. Three ledger
  entries added. Not done: the GPU Drude check (needs the queue; waits for the author's yes).
- **2026-12-04 — the open questions worked (author: "work on the open questions and make decisions that fit into the project").**
  Decisions (delegated, open to overrule): [decisions/delegated-2026-12-04.md](decisions/delegated-2026-12-04.md), second set: Q9 bands adopted; the five A8–A10 questions answered
  (analysis placement, both quantum-correction columns, private polarizability file, 50 ps first segment, no external Stefan–Maxwell reference); GPU order unchanged; new tasks SC-9 (VC
  neat check) and M4-0 (Drude diagnostic). **Work done:** (1) V-1 and V-2 had finished runs and no analysis: both queued as CPU jobs (`j20261204-195505-661c`, `j20261204-195104-03d2`); V-1's
  water validation passed per the queue log. (2) `ucmd-analysis` `stefan-maxwell` merged into `main` (`fa58967`, 71 tests; not pushed). (3) OPLS&Pol parameters transcribed with checks
  (`research/opls-pol/`, all pass; K_LJ of Eq. 14 reproduces Table 10 to 0.3 %); Drude diagnostic designed ([design/M4-drude-diagnostic.md](design/M4-drude-diagnostic.md)).
  **A mistake:** removing the merged worktrees on 2026-12-04 deleted the raw V-1 water output and the build used by the queued T_com checks; `ucmd-engine-consist` was restored at 36b2837
  and rebuilt, the V-1 judgement is in the report. **Results of V-1 and V-2 (both jobs done):** model η = 12.8 ± 1.7 mPa s for the 1 M EC:EMC box at 20 °C (experiment 3.05, ×4.2) and 1.80 ± 0.13 for pure EMC at 25 °C (0.65, ×2.8): T4 rule 1, the solvent is too viscous, next M2. V-2: the finite-size correction of κ_NE is small (+6 % from the fit, +17 % from Yeh–Hummer with the model's own η), the slope is unresolved, κ/κ_NE = 0.66 ± 0.12; the earlier −9 % estimate (measured η) is withdrawn. **T1 of Q7 cannot fire** (precondition SC-7 unmet; κ failure with an off-band viscosity is a solvent problem first). Details in [decisions/delegated-2026-12-04.md](decisions/delegated-2026-12-04.md). **Next:** SC-7 (EMC refit, then V-1 again), implement M4-0.
- **2026-12-04 — M4-0 done: the Drude diagnostic (author: "agree, continue").**
  `tools/ffcheck/li_binding_drude.py` (22 tests in `tools/ffcheck`, ruff clean) builds the transcribed OPLS&Pol model (Eq. 9–24, Thole on all Drude pairs, Tang–Toennies for Li⁺)
  on our packages with the paper's LJ table (read from SI Fig. 2 into `docs/research/opls-pol/lj.json`). **Reproduction:** the paper's own fixed-charge RESP result is matched to 1.4 kcal/mol
  (EC −53.13, EMC −40.56, DMC −37.80 against −53.17, −41.74, −39.21 from SI Figs. 5, 6b). **Result:** OPLS&Pol gives −56.7 / −44.4 / −41.7 against our MP2 −48.15 / −41.92 / −41.27:
  EC 8.5 too strong, EC − EMC −12.3 against −6.24, so "partial", not a pass (acceptance of the design, fixed before). The Drude particles add only 3.5–3.9 kcal/mol (6 with Thole on excluded pairs) for all
  solvents alike; the solvent discrimination comes with the RESP charges and about 6 kcal/mol of the old 12–18 gap is the Li⁺ LJ (σ 1.506 Å). Without the Tang–Toennies term the model collapses.
  So the gas-phase gap is mostly **not** missing induction; route A (Li⁺ LJ and carbonate charges, pair terms) can address it. Q7 unchanged. Details: [design/M4-drude-diagnostic.md](design/M4-drude-diagnostic.md) §8, `tools/ffcheck/README.md`. Not done: the GPU Drude check.
- **2026-12-05 — route A step 0 designed (author: "yes, continue").** [design/IM-A0-li-lj-and-charges.md](design/IM-A0-li-lj-and-charges.md), draft, task IM-A0, awaiting approval; nothing implemented, no parameter chosen.
  New gas-phase numbers (`tools/ffcheck/README.md`): the cited Li⁺ LJ (σ 1.506 Å, ε 0.165 kcal/mol, SI of Wang & Wu) alone moves Li–O from 1.94–1.97 Å to 1.75–1.77 Å (QM 1.76) and adds 5–6 kcal/mol, at q_Li = 1 and (less) at 0.75, but does
  not help EC − EMC (−1.24 → −0.21; QM −6.24), which the RESP carbonyl charges carry. The old "Li⁺ σ does nothing" scan had JJ06's tiny ε. Proposed: A0.1 Li⁺ (σ, ε) map (CPU), A0.2 read Dang's original, A0.3 one 3 ns liquid diagnostic after SC-7; four questions for the author with defaults. The charge question goes to SC-7/M1.
- **2026-12-05 — task board updated and state pushed (author, in a session with Jo: "update the issues, list all new tasks, push").** New issues: UnitcellMD #22 (SC-9 VC literature), #23 (second reading of the OPLS&Pol SI figures), #24 (V-1/V-2 README results), #25–#26 (IM-A0.1 and A0.2, `blocked` until the author answers Q-A0.4); ucmd-analysis #8 (A8.2–A8.3), #9 (A9 VDOS/IR, `needs-design`), #10 (A10 Raman, `blocked`); ucmd-builder #4 (B2e, `blocked`). Status comments on the trial issues #8–#11 (T4: V-1 says the solvent is too viscous) and on ucmd-analysis #1–#3; ucmd-builder #1 closed (spec pin done). `CONTRIBUTING.md` and `.github/copilot-instructions.md` now say: work from `main`, pull requests into `main` (the review branches are merged and deleted). `ucmd-analysis` `main` (Stefan–Maxwell) pushed; the other repos were already on `origin`. No GPU, queue or author-only task is posted for Jo.
- **2026-12-05 — the goal set to ab initio prediction (author); proposal written.** [research/ab-initio-direction.md](research/ab-initio-direction.md):
  - **Audit:** no parameter of the current model (M1) is ab initio. OPLS-AA LJ, LigParGen charges and JJ06 Li⁺ are fitted to
    experiment; ζ = 0.75 is fitted to κ. QM (`tools/qm`) is only a test.
  - **Proposed route:** R1, a QM-derived polarizable force field (SAPT terms plus Drude), as the main route. R2, an ML
    potential trained on DFT, later as a condensed-phase reference.
  - **Proposed for the plan:** hold SC-7 and M3; M4 becomes part of the main route; steps AI-0 to AI-4.
  - Nothing is implemented, no parameter chosen, no job submitted. **Waiting for the author:** Q-AI.1 (how strict "no
    experimental input" is), Q-AI.2 (route), Q-AI.3 (hold SC-7 and M3), Q-AI.4 (publications).
- **2026-12-05 — the ab initio route started (author: "continue as intended and make the decisions on your own in scope of the project").**
  - **Decisions:** Q-AI.1–4 and IM-A0's Q-A0.1–4 were decided as recommended, open to overrule:
    [decisions/delegated-2026-12-05.md](decisions/delegated-2026-12-05.md).
    - No experimental number in a parameter; a declared method calibration on disjoint systems only.
    - R1 is the main route.
    - SC-7 and M3 were put on hold and M1 frozen as the baseline. **Amended 2026-12-07:** the hold is lifted (M3 merged
      by the author; SC-7 resumed as T4's next step, N7). M1 stays the frozen baseline; SC-7's EMC is a separate
      candidate (D4 in `delegated-2026-12-07-board.md`).
    - A0.1 and A0.2 may start; A0.3 stays on hold until SC-7 has delivered its EMC (D4).
    - The software paper is unchanged.
  - **AI-0 done:** `tools/ffcheck/param_origin.py` (tests pass). The M1 baseline has a QM share of **0 % of 11 component
    terms**: 5 experiment, 3 mixed, 2 transport-fitted (ζ), 1 open; 9 claims not yet checked
    (`tools/ffcheck/results/param_origin_m1_1M.md`).
  - **AI-1 running** ([tools/qm/README.md](../tools/qm/README.md), "AI-1"; criteria fixed before the runs). Our
    CCSD(T)/CBS must reproduce S66 (gate 1), then the cheapest adequate SAPT level is chosen (gate 2).
    - **S66 part done (2026-12-06):** gate 1 passes (S66 1, 4, 20, 44 within 0.003 kcal/mol). On S66 only
      SAPT2+(3)δMP2/aTZ is inside gate 2's band (largest deviation −0.22 kcal/mol); SAPT0, sSAPT0 and SAPT2+ miss it.
    - **Cost finding:** that level took 6201 s for a 23-atom dimer. The AI-2 dimer sets would need about a year of CPU,
      not the 1–2 weeks estimated for SAPT0.
    - **Li⁺ part:** the first job (`…-c316`) stopped at setup because Psi4 writes the element as "LI". Fixed, with a test
      on the real MP2 minima; rerun as `j20261205-233805-1411`, done 2026-12-06.
    - **As run, no level passes gate 2.** SAPT2+(3)δMP2 overbinds Li⁺ by 1.3–1.7 kcal/mol (about 3 %). SAPT2+ is inside the
      band on Li⁺ and matches EC − DMC to 0.01, but fails S66-4.
    - **AI-1c (found in the outputs):** Psi4's SAPT correlates the 1s of bare Li⁺ (`FOCC A = 0`), while the `cbs`
      reference froze it, so the Li⁺ rows compared different things.
      - New reference `cbs-cv`: Li in aug-cc-pwCVXZ with the 1s correlated. Protocol and rule are in the README, written
        before any `cbs-cv` number; the as-run outcome stays on record.
      - Smoke test on Li⁺–water: 0.79 kcal/mol deeper.
      - The Li⁺ IP for the GRAC shift now also uses aug-cc-pwCVTZ on Li: 75.48 against 74.85 eV.
    - **2026-12-07: the two AI-1b jobs failed** (`…-2826`, `…-a46b`) in the UHF DF-CCSD of the first open-shell cations
      (N-methylacetamide⁺, EC⁺). The energy settles to about 1e-7 hartree but never meets the ladder's global 1e-10.
      - The IP only needs about 1e-4 hartree, so the IP step now uses the `occ` module's own CC convergence (1e-6
        energy, 1e-5 residual). Interaction energies keep 1e-10.
      - S66-1 at both SAPT(DFT) levels finished before the failure: −4.29 (aDZ) and −4.67 (aTZ) against `cbs` −4.92.
      - The `cbs-cv` job (`…-6c23`) was stuck behind the failed job and has been cancelled.
      - **Resubmitted:** `j20261207-142537-f011` (`cbs-cv`, running), `…-ee8a` (AI-1b S66), and `…-7779` (AI-1b Li⁺,
        after `cbs-cv`, which writes the same file).
  - **AI-2 S0 on the GPU (2026-12-06):** SAPT-FF + Drude costs **4.76×** the LJ model, above the 4× of the rule; LJ + Drude
    costs 2.0×.
    - In every Drude variant the pair kernels also ran over the 3661 zero-parameter Drude particles. As the rule asks, the
      cheaper evaluation (interaction groups) is tried first: job `j20261207-142253-e732`, minutes of GPU time, queued
      behind SC-7.
    - Then SAPT-FF stays or the design falls back to LJ + Drude (`tools/abinitio/README.md`).
  - **Q-AI.3 amended 2026-12-07:** the SC-7/M3 hold is lifted; M1 stays the frozen baseline (D4).
  - **Commit note:** the S0 follow-up, the Q-AI.3 amendment, the IP convergence fix and the partial AI-1b results were
    first swept into a local commit of the shared tree (`cedafce`, "Add study configuration for Trial T3 …", not on main).
    They reach main on their own branch, `claude/26-ai1b-s0-followup`, without that commit's run outputs.
    - **AI-1b** (SAPT(DFT), protocol and rule written before the runs in the same README): queued after it as
      `j20261205-235040-2826` (S66) and `…-a46b` (Li⁺). Smoke test: GRAC IPs by ΔCCSD(T); the shift sensitivity is
      0.054 kcal/mol per 0.01 hartree.
    - Psi4 left `psi.7.clean` and `timer.dat` in the repository root; they were committed by mistake on 2026-12-05.
      They are removed now, and the ladder writes them into the ignored log directory.
  - **AI-4 written:** [research/predictions.md](research/predictions.md), the protocol for recording predictions before
    the measurement. Candidate properties are proposals for the author.
  - **AI-2 drafted:** [design/AI-2-qm-derived-force-field.md](design/AI-2-qm-derived-force-field.md).
    - The form is the isotropic model of Van Vleet, Misquitta & Schmidt 2018 (Eq. 19, read): charges, Slater-type
      exchange, damped C6–C12, Drude with Thole; each term fitted to its own SAPT component.
    - It waits for AI-1's level. The pilot (DMC) runs as a standalone OpenMM tool.
    - **For the author:** the spec extension (Drude sites, a non-LJ pair form; proposed after S2) and about 1–2 weeks of
      CPU for the dimer sets.
  - Not pushed. GitHub issues #25/#26 (IM-A0) can be unblocked at the next board update.
  - **Branch:** these commits are on `claude/26-dang-li-original`, not on `main`. Another session had checked that branch
    out in the shared working tree at 12:38 for issue #26 (commit `37b1acf`), and the AI commits followed on top of it.
    Nothing was moved or rewritten; how to bring them to `main` is the author's call.
- **2026-12-07 — A1.7 target 2 (NaCl) on hold (author: "continue with the suggestions").**
  - The machine crash of 2026-12-03 (~14:30Z) killed `nacl_m3_w4000/T25C` at 35.3 of 42 ns. Data and checkpoint are
    intact, but the queue record `j20261127-103254-9aef.json` was damaged (NTFS). The same damage hit
    `j20261204-183151-90ec.json` (Gruber batch b, taken before the 2026-12-04 reboot; the study ran again as jobs
    `214e` and `5d92`, so no work is lost). Both entries are gone since the remount of 2026-12-07.
  - The run's temperature reads 280.6 K against 298.15 K, which is unexplained, and its protocol predates ADR 0020.
    *(2026-12-28: likely cause found and fixed, ucmd-engine#28 and E2.5 §7; not yet measured in rigid water.)*
  - So it is not resumed. `status.json` is set to `stopped`, and the reasons are in the study README, "Status".
  - Disk check (2026-12-07, read-only): `fix_data_disks.sh status` says both disks are OK (ntfs3, rw); a `stat` of every
    entry finds no damage (3.06 M on Volume2, 0.29 M on Volume1), only Wine `dosdevices/c:` links in the Steam
    library, which NTFS cannot hold (from October, unrelated). No repair needed; `chkdsk /f` in Windows stays
    optional.
- **Repos:** all four are public in the organization `mines-of-morja`, with CI green.
  - `main` holds what the author has seen or decided.
  - No review branches remain: `b1`, `b1a` and `b2a` are merged and deleted (checked 2026-12-08).
- **Engine CI** tests every branch against the umbrella at a pinned commit (`UMBRELLA_REF` in
  its workflow, now `da27ef7`, which holds the oracle references). New references move this
  pin in the same coordinated update.
- **Waiting for the author:**
  1. ~~Hands-on tests of the GUI, then Gates B2a and B1a.~~ **Done:** approved 2026-11-28, closed formally
     2026-12-08 (gate reports §6/§7).
  2. ~~The SI of Landesfeind 2019 in `../Lit`.~~ **Done 2026-11-25:** the second reading agrees with the
     ledger entry of Jo's agent (`landesfeind2019_density_fit_ec_emc_3_7`); the reference is good
     to about ±0.6 % (`research/landesfeind-density/README.md`). It is the density reference
     for the transport study (PLAN.md §10.12): 1.182 g/cm³ at 1 M, 20 °C against our NPT boxes 1.184 (M0) and 1.195
     (M1). Corrected 2026-11-25: this item compared 1.176 (25 °C) with "our boxes 1.202", a nominal density.

## Decisions by the author

- **2026-12-05, the overall goal: ab initio prediction.** "The overall target should be ab-initio computations. Currently we
  used a lot of experimental data, but the goal of this project is: simulate and predict what the experiment will result
  before the experiment is done", so that an experimentalist learns what to expect and why. Experiment moves from fit target
  to test. What this changes, and the open questions Q-AI.1–4, are in
  [research/ab-initio-direction.md](research/ab-initio-direction.md) (proposal).

- **2026-11-28, Gates B1a and B2a:** approved after the author's hands-on tests ("sind getestet und passt"); no change requested.
  - The branches `b1`, `b2a` are already in ucmd-builder `main`; the "waiting for the author" item 1 (hands-on, gates) is closed.
  - The author named no change, so gate-b2a.md §6 Q1 and Q4 and the deviations of gate-b1a.md §3 stay as built.

- **2026-11-11:**
  - units nm/ps/amu/kJ mol⁻¹ (ADR 0001);
  - GitHub hosting;
  - GUI stack PySide6 + pyvistaqt;
  - cluster deferred, with the rule "local-first, cluster-capable" (ADR 0002).
- **2026-11-12:**
  - organization `mines-of-morja` (commit email morja@mailbox.org) and licence Apache-2.0;
  - the Lehnert 2025 SI goes to `../Lit`.
- **2026-11-12, Gate 0** (gate-0.md §7):
  - every recommendation is accepted (ADRs 0003–0007, the E1 design, the commit identity,
    review branches);
  - the repos are public in `mines-of-morja`;
  - **force-field parameters and forces come from pluggable sources**, with an open-source
    working horse and our own force field as the fallback
    ([ADR 0008](decisions/0008-pluggable-force-field-sources.md));
  - **a frontend early**, once the core stands (PLAN.md §3: M2a, then B2a).
- **2026-11-12, B1 design:**
  - the working horse is accepted: OPLS-AA with LigParGen EC/EMC, JJ06 Li⁺, CL&P PF₆⁻ and
    ζ = 0.75 (ADR 0009);
  - every other recommendation of §14 is accepted;
  - the author tests hands-on first ("let me run first tests").

- **2026-11-13, Gate E2 core** (gate-e2-core.md §7): approved, "take the recommendations":
  - production throughput from OpenMM on the GPU (E3.7), checked against the reference
    backend; E2.8 later (PLAN.md §10 item 13);
  - the barostat E2.7 first after B2a; forced restarts recorded in the H5MD provenance;
  - the B2a design with every recommendation, including a graceful stop of `ucmd run`.

- **2026-11-27** (after SC-1 and SC-4):
  - time step 1 fs for the flexible models, with SC-1's measured band (ADR 0017);
  - SC-7 (EMC refit): go ahead with the proposal (design doc first);
  - the ion model: find which interactions describe the ions well enough (research, then a plan);
  - T4: the 25 % margin is approved;
  - push `main`.
- **2026-11-28** (after Jo's feedback on the 26 November summary):
  - the open design decisions are delegated to agents ("let agents make the decision"); each is recorded in its doc as
    "decided under the author's delegation" and listed in `docs/decisions/delegated-2026-11-28.md`, open to overrule;
  - viscosity first: extend the engine (GPU pressure tensor), agents may submit short computations;
  - A1.7 NaCl job (9aef) stopped with a checkpoint for the V work; it continues Saturday 28 Nov 22:00 CET (agreed with
    unitcellmd-40); the DMC gas job (5e04) cancelled, soricel-pc being offline.

## Decisions taken by the agent (to review)

- The E2 core implementation choices are in [gate-e2-core.md §4](gates/gate-e2-core.md).
- The thermo column `conserved_kjmol` is renamed to the spec's `conserved_energy_kjmol`.

## Done

- 2026-11-13 — **B2a, the GUI preview** (branches `b2a`): app shell with undoable recipe edits,
  3D view, components and composition, background build, export, run preview with live plots,
  playback and a graceful stop; engine: graceful stop on SIGINT/SIGTERM, every restart in the
  H5MD provenance. Evidence: [gates/gate-b2a.md](gates/gate-b2a.md).
- 2026-11-13 — **E2 core (branch `e2` of ucmd-engine)**:
  - E2.R machine-independent arithmetic and the golden-hash test;
  - E2.1 bonded terms with the pair topology; E2.2 LJ with exclusions and 1-4 pairs; E2.3
    Ewald; E2.4 smooth PME;
  - E2.0 `force-field` provider, FIRE and `ucmd minimize`;
  - E2.6 Nosé–Hoover chains, Langevin BAOAB, checkpoint format v2;
  - deterministic threads (design §9); the electrolyte example; milestone M2a.

  Evidence: [gates/gate-e2-core.md](gates/gate-e2-core.md), `validation/m2a/REPORT.md`.
- 2026-11-13 — **B2a design** ([design/B2a.md](design/B2a.md)), for approval.
- 2026-11-12 — **E2 design approved**; ADR 0010 (swappable hardware); study scope (PLAN.md
  §10.12).
- 2026-11-12 — **Gate E1 approved**; `e1` merged into `main` of ucmd-engine.

- 2026-11-12 — **B1a (branch `b1` of ucmd-builder)**:
  - recipe, molecules (RDKit), pluggable force-field sources (`library`, `gromacs-top`, test
    kit);
  - working-horse data (ADR 0009);
  - composition, packing (Packmol wheel, insertion), deterministic packages, CLI, XYZ export.

  Plus oracle v1 (branch `b1a`). Evidence: [gates/gate-b1a.md](gates/gate-b1a.md).

- 2026-11-12 — **B1 design approved**; ADR 0009.
  - Parameters obtained: LigParGen 3.0.1 run for EC and EMC; JJ06 Li⁺ checked against two
    copies; CL&P `il.ff` 2026/10/09 for PF₆⁻.
  - Hands-on guide `docs/testing.md` and the engine example `examples/argon-quickstart`, both
    checked by running them.

- 2026-11-12 — **Gate 0** — approved by the author.
  - `phase-0` merged into `main`; spec tagged `spec-v0.1.0`; ADRs 0003–0007 accepted.
  - ADR 0008 (pluggable sources).
  - PLAN.md v1.3: B1.3 force-field sources, B2a frontend preview, milestone M2a, E2.2 with both
    combination rules.
- 2026-11-12 — **hosting** — repos public in `mines-of-morja`.
  - `tools/publish-github.sh`: SSH remotes, `--owner`, `--dry-run`.
  - Engine CI reads the umbrella at `spec-v0.1.0`.
- 2026-11-12 — **E1 (branch `e1`)** — the minimal engine, E1.1–E1.12:
  - core types, the provider contract with test kit, harmonic and Lennard-Jones providers,
    neighbour list;
  - velocity Verlet with CSVR;
  - readers with the contract test;
  - thermo/XYZ/H5MD writers;
  - checkpoints with bitwise restarts;
  - `ucmd check|run|singlepoint|export|rerun`;
  - argon validation PASS 8/8 against OpenMM.

  Evidence: [gates/gate-e1.md](gates/gate-e1.md).
- 2026-11-12 — **P0.6** — E1 design (`docs/design/E1.md`).
- 2026-11-12 — **P0.5** — spikes S1–S4 with ADRs 0004–0007 (gate-0.md §2).
- 2026-11-12 — **P0.4** — `ucmd-spec` validator, fixtures, generator, spec CI; 53 tests.
- 2026-11-12 — **P0.3** — spec v0.1 documents and JSON Schemas; ADR 0003.
- 2026-11-12 — Lehnert 2025 SI downloaded to `../Lit`; protocol summarized in
  `docs/lehnert2025-si-notes.md`.
- 2026-11-12 — housekeeping on `main` in all repos: Apache-2.0 + NOTICE, CI on all branches.
- 2026-11-11 — **P0.2** — audit reviewed and extended.
- 2026-11-11 — **P0.1** — workspace and component skeletons.

## Open questions for the author

1. ~~Gates B2a and B1a.~~ Closed 2026-12-08. What remains of gate-b2a §6 (spec v0.1.4 for the engine
   behaviour since B2a; live frames) is task SPEC-B2a in `docs/tasks.toml`.
2. ~~The Landesfeind 2019 SI.~~ Done 2026-11-25 (second reading agrees).
3. ~~The validator packaging fix.~~ Done 2026-11-21 (validator 0.1.1).
4. PLAN.md §10:
   - item 5: benchmark 1 M LiPF₆ in EC:EMC 3:7 at 20 °C;
   - item 8: agent setup.
5. **Decision D1, the solvent parameters** (calculation plan stage B;
   `docs/research/forcefield-survey.md`): stay with LigParGen, test the OPLS-AA atom-type set
   (EC, PC) first, fit QM charges (needs psi4 in a container), or license Maestro.
6. Experimental sources for ΔH_vap and ε (A5, A7). The Caleman 2012 SI compiles them with
   their primary references. For the Li⁺ shell, Lehnert SI Fig. S10 is now the **model**
   reference (1 M, 20 °C, within rs = 5.16 Å: EC ≈ 2.3, EMC ≈ 2.6, PF₆⁻ ≈ 0.7; EC ≈ 47 % of
   the carbonyl O; ours 20 %). **Experimental source found (2026-11-21):** dielectric
   spectroscopy, Self, Hahn, Persson, Energy Environ. Mater. 7, e12494 (2024, CC BY): the free-EC
   amplitude drops from 14.1 to 5.3 at 1 M, which we read as ≈ 2.2 bound EC per Li⁺ (an estimate,
   strategy §8). Stage B counts both ways (report §3.4, calculation plan). For ../Lit, if wanted:
   that paper (open) and Hall, Self, Dahn, J. Phys. Chem. C 119, 22322 (2015) (paywalled; neat
   EMC ε).
7. **Gate E3.7 again:** the molecule-identity fix (ucmd-engine branch `e37-identity`,
   `validation/e37-identity`) passes on the CPU. A short GPU check follows when A4 is done;
   then merge into `e37-openmm`. A4 itself (running since 2026-11-20) uses the old bridge, so its
   trajectories need the repair tool.
8. **The GPU hangs** (11 so far; bridge stuck in `kfd_wait_on_events`). The 10:54Z hang on
   2026-11-20 came at normal temperatures (junction 54–61 °C, 80–92 W). That points to the
   ROCm driver or firmware rather than cooling. The kernel log needs root:
   `sudo dmesg -T | grep -i amdgpu` (2026-11-20: the ring buffer had rotated, full of UFW messages). **Kernel journal
   since boot (2026-11-19 11:18):** not one amdgpu/kfd line after initialisation, despite about
   15 hangs: no ring timeout, no reset, no VM fault. The hangs are invisible to the driver. The
   card runs the **Radeon VII VBIOS 113-D3600200-106** (RAS EEPROM unreadable, I2C NAK, as usual
   for a flashed MI50), so its top states 1749–1801 MHz lie above the MI50's own peak clock. **Test since 14:31Z:** top sclk states locked out (manual, states
   0–5, max 1683 MHz; about 968 instead of 1068 mV, 75 instead of 85 W), after hangs every
   ~10 min at 1801 MHz and normal temperatures. **Result so far: not the cause.** Hangs at
   14:47Z (1546 MHz) and 15:22Z (1683 MHz). In all 9 hang snapshots the GPU drops from 60–90 %
   busy to 0 % within 5 s and stays idle while the bridge waits in `kfd_wait_on_events`: the
   work finishes, the completion event never reaches the host. That points to the ROCm OpenCL
   runtime or KFD (a lost signal), not to voltage margin. Options: a short stall timeout with
   frequent checkpoints (cheap), OpenMM's HIP platform instead of OpenCL, another ROCm version. Revert: `echo auto > power_dpm_force_performance_level`;
   lost on reboot. Proposals for the study driver: stall timeout 5 min
   instead of 30, checkpoints every 0.1 ns.
9. **κ comparison — answered, to confirm:** Landesfeind 2019 (Eq. 15, Table II) gives
   0.84 S/m at 1 M, 20 °C; Lehnert's Eq. 4 uses formal charges, so our 0.42 ± 0.09 S/m is
   the comparable value: a factor 2 low. κ_NE (0.48 S/m) is low too, so the ions are too slow,
   not too associated (report §3.5).
11. **Force-field strategy** ([forcefield-strategy.md](research/forcefield-strategy.md) §8):
    M1 and the M3 trial approved (2026-11-20); QM method delegated (Psi4 container, RESP2,
    cluster references). To confirm before S6: the pass criteria for ζ_ECC (κ ±15 %, κ maximum
    ±0.2 M).
12. **Parked (author, 2026-11-21: not the edge of the project; later):** structured failure
    records. The engine writes a clear text error, but the study driver cannot tell a lasting
    failure from a transient one: it retried the Wu water run 40 times overnight on an
    identical conformance failure, and it leaves a stale `reason` in status.json after a
    successful fresh restart (EC rung runs: done, exit 0, "engine exit 1"; **the stale reason is fixed
    2026-11-23**, test-first, `tools/study`). Proposal when
    resumed: `out/failure.json` (category, step, diagnostics, last checkpoint, provider) with
    per-category exit codes; the driver skips lasting failures. Related: the SPC/Fw water
    conformance failure (4.1–4.7e-6 against 1e-6) is resolved without loosening the
    tolerance; see the log entry of 2026-11-21 (LJ tail count; water runs in double
    precision).
10. CLAUDE.md lists the GPUs as "RX 580, Radeon VII". The compute card is an MI50 (gfx906)
    flashed with the Radeon VII VBIOS, hence the name; correct the text?

## Log

<!-- Newest first. One entry per task:
YYYY-MM-DD — <task ID> — <what changed> — evidence: <tests / report> — next: <task ID> -->

2026-11-29 — algebraic description of the engine, three fixes, i-PI repair (author's requests) — ucmd-engine branch
`theory-and-fixes` (worktree `ucmd-engine-theory`, from `dea7ebd`; **not merged, not pushed**): `docs/theory.md`; constrained
Langevin no longer books removed noise as heat (`conserved_energy` drifted −N_c kT(1−c²)/2 per step; trajectories unchanged bit
for bit); constrained and `remove_angular` runs start at the requested T and count N_f right; the i-PI provider, in `main`
since PR #2 although the 2026-11-21 review had not passed it, now speaks the protocol (E3.1's two criteria met with ASE 3.29;
E3.2–E3.9 untouched). No study run.toml uses the affected paths on the CPU engine. Choices for review: ADR 0023 — evidence:
154 tests (2 slow ignored), fmt, clippy, architecture, no-default-features; `validation/theory` and `validation/ipi` on that
branch; CI not run (not pushed) — next: the author reviews; merge into engine `main`

2026-11-29 — V-1: bridge pressure tensor built; GPU water check and Green–Kubo runs queued (agent viscosity) — OpenMM's
flexible barostat cannot give shear stress: its off-diagonals are the kinetic part alone, and in 8.5 its diagonal lacks the
configurational part too (the ded7 bench gap). The bridge now fills spec 0.1.1's tensor itself, from central strain differences
(ε = 10⁻³) of an LJ-shifted energy plus the virial-route tail (ADR 0022). Bridge minus engine 0.33–0.62 bar on HIP double and
Reference (tolerance 1 bar); mixed precision 1.3–4.9 bar, white noise. Sampling every 2 fs (4 fs missed the pre-fixed 1 % rule,
1.30/1.39 %). The study follows ADR 0020 (NHC targets 289.554 K for the 1 M box and 294.121 K for EMC, 0.5 fs NPT volumes). The
water Green–Kubo check was refused by the mixed-precision identity check (1.1e-6 against 1e-6, tolerance kept) and reruns in
double (jobs 030b, gate 0a22); 15 study jobs queued at p1 after it and after V-2. Branch `v1-bridge-pressure-tensor` (local,
8278cbe with REPORT). — evidence: `docs/design/V-1-viscosity-gpu.md`, `ucmd-engine-visc/validation/v1-pressure-tensor/REPORT.md`
— next: the water gate, then η of EMC and 1 M; author: the 2 fs rule (1.7× the cost of 4 fs), ADR 0012's energy tolerance on
SPC/Fw, merge of the branch.

2026-11-28/29 — V-3 thermodynamic consistency done (agent-consistency) — the 1 fs offset is the integrator's; what the
thermostat holds decides where the liquid sits. Molecule centres +3.4 ± 0.2 K with on-step Nosé–Hoover at any τ (0.025–1 ps;
coupling part −0.23 ± 0.16 K); NVE +4.6 ± 0.3 K. BAOAB +0.2 ± 0.3 K, and its 1 fs NPT density 1.19822 g/cm³ equals the Δt → 0
limit (+0.33 % over 1 fs NHC); a lowered NHC target (289.554 K for 293.15 K) gives 293.65 ± 0.49 K. OpenMM's MC barostat accepts
with T₀ (+28 bar in water), which explains SC-3's CPU/GPU "DIFFERENT" (predicted before reading). **ADR 0020** amends 0017: BAOAB
for statics, lowered NHC target for transport; E2.5 Q1–Q2 (production stays flexible) and E2.7 Q1–Q4 decided under delegation.
One bias row for V-6: slow modes +3.4 ± 0.2 K at 1 fs, density −0.33 %, D +6 to +9 %. Open: 0.5 fs +1.7 ± 0.3 K against 0.9
predicted. SC-7 step 0's ΔH_vap at Δt → 0 is 54.56 (addendum, a04f806). V-2's runs (NHC, 293.15 K) keep their 1/L slope; their
D∞ and η carry the +3.4 K. Branches local, not merged: builder `v3-xh-constraints` (fe691bc), engine `v3-machine-profile`
(622c645, a missing UCMD_MACHINE_PROFILE now errors instead of falling back to the CPU). — evidence:
`studies/2026-11-28_v3-thermo-consistency` (README Result, result.json) — next: author reviews ADR 0020 and the two branches.

2026-11-28 — V-4 done, V-2 queued (agent-finite-size) — **V-4:** the salt-free M1 solvent (168 EC + 332 EMC, three packings,
SC-4's 0.5 fs protocol) is 1.12168 ± 0.00025 g/cm³ at 20 °C, **+2.86 %** against the Landesfeind fit at c = 0 (SC-4's
extrapolated intercept consistent, −1.9 SE; ideal mixing predicted +2.22 %). With the measured ρ0, V_φ is 56.9 ± 4.9, 68.0, 70.1,
71.6 cm³/mol at 0.1, 1, 2, 3 M: it rises with c, near infinite dilution it matches experiment (55.7). ζ* at 1 M is 0.92 with both
at 0.5 fs (the summary's 0.98 mixed time steps). **V-2:** box-size series 1×/2×/8× (L × 2), seeds 3/2/2, NPT 3 ns then NVT 10 ns
at 1 fs (Nosé–Hoover), joint Yeh–Hummer fit, jackknife errors, about 47 GPU-h. D is fitted over 0.5–2.5 ns lags because Li⁺ and
PF₆⁻ are sub-diffusive at the trials' lags (β 0.77–0.87); **the trials' block estimator reads D_Li 14–36 % high**, so every κ_NE
quoted so far is likely high. — evidence: both study READMEs, `docs/research/density-c-T/v4.json`,
`docs/research/finite-size/v2_planning_noise.json` — next: V-2 NPT and 1× NVT jobs (queued), then the 2×/8× NVT jobs.

2026-11-28 — V-5 done: literature note on the 17 papers added 2026-11-27 (agent-literature) — measured η of 1 M LiPF₆ EC:EMC 3:7 at
20 °C is 3.0–3.3 mPa s (Logan 3.05 cP, an agent's copy of the A21 tables, unchecked; Lehnert's Arrhenius fit of the same data
3.30); Bergstrom's lab is 15–25 % higher, so the reference is good to about ±10 %. Gruber 2026 SI (EC:DMC:EMC + VC) is a band,
3.16 mPa s. No pfg-NMR D for EC:EMC in ../Lit (Uchida 2021, EC:DMC, nearest). Only Borodin 2009 applies Yeh–Hummer with the
model's η (+10–16 %); published box-size tests double the volume and cannot see the correction. Every non-polarizable OPLS variant
read is too slow or too viscous. All 26 Nov §6 "not found" claims survive, two with qualifications; Doherty 2017 did not refit LJ
after scaling. — evidence: `docs/research/literature-2026-11-28/` (README, viscosity-transport.md, derived.py), 15 ledger entries —
next: author downloads Logan A21, Capiglia 1999, Yeh–Hummer 2004, Jamali 2018, Borodin–Smith 2006 (README §5).

2026-11-28 — open design decisions taken under the author's delegation (agent decisions) — **A1.5** approved as built (PR #4).
**Green–Kubo** Q1–Q4 recorded (A only, plateau window with no default, optional velocity field; decided by the author 2026-11-25),
plus one short run of the 1 M box (NVT and NVE, 200 ps each, velocities every 5 fs) that is also **SC-2's** HIP label check.
**E2.9 P8:** no CPU speed target. **E3.7 Q3:** spec 0.1.4 documents existing behaviour, after tagging `spec-v0.1.3` at 0e7befc
(ADR 0018). **SC-7:** decided by the author the same day ("I take the recommendations"): target 40.5 ± 1.0 kJ/mol (sources
unchecked), option A at 1 fs, the wider map, before the ion model; the DMC result (r = 0.97, shared) makes DMC the held-out
test. **Queue:** §8 defaults confirmed; client security in order (token rotation, `bwrap` sandbox for soricel's key; ADR 0019);
SLURM deferred. **B2c** step 4 deferred. **Housekeeping:** `gpu-cuda-mixed` admitted on soricel; `run.sh` realpath fix. —
evidence: `docs/decisions/delegated-2026-11-28.md` (decision table, author's steps A–G, gate checklist), ADRs 0018, 0019 —
next: author: steps A–G.

2026-11-28 — SC-3 test 2 done: the molecular barostat matters, and CPU and GPU differ as V-3 predicted (unitcellmd-60) — water
at 1 fs, three seeds per arm: CPU atomic − CPU molecular +0.51 % (0.00518 ± 0.00056 g/cm³; predicted 0.0045–0.0078, "confirmed");
the molecular barostat holds −7.9 ± 4.5 bar ("pass"); GPU − CPU molecular +0.17 % ("different", limit 0.13 %), within 0.7 SE of
V-3's prediction made before the result (MC barostat accepts with T₀ while the molecule centres run 6 K warm; +28 bar in water,
about +3.8 bar in the 1 M box). — evidence: `studies/2026-11-25_water-npt-cpu-molecular/README.md` (Result) — next: author: SC-3
tests 1 and 3 still wanted?; V-3 continues.

2026-11-28 — agents on Jo's feedback; tensor benchmark; PF₆⁻ size map read (unitcellmd-b4, formerly c8) — five agents:
viscosity (V-1), finite-size (V-2, V-4), consistency (V-3, E2.5 §6, E2.7 §7), literature (V-5), decisions (the other open
design questions); unitcellmd-40 prepared V-6 (`docs/research/summary_261126-corrections/`) and closed Lehnert's box volumes
without a run. **Tensor benchmark (ded7):** 1 M box, HIP mixed: 0.40 ms/step, full OpenMM tensor 7.7 ms (double 18 ms), so
the GPU route of V-1 is affordable. **PF₆⁻ σ × 0.95 at 3 M** removes 5.4 of the 16.2 cm³/mol excess V_φ (0.34, "part", as
predicted); linear; the excess is to be recomputed with V-4's measured ρ0. — evidence: `docs/research/viscosity/bench/`,
`studies/2026-11-27_pf6-size-3M` (Result) — next: the agents' reports; NaCl continues 22:00 CET.

2026-11-28 — priorities after Jo's feedback on the 26 November summary — the model's viscosity is the unknown behind T4, the
Yeh–Hummer correction of D and κ_NE (Jo: +30 to +60 % on κ_NE for η 7 to 3.5 mPa s) and the reading of SC-7 (EMC 30 %
over-cohesive). Tasks V-1 (Green–Kubo η, GPU pressure tensor, design first) and V-2 (box-size series, no new code) in parallel;
V-3 thermodynamic consistency (NVE and coupling test of the +3.7/+1.7 K offset; the author asked whether thermostat and barostat
interfere); V-4 salt-free solvent; V-5 literature note on the new papers; V-6 corrected summary. Jo's "own group" data are
the published Gruber 2026 SI (in ../Lit). — evidence: `docs/research/priorities-2026-11-28.md`, `docs/tasks.toml` — next:
agents claim V-1 to V-5; author: SC-7 Q1–Q7, whether Jo's feedback file goes into git.

2026-11-27 — summary of 26 November, section 6 "against the literature" (author: "what is new, what agrees, what disagrees") —
Agrees: the direction of every error matches what others report for fixed-charge models (ions too slow; OPLS-type open-chain
carbonates too dense; dρ/dT right). Disagrees: κ at ζ = 0.75 against Lehnert's model (same ions, other solvents, factor 1.5–2), the Li⁺
shell (EC share 28 % against Lehnert's 47 % and the DRS estimate). **Candidates for new results** (not found in one day's search):
the 1 M density check passes by cancellation; dρ/dc of the JJ06/CL&P ion model at ζ = 0.75 is 22 % short, and Lehnert's published
particle numbers imply the same (0.0757, −2.0 % at 3 M; our arithmetic, Fig. 3); ζ cannot fix it (ζ ≈ 0.98 at 1 M, 1.12 at 3 M); so
Lehnert's 3 M κ excess may partly be the volume error, which a 3 M run at the measured density can test. Ledger: Lehnert SI Table S1
(checked against the VoR SI) and SEAMM Table 3 (preprint). Not read: Maiti 2023 full text and SI (publisher refused), Hou 2021,
Ravikumar 2018, Dajnowicz 2022, Borodin & Smith 2009, Nyman 2008. — evidence: `docs/research/summary_261126/` (build checks every
quote; `out1/` not in git, PDF held under decision 12) — next: author: which of the new simulations a–e to plan (each needs a study
README with criterion first).

2026-11-27 — queue controls verified on the second computer (unitcellmd-9d) — on `soricel-pc` a running job was
freed, resumed, stopped, continued and moved to 3 threads and back; each action took effect, nothing computed while
freed or stopped, and the thermo table after four restarts is byte-identical to the uninterrupted run's. Not
exercised: Kill on a running job, the page buttons against her worker (the command line was used). — evidence:
`studies/2026-11-27_queue-controls-test{,-interrupted}` — next: SC-7 step 0 runs there now (c8's study)

2026-11-27 — SC-7 step 0: **EMC is 30 % over-cohesive**; DMC calibration queued (unitcellmd-c8) — ΔH_vap of the current EMC
(LigParGen OPLS-AA) is **53.17 ± 0.04 kJ/mol** at 1 fs against the 40–41 working range (prediction was 1–4 above; failed). The
method is checked: OpenMM equals the engine on the gas start energy, recomputed liquid frames are within 0.04 kJ/mol of the
stored ones. Per molecule the cohesion is LJ −37.7, Coulomb −14.6, intramolecular distortion +1.6 kJ/mol, so the excess must come
mostly out of ε (first order ε × 0.66), outside the design's map. Design amended (§6: wider map, Q6; DMC calibration, Q7). DMC
uses the same LJ types and has a calorimetric ΔH_vap (38.0); its gas phase is queued on soricel (job 5e04, CPU only, the liquid
exists). Not used, but consistent: the ions' slowness (T4) and D's exponent −4 on EMC ε. — evidence:
`studies/2026-11-27_emc-dhvap-baseline` (Result), `docs/research/emc-literature/{dhvap_baseline,cohesion_split}.json` — next:
the DMC reading; author: SC-7 Q1–Q7.

2026-11-27 — 3 M density map done; PF₆⁻ size map queued (unitcellmd-c8) — ζ 0.65 → 0.85 raises the 3 M density by 0.036 g/cm³,
2.05 times the 1 M effect ("scales with the salt" by the rule, on the line). As apparent molar volume (model 70.6 at 1 M, 72.3 cm³/mol
at 3 M against 55.7): dV_φ/dζ is −74 at 1 M but −45 cm³/mol at 3 M, so ζ alone would need ζ > 1 at 3 M; it cannot fix the slope and
it slows the ions. EMC ε × 0.85: −0.022 g/cm³ at 3 M, 0.89 of the 1 M change. PF₆⁻ σ × 0.95 / × 1.05 on the 3 M box submitted (job
1c5d, after the tensor benchmark). — evidence: `studies/2026-11-27_density-slope-3M` (Result), `docs/research/density-c-T/v_phi_zeta.json`
— next: PF₆⁻ map, literature (agents resumed after a rate limit), SC-7 design doc.

2026-11-27 — author's decisions on SC-1/SC-4 recorded; T4 route; SC-7 and ion-model research started (unitcellmd-c8) —
**1 fs** from now on (ADR 0017: half the cost, Lehnert's protocol; densities 0.2–0.3 % low and D 5–10 % high against 0.5 fs
as a stated band; the final model gets one 0.5 fs check). **T4:** margin approved; blocked because the GPU backend refuses the
pressure tensor. OpenMM 8.5's `MonteCarloFlexibleBarostat.computeCurrentPressure` gives all six components, so the bridge
could fill spec 0.1.1's columns; step 0 (`docs/research/viscosity/bench_tensor.py`, queue job ded7, measurement only) times it
on the GPU. On OpenMM's CPU platform one tensor costs 5.5 scalar pressures. **SC-7** claimed: sources being read (Dougassa
2014 itself, a second ΔH_vap source, EMC density over T). **Ion model:** literature on apparent molar volumes of LiPF₆ and on
interaction models that get electrostriction and mobility together. — evidence: ADR 0017, T4 amendment — next: the 3 M map
(about 14:15), the benchmark, SC-7 design doc, ion-model plan.

2026-11-27 — A1.7 target 2 planned and queued (NaCl in SPC/E, Joung–Cheatham; author: "yes, add it to the queue") — the six new
papers in `../Lit` renamed by author and year (Joung 2008, Berendsen 1987, Mester 2015 + SI, Benavides 2016 + SI). Builder: set
`nacl-jc-spce` and the printed LJ forms Rmin/2 and A/B (branch `claude/a17-nacl-spce`, 5f2bcae, local; 328 tests). Reference: Γ = 1 +
dlnγ/dln m from Mester's SI Table IV and fit (ledger `mester2015_jc_spce_lngamma`): 1.078 ± 0.029, 1.389 ± 0.075, 1.760 ± 0.146 at 1,
2, 3 mol/kg. Study `studies/2026-11-27_a17-nacl-jc-spce` (4000 water at 1, 2, 3 mol/kg; 2000 at 3 as a size check; Mester's protocol;
42 ns each), plan and criterion committed first (670175d); queue job `j20261127-103254-9aef` (gpu-hip-mixed), behind
`2026-11-27_density-slope-3M`. Nothing judged — evidence: study README, `reference.py`, 3 tests; 300-step CPU plumbing run refused as
it should — next: `analyze.py` when the four runs are done.

2026-11-27 — SC-4 done: **no-go**; follow-up map queued; EMC literature (unitcellmd-c8) — 0.1 M +2.81 %, 3 M −2.01 %, 1 M at 50 °C
+1.61 % fail; 2 M and 1 M at 10/20 °C pass. dρ/dc 0.0710 ± 0.0009 against 0.0912 (22 % low), dρ/dT right. So the solvent is too dense
(+2.8 % near c = 0, as pure EMC) and the salt adds too little density; they cancel near 1 M. Map `studies/2026-11-27_density-slope-3M`
queued (ζ 0.65/0.85 and EMC ε × 0.85 on the 3 M box, the scan's probe values; does ζ's density effect scale with the salt?). Literature
(agent, unchecked): no measured Δ_vap H of EMC; one vapour-pressure set (Dougassa 2014, via ThermoML) gives about 40.7 kJ/mol; Logan 2018
viscosities read for T4. — evidence: SC-4 README (Result), `docs/research/density-c-T/sc4.json`, `docs/research/emc-literature/README.md` —
next: the map's `analyze.py`; author: SC-7 and the ion model.

2026-11-27 — second computer online; controls for a shared computer (unitcellmd-9d) — `soricel-pc` ran the queue test
job; its thermo table is byte-identical to the workstation's repeat (ADR 0010; study
`2026-11-25_queue-client-test`). New: stop, continue, kill, "free this computer", CPU threads (tab Queue, CLI); the
server refuses command jobs over HTTP (with the token they meant program execution on this machine). Not pushed
(6d957d8, 15282c7). **Open, security:** soricel's SSH key allows SFTP with no folder limit, i.e. read and write of
every file of the account. — evidence: 72 tests in `tools/queue`, buttons clicked in headless Chromium — next: the
author on the push, the SSH limit, and which jobs soricel takes; e37 on the GTX 1660 (pass, with deviations)

2026-11-27 — SC-4 running; SC-1 temperatures (unitcellmd-c8) — **SC-4** (density over c and T, model M1, author's grid and 1.5 %):
`studies/2026-11-27_density-concentration-M1` (0.1, 2, 3 M at 20 °C) and `…-temperature-M1` (1 M at 10, 50 °C), 0.5 fs (SC-1; the
author's 0.5 fs-or-RESPA choice is still open, and the runs stay valid under either), 3 ns from the measured settling time (0.25–0.5 ns);
criterion, prediction (0.1 M likely fails) and tested `analyze.py` committed first; queue jobs `…3a35`, `…5c81`, about 8.5 h. The 1 M,
20 °C point is SC-1's (+1.33 %). **SC-1 temperatures** (not judged): configurational minus displayed T, 1 fs → 0.5 fs: 1 M +3.7 → +1.7 K,
EMC +5.3 → −0.2 K, water +6.0 → +2.4 K (0.25 fs +0.3 K). — evidence: the two READMEs, `docs/research/timestep/tconf/` — next: `analyze.py`
of SC-4 when both jobs are done.

2026-11-27 — results summary of 26 November (author's request): densities and transport of every finished run against
experiment — `docs/research/summary_261126/` (build.py, template, quoted.json; `out1/` not in git, PDF held under decision 12). 53 runs,
182 ns. Densities: the 1 M electrolyte +0.2 to +1.3 % against the fit of Landesfeind (itself ±0.6 %), the M0 solvents up to +2.8 % / −3.4 %.
κ: both models low by a factor 1.5–2.0 (M1 κ_NE 1.7); no model run meets ±15 %; one scan probe (ε(EMC) × 0.85, one run, κ_NE) falls inside,
reported as a pointer to SC-7, not a model. t₊ (SOL) 0.19 ± 0.13 against 0.16: no test. SC-1 included as an addition (9eda5bd, analysed 27
November). — evidence: build checks every quote verbatim and the README deviations against the computed ones — next: author reads the
summary.

2026-11-27 — A1.7 target 1 passed (binary LJ of Cheng 2022) — S⁰_AB −0.4373 ± 0.0017 against −0.439 ± 0.004 (allowed 0.0087); NVT
agrees with NPT (0.23 SE); compressibility from S⁰ against volume fluctuations 0.6 SE. Ran on soricel-pc (4 threads, author approved the
move) with engine b9f161e and ucmd-analysis 6d072a5 unchanged; finished 26 November 11:54 UTC, reported 23:03 UTC. Its non-ideal part is
near zero (∂βμ/∂ln x = 0.998 ± 0.003), so the TDF of a non-ideal mixture is not tested — evidence: ucmd-analysis 1045065,
`validation/a17-lj/REPORT.md` (PR #6) — next: author: the NaCl target (design §4.2, needs rigid SPC/E, E2.5), no electrolyte TDF before it.

2026-11-27 — SC-1 done (unitcellmd-c8): the 1 fs step matters — density at 0.5 fs minus 1 fs, three seeds per arm: 1 M box
+0.23 ± 0.04 %, pure EMC +0.31 ± 0.03 %, water +0.14 ± 0.05 % (1 SE), each beyond 2 SE and 0.1 %. D is lower at 0.5 fs by 6–13 %,
not resolved per species. One GPU hang (EMC s1), continued from its checkpoint. So SC-4 and T4 need **0.5 fs or a multiple time
step; the author decides**. 1 fs results (T2, scan, pilot) read ρ about 0.2–0.3 % low and D about 5–10 % high (estimate). —
evidence: `studies/2026-11-25_timestep-1M-0p5fs/README.md` (Result), `docs/research/timestep/sc1.json` — next: author: 0.5 fs or
RESPA; configurational temperatures of the 16 runs (CPU, queue).

2026-11-25 — queue after the reboot; pressure check (unitcellmd-9d) — server and workers started by hand (no
service installed), GPU telemetry restarted. Two faults of the worker fixed: a stop now sends one SIGTERM to
the job's top process and to what it orphans, never to the engine (before: engine hit directly, the driver
twice behind a forwarding wrapper; found by unitcellmd-c8), and the worker no longer deletes `driver.pid`.
**The workers started at 21:38 run the older code until restarted: do not cancel a running command job.**
GPU check of the bridge pressure: probe = energy-only within 13 bar; the large drift of the old estimator
was **not** reproduced outside the bridge (0 bar at 200 calls, ≤ 1.7 bar at 1000, against 28–98 bar). —
evidence: 52 tests in `tools/queue`; `validation/openmm-pressure/REPORT.md` (ucmd-engine `e25-constraints`,
014c104, not pushed) — next: restart the workers at an idle gap; if the mechanism matters, run the old
bridge with and without `createCheckpoint`.

2026-11-25 — SC-1 planned and queued (unitcellmd-c8) — `studies/2026-11-25_timestep-1M-0p5fs` (README with the criterion, analysis and
its tests committed before any run) and its EMC and water arms: 1 fs against 0.5 fs, three seeds, plus one 0.25 fs water run;
five queue jobs, about 14 h of GPU after SC-3's GPU arm. 1 fs references: `base_s1..3` of the scan and SC-3's arm G. No result yet. —
evidence: study README; 10 tests; `analyze.py` gives the known 1 M densities — next: when the jobs are done, `analyze.py`.

2026-11-27 — engine branches merged into ucmd-engine `main` (author: "merge the engine, carefully") — `main` = `36b2837`, a
fast-forward from `dae89ab` (i-PI provider): b2a, e27-barostat, e37-openmm, e29-pressure-tensor, e37-identity, e25-constraints
(with 014c104), sc2-bridge-velocities, sc3-molecular-pressure, s012-pair-overrides, ucmd-ff-provider. Resolved: the bridge's LJ
force combines the tail-correction class weights with the pair-override tables (classes = atom types with overrides; new test:
OpenMM's tail −4.0e-7 of the exact one for Kob–Andersen, single point 2.7e-8); the provider list holds i-PI and ucmd-ff; **ucmd-ff
now refuses packages with pair overrides** (v0.1.0 has no per-pair table; it would have used the combination rule silently); CI
pinned to umbrella `0e7befc` (spec 0.1.3) instead of `da27ef7` — evidence: fmt, clippy, architecture, no-default-features, 137
tests + 2 slow ones, bridge 46 tests (fresh venv, validator 0.1.3), `validation/argon` re-run (all criteria pass), CI green (rust,
bridge). The shared checkout `ucmd-engine` is on `main` and built; the other engine worktrees and the machine profiles are
unchanged, so no running or queued job changed engine — next: worktrees on merged branches can be removed when their sessions are
done; the next study that builds its engine from `main` gets the molecular C-rescale barostat (SC-3 option B).

2026-11-26 — B2d built (author approved the design 2026-11-25: one adaptive window, read-only queue page, all five
steps) — ucmd-builder branch `b2d` (from `b2c`; not pushed, not merged; worktree `ucmd-builder-b2d`): resizing fixed
(minimum 874 × 1042 → about 600 × 440 px), plots as a page, playback under the 3D view, one Open with drag and drop and
recent files, kept layout (`~/.config/ucmd/gui.json`), project panel with studies, links from table rows to runs, runs read
in a thread (pause 0.31 → 0.03 s, memory 1054 → 356 MB), read-only Queue page (ADR 0016) — evidence:
`validation/b2d/REPORT.md` there, 310 tests, 156 GUI tests also with the real 3D widget. **Merged 2026-11-27 (author):**
ucmd-builder `main` = `df352a7` (b1, b2a, b2c, b2d, s012-pair-overrides and pull request 2: spec 0.1.2 pin, Packmol below 100),
CI green on all three jobs; pull request 2 closed; the shared checkout `ucmd-builder` is on `main` — next: author's hands-on test
(testing.md §9b).

2026-11-25 — sensitivity scan complete (15 of 15), summary of 25 November rebuilt — `docs/research/summary_261125/` (build.py, template,
`data/scan.json` final; `out1/` not in git, PDF not sent, decision 12). **Reading rule:** `zeta` (exponent −3.6 ± 0.5) and `epsEMC` (−4.0 ± 0.6) move
κ_NE; `sigmaLi` is not resolved (−0.09 ± 0.14 in ln κ_NE over the range), so by the rule **T6 becomes a side result** and the ωB97M-V energies stay off;
**the author decides**. Run-to-run noise 11 % (not 5.5 %). All probe runs done, no label corrections, one GPU hang recovered. Not a fit: no parameter is
chosen. — evidence: study README, `analyze.py`; every quoted number in the summary checked verbatim by the build — next: author's T6 decision; reboot, then
the SC-3 density test (queue 11 is done, GPU free).

2026-11-25 — B2c built (author approved steps 1–3 and the trend tables) — ucmd-builder branch `b2c` (from `b2a`, not pushed,
worktree `ucmd-builder-b2c`): molecule files, ruler, ⟨P⟩ over the rows with a value, NPT cell per frame, notebook with a page per result
table; here `tools/study/ucmd_table.py`, the scan's `analyze.py` writes `tables/` (checked on synthetic numbers only, the scan was not read) —
evidence: `validation/b2c/REPORT.md` there, 229 tests — next: the author's hands-on test (testing.md §9a). Pushed on 2026-11-25 (author) with the Packmol limit
(`5009206`, a copy of `54b2e29`); CI green (3 jobs). The scan's real tables open in the GUI (18 and 18 rows). `nan` in `pressure_bar` is in spec 0.1.3 (author).
Step 4 (side by side) not approved.

2026-11-25 — UnitcellMD#2: Su 2019 with SI, Uchida 2021 with SI and Morita 1998 read from `../Lit` —
four ledger entries with `checked_vor` true (Su 2019 replaced, three new), tables compared with the
page images. New `docs/research/li-shell/ec_preference.py` puts experiments and T2 on one scale: EC
preference P (1 = solvent composition): DOSY 1.41 ± 0.11 (EC:EMC), Raman 1.6–2.1 (EC/DMC), M0 0.25,
M1 0.58 (0.28 nm, 1 M). Raman at x_EC 0.355: 1.73 EC per Li⁺ (M1 0.97, dielectric bound 2.2).
Caveats in `docs/research/li-shell-experiments.md`: no Raman number for EC:EMC; the size of α in DOSY
rests on toluene (the viscosity in its place gives negative α); ¹⁷O NMR disagrees. T6's rule is
unchanged; T6 also reports P and the Raman count (Amendment 6, author approved). — evidence: the
output of the script — next: T6 stage 3 reports both.

2026-11-25 — open GitHub issues worked on (branches, not merged) — **ucmd-analysis#1** (branch
`claude/1-t-plus-frames`): t₊ in COM, SOL and VOL as decided in ADR 0013; the pilot reproduces trial
T1 block by block (largest difference 3e-15); 40 tests. **ucmd-builder#1** (branch
`claude/1-spec-validator-pin`, from `s012-pair-overrides`): UCMD_SPEC_DIR workaround removed, pin on
the new tag `spec-v0.1.2`; 188 tests.
Found there: the builder's CI is red since 2026-11-17 because fresh installs take Packmol 100.x,
which gives different positions for the same seed (21.2.3 does not); pinned below 100.
**UnitcellMD#2, #3:** ledger entries (n_D of five solvents, 37 of 37 values equal to the NIST
ThermoML records; NMR ratios of Su 2018/2019; Raman band positions) and
`docs/research/li-shell-experiments.md` with the gaps: no Raman coordination number for EC:EMC, one
source each for n_D of EMC and EC, none for EC:EMC. **ucmd-analysis#3:** design note
`docs/design/A1.7-tdf.md` (TDF from structure factors; EC and EMC must not be lumped; Lehnert's TDF
is twice Newman's), approved for code, synthetic tests and the LJ target; code on branch
`claude/3-thermodynamic-factor`, 16 tests; the 20 ns pilot is refused (slowest mode 3.9 ns), no
value reported. **ucmd-analysis#2:** Green–Kubo check approved as proposed, on branch
`claude/2-green-kubo`; both forms agree to 0.1 % over the same lags on synthetic data, the default
Einstein window is too noisy to test anything. All in draft pull requests (ucmd-analysis #4–#6,
ucmd-builder #2, UnitcellMD #12); tag `spec-v0.1.2` made (the changelog still says "not yet
tagged"). — evidence: tests and scripts named above; CI — next: author: review of the pull
requests; LJ target when Psi4 has finished; real Green–Kubo table after SC-2.

2026-11-25 — results in the GUI, design draft (B2c); DFT geometries as XYZ — `docs/design/B2c.md` waits for
the author; `tools/qm/cluster_xyz.py` + 4 tests; T6 record: n = 3 took 147 steps, disclosure — evidence: tests green, the GUI opened scan run
base_s1 — next: author's answers (B2c §5); GUI defects ⟨P⟩ nan, fixed NPT box.

2026-11-25 — second computer as a queue client, server side — the server listens on the LAN (token; the
firewall still closed) and the tag `cpu-light` is for short command jobs there. Checked with a fresh clone of GitHub's `main` as client
over the LAN address: 401 without token, one test command done, the running jobs untouched (not requeued) — next: author opens
the firewall for the client; its session connects; then A1.7 (unitcellmd-ff) as `cpu-light`.

2026-11-25 — SC-3 density test running (after the reboot, author) — queue jobs `…baf5` (CPU arms B and A, 6 × 1 ns,
2.85 ns/day on 8 threads, about 2 days) and `…ed84` (GPU arm, conformance 8.5·10⁻⁸ / 8.0·10⁻⁸); the run scripts pass the
queue's SIGTERM on (`9ed60f9`). Nothing is read before all nine runs are done — next: `analyze.py`.

2026-11-25 — SC-3 question 3a built, density test planned, SC-4 confirmed — spec 0.1.3 (opt-in column
`pressure_molecular_bar`, not tagged) and engine `f291a40` on `sc3-molecular-pressure` (not pushed): ucmd-md 40 passed, 1 ignored;
bridge 37 passed on CPU platforms; validator 66; the two `ucmd-io` contract tests still fail as on the base branch. SC-3 test 2:
`studies/2026-11-25_water-npt-cpu-molecular` (criteria and analysis committed first), **nothing started**. Author: 3a; SC-4
grid and 1.5 % (10 °C for 0 °C); density test right after the reboot that follows the GPU scan — next: after the reboot
`run_cpu.sh` and, with the GPU free, `run_gpu.sh`.

2026-11-25 — SC-3 option B, barostat half — ucmd-engine branch `sc3-molecular-pressure` (from `e25-constraints`, not pushed): C-rescale
scales atoms connected by bonds or constraints by their centre of mass, with the molecular pressure and virial. Free stiff
dimers: atomic − molecular −2.12 bar (1 fs) and −10.01 bar (2 fs) against −2.09 and −10.00 predicted. The pressure **column** stays
atomic, because `spec/units.md` §4 defines it. No density effect measured, no runs. — evidence:
`docs/design/SC-3-pressure-estimator.md`; tests of ucmd-md 40 passed, 1 ignored; two `ucmd-io` contract tests fail on this branch and on its
base alike (spec 0.1.2 fixtures) — next: author: question 3 (3a recommended); tests 1–2 after the reboot.

2026-11-25 — water pressure, cause found (no new runs) — at 1.012 g/cm³ the excess comes from the 1 fs step with flexible
bonds, in two parts: **(1)** the CPU logs the atomic pressure, about 127 bar below the molecular one of the GPU; by one
definition both engines agree (CPU about 109, GPU 122.6 ± 11.9 bar at 298.16 K), and the engine's sum is right (0.24 bar,
frame by frame). **(2)** the thermostat holds the on-step kinetic energy, so the liquid is warmer than displayed: water
+6.5 K (runs 5.0–8.2), electrolyte M1 +3.4 ± 0.5 K (configurational temperatures), worth about 72 bar in water. 49 ± 12 bar remain. Wu's 1.012
fits the atomic pressure (inference). Open: the 0.5 fs excess (+2.9 ± 0.8 K) is above Δt² (+1.5). T6: what was known when the
functional rule was read is corrected. ucmd-engine `e25-constraints` and `s012-pair-overrides` pushed; CI red on both, because
`UMBRELLA_REF` (da27ef7) predates the fixtures (s012) or a spec 0.1.1 test fails (e25, red since 21 November) — evidence:
`docs/research/water-pressure/` — next: author: fix order (README, recommendation); SC-1 decides on the step; move `UMBRELLA_REF`.

2026-11-25 — SC-6 and SC-8 done; author: SC-3 option B, SC-4 grid — **SC-8:** the second reading of the Landesfeind
SI agrees with the ledger; Figure S1, digitized, reproduces the fit (1.414, 0.0900, −0.00109, R² 0.9972). The
reference is good to about ±0.6 %, so it cannot separate M0 (+0.2 %) from M1 (+1.1 %); the plotted points
start at 10 °C. **SC-6:** dated corrections applied (T3 amendment 1, report, strategy, plans, A1.5, ledger); old
text kept; report figures 2 and 3 keep their old labels. **SC-3:** option B approved, not coded, no runs. **SC-4:**
grid accepted, 1.5 % provisional. — evidence: `docs/research/landesfeind-density/README.md` — next: after
the reboot: SC-3 code on a branch, SC-1 plan.

2026-11-25 — SC-5 done, SC-2 coded, SC-3 and SC-6 drafted — **SC-5:** Table S2 mixes temperatures (DMC,
PC at 20 °C, EMC at 25 °C, EC at 39 °C). At the measured temperature LigParGen DMC is +2.3 % (25 °C)
and +2.6 % (40 °C), so it **fails ±2 %** (report: passes); EMC +2.8 %, MP +1.6 %, PC −0.2 %, EC −3.4 %. EMC against T and
a measured ΔH_vap of EMC were not found. Values from NIST ThermoML, papers not read. **SC-2:** the bridge
silently ignored `[output.trajectory] velocities` and `forces` (invariant 7) and failed on every .xyz
trajectory; fixed on ucmd-engine branch `sc2-bridge-velocities` (2a4cc49, not pushed, not merged).
— evidence: `docs/research/solvent-densities/README.md`; 41 bridge tests (6 new), argon NVE against the CPU
engine 1.6e-15 (velocities), 3.6e-15 (forces); GPU label check open — next: author: SC-3
(`docs/design/SC-3-pressure-estimator.md`, options A/B/C), SC-6 (`docs/tasks/SC-6-proposal.md`), SC-8; SC-1 after the scan.

2026-11-24 — sanity check of T, P, ρ; tasks SC-1 to SC-8 on the dashboard — at the author's request.
1 M, 20 °C density +0.2 % (M0) and +1.1 % (M1) against the Landesfeind fit (one reading), partly by
cancellation. The atomic pressure at 1 fs is −129 ± 9 bar below the molecular one in water: this
matches the open 26 vs 123 bar gap. A density effect of it on the CPU is not shown. The tasks are in
`docs/tasks.toml`, shown read-only (queue.md §7); nothing was started. — evidence:
`docs/tasks/2026-11-24-sanity-check/README.md`, tools/queue tests — next: SC-5 and SC-2 need no GPU;
SC-1 after the sensitivity scan; author: SC-8 (Landesfeind SI).

2026-11-25 — job queue built — `tools/queue/` (design `docs/design/queue.md` §8): job spool (`queue/`,
files + one lock; priority, `--first`, `--after`, one job per study, silent worker → job requeued), the
job API in the server (token for every POST; no token → loopback only), workers (`ucmd_queue.py work`:
study jobs through the study driver with `--only`, command jobs only where allowed; guard against other
GPU users and the game pause; graceful cancel), CLI for agents (`submit/jobs/cancel/priority`), tabs
Queue, Connect a computer and For agents in the dashboard, the agent rules in CLAUDE.md. Clients on
other computers work by mounting the server's `studies/` folder; copy-based clients are not built.
`tools/study`: `--only ID...`. Workers are not running and nothing is installed as a service (example
systemd units in `tools/queue/systemd/`); queued: the pressure check of the water bridge (needs a
worker after the reboot). — evidence: 47 tests (spool ordering and claims, token/JSON rules, a worker
running a study and a command job against a fake driver, cancel, guard, orphan logic); smoke test with the
real server and the cpu worker (`echo` job done); the GPU worker declined a job while the scan held the
GPU — next: the author starts the workers after the reboot; answers to the open questions of §6
(clients, always-on, priority); copy-based clients if a computer without shared folder is added.

2026-11-24 — queue dashboard, step 1 — `tools/queue/` (design `docs/design/queue.md`): a read-only page
(`python3 tools/queue/ucmd_queue.py serve`, http://127.0.0.1:8765) showing the GPU and CPU, the run in
progress with fraction and ETA, what comes next, the live queue scripts, every study with its open runs
(studies nothing will start are marked "not scheduled") and the resume log; remote nodes can be added by
URL. It starts and changes nothing. Written because a validation job and a queued scan met on the one
GPU. — evidence: 11 tests (fixtures; an unreadable status.json is reported, not hidden; POST refused; an
unreachable remote leaves the local node alone), run on the real studies, screenshot checked — next: the
author's review of steps 2–4 (spool and scheduler with priorities, second computer over SSH, SLURM
executor) and the four open questions in the design §6.

2026-11-24 — T6 Amendment 5 — approved by the author: counterpoise only for the clusters n = 0 and 4
(check with a fallback to all five), and the energy weight per exchanged solvent, s_x = 0.96
kcal/mol, instead of 3.95 for every ΔE_n. The single points stay on hold until the sensitivity scan
is read. ωB97X-D optimization energies of three clusters had been seen by other sessions, disclosed
in the amendment. — evidence: `docs/research/trials/T6-li-carbonyl-correction.md`, 9 tests
(`T6/test_t6_fit.py`, `tools/qm/test_cluster_dft.py`, Psi4 stubbed); `--no-cp` not yet run in
Psi4 — next: geometries n = 2–4 finish; sensitivity scan; then the author decides on the single points.

2026-11-23 — **bridge pressure column drifted; fixed** — the first density scan (NVT, 3 × 2 ns) ended
with a pressure that rose by 380–490 bar/ns at fixed volume (energy and temperature stationary), so
its pass criteria were not applied. Cause: `MonteCarloBarostat.computeCurrentPressure`, asked of the
*stepping* GPU context, is biased and the bias grows with the number of calls; on the same final
state a fresh context gave −608 bar against +454 bar in-run, and an energy-only calculation −610 bar.
The calls also relabelled identical molecules (tens of thousands of exchanges per 40 ps; none
without them). A second effect: two calls in a row without a state read in between gave −1646 and
+40 395 bar. **Fix:** bridge commit c2cc427 (`e25-constraints`), `PressureProbe` evaluates each
state in a second context that never steps; 40 ps check 953.55 bar in-run against 953.6 bar after
reload (before: 696 against 565). Pressure columns of earlier GPU runs of the bridge are biased
upward (about 0.5 bar/ps for water); energies, temperatures and trajectories are not. **Second scan
(2026-11-24): no drift (−39, −34, −5 ± 20–56 bar/ns); P = −122 / 1.6 ± 22 / +123 bar at ρ = 1.000 / 1.0072 /
1.012, κ_T = 4.9·10⁻⁵ per bar: criterion 1, the NPT density is the 1 atm density of the engine's own NVT.**
Open: the CPU NVT run at 1.012 gave 26 ± 7 bar (300.2 K) against 123 bar here. — evidence: bridge 35 tests (3 new, on CPU platforms: the bias
needs the GPU), study README "Why the pressure drifted"; GPU validation report to follow after the
scan — next: GPU validation report (running); compare CPU NVT setup with these runs; check which earlier GPU results used the pressure column.

2026-11-23 — results summary of 23 November — `docs/research/summary_261123/` (build script, template,
quotes pinned to 75fa8d4; output `out1/`, not in git): what was done since the summary of 21
November (T1, T2, water against Wu 2006, spec 0.1.2, T6 stage 1a) and how far each result goes.
`docs/research/summary/` is unchanged; every value the two builds share is identical. Corrected
2026-11-24 after T6 Amendment 4 was corrected (207 energies, not gradients; "same target" removed);
committed the same day. The PDF is not sent (decision 12 of publication.md: held). — evidence: `out1/values.json`, build without pending
runs — next: the author reads it.

2026-11-23 — housekeeping; density puzzle test started — **Density puzzle:** the NVT run at Wu's
density gave P = 26 ± 7 bar (300.2 K), but the NPT runs settle at 1.007–1.009; at 298.16 K the
NVT pressure should be near 4 bar, so the NPT density (1.007) is about 100 bar-equivalents
below what the NVT pressure implies.
Study `2026-11-23_water-pressure-vs-density` (NVT at 1.000, 1.0072, 1.012 g/cm³ on the GPU, pass
criteria in its README) is running: it exposed that the GPU identity tracker's 0.1 ps read
interval fails fast water starts (3 of 3 at 2.6–5.1 ps); the bridge (`e25-constraints`) now reads
every 0.025 ps (0.01 ps in the first 5 ps), about 25 % slower. **Housekeeping:** study driver no
longer keeps a stale `reason` after a restart (Q12, part); `ucmd-analyze diffusion` for neutral
species (pure water) and `transport` refuses neutral ions with a clear error (ucmd-analysis,
test-first); E2.9 design state updated (P1–P6 resolved, P7 waits for SPC/E). Evidence: tools/study
11 tests, ucmd-analysis 30 tests, bridge 32 tests. Result of the scan: not yet.

2026-11-22 — spec 0.1.2 per-pair LJ overrides implemented — **ADR 0015** accepted (the author
delegated Q1–Q3: own version 0.1.2, overrides include 1-4 pairs, recipes name package types).
Spec, validator, oracle (umbrella main); engine and bridge (branch `s012-pair-overrides`, from
`e37-openmm`); builder (branch `s012-pair-overrides`, from `b2a`). — evidence: acceptance tests
A1–A9 in `docs/design/S0.1.2-pair-lj-overrides.md` §8 (kob-andersen-500 against OpenMM at 1e-15;
T6 clusters, spec path = fit to 6e-13 kJ/mol). Finding: OpenMM's tail correction counts pairs
differently from the engine for several atom types (O(1/N)). — next: T6 functional choice and
clusters; author: tag spec 0.1.1/0.1.2 (the builder's validator pin), merge order of the branches.

2026-11-22 — T6 stage 1 amended; spec 0.1.2 proposed — Psi4 1.9.1 has no analytic gradients
for VV10 functionals, so ωB97M-V enters as single points on ωB97X-D geometries (T6 Amendment 3;
`cluster_dft.py --geometries`). The author asked that option B not wait: per-pair LJ overrides
are proposed as spec 0.1.2. — evidence: `docs/design/S0.1.2-pair-lj-overrides.md`, ADR 0015
(proposed) — next: functional choice, then the five clusters; author: Q1–Q3 of the design.

2026-11-22 — T2 decided, T6 planned — **ADR 0014** (author: "that sounds reasonable"): EC
from the OPLS-AA types of Caleman 2012 (M1) replaces LigParGen EC in the working horse. Trial
T6 (#11), first-shell correction: one Li⁺ σ (A, ECC-R) or a Li⁺–O(carbonyl) pair term (B),
fitted to DFT Li⁺(EC)ₙ(EMC)₄₋ₙ clusters, tested in the liquid at 3 ns. — evidence:
`docs/decisions/0014-ec-model-m1.md`, `docs/research/trials/T6-li-carbonyl-correction.md` —
next: T6 stage 1 (DFT protocol check on the single complexes); author: spec per-pair LJ
overrides before B's liquid runs.

2026-11-22 — trial T1 decided — **ADR 0013** (the author delegated the choice): t₊ is
reported in SOL (headline against experiment, Newman's t₊⁰), VOL (eNMR; convention A, B as the
band) and COM (other MD). SOL is the mass-weighted EC + EMC velocity: Eq. (2) holds exactly, and
mole weighting changes t₊ by 0.016 ± 0.014. Per-solvent frames come with the production runs. —
evidence: `docs/research/trials/T1-tplus-frames.md`, `T1/t1_sol_weighting.json` — next: Jo
implements COM/SOL/VOL in ucmd-analysis#1.

2026-11-22 — rung W done (SPC/Fw water against Wu 2006); results folder — one 6.5 ns NPT run on the
GPU (HIP double, 512 molecules) against Table II: ⟨r_OH⟩ 1.0310 Å, ⟨θ⟩ 107.70°, ⟨μ⟩ 2.394 D,
ΔH_vap 10.72 kcal/mol (Wu's definition) all equal; ε 80.7 (blocks 77.6 ± 2.7) against 79.63; D in
Wu's box 2.31 (2.31–2.35) against 2.32 after Yeh–Hummer with our own Green–Kubo η = 0.768 ± 0.015
mPa·s (Wu 0.75). **Density 1.0072 ± 0.0002 against 1.012 (−0.47 %), unexplained.** New home for
finished comparisons: `docs/research/results/<name>/` (summary PDF, derived data, analysis and
build scripts, literature ledger; README there). First entry: `wu2006-spcfw-water`, label
exploration, with `Wu_et_al_water_summary.pdf`. Evidence: that folder's `data/results.json`.

2026-11-22 — trial T2 (EC model at 1 M) — **done, awaiting the author:** by the pre-registered
rule 1, M1 (Caleman EC) replaces M0. EC carbonyl O within 0.28 nm of Li⁺: 0.97 ± 0.01 (M1)
against 0.44 ± 0.01 (M0), DRS bound 2.2 ± 0.1. The deficit of 1.2 EC goes to M2/M3. Density
+1.1 % (M1) and +0.2 % (M0) against the Landesfeind fit (one reading); κ unchanged (reported
only). Run length: the pre-registered ±10 % diagnostic is noise-limited (reported as such);
post hoc, the shell settles after 1–1.5 ns, and 50 ps or 250 ps runs would have given the wrong
verdict, while 3 ns reproduces 5 ns. Later 1 M shell runs: 3 ns from packing, 1.5 ns from an
equilibrated state. — evidence: `docs/research/trials/T2-ec-model-1M.md`, `T2/*.json` —
next: author confirms T1 and T2; then T3 (Landesfeind SI) or M2.

2026-11-21 — contributions of Jo and Copilot reviewed — **merged into b2a** (drafts, not
approved): A1.5 design notes for t₊ in the SOL and VOL frames and for the Green–Kubo cross-check
(`docs/design/A1.5.md`, `A1.5-green-kubo.md`) with five ledger entries; the Lehnert SI values and
the COM→SOL conversion (0.3315 against their fit 0.331) re-checked here, the entries from papers
not in `../Lit` flagged for a second reading. **Not merged:** the Copilot i-PI provider
(ucmd-engine PR #2). Against ASE's real `SocketClient` it times out in `initialize`: the server
waits for the client to speak first, where i-PI has the server ask (STATUS, POSDATA, GETFORCE,
FORCEREADY, as in the S4 spike and ADR 0007). Its test passes only against a mock written in the
same inverted order. Also: extras read as a fixed 1024 bytes (ADR: i32 length + bytes); the cell
goes out untransposed (sheared cell: sent `[2,0,0,0.5,2,0,…]`, ADR `[2,0.5,0,0,2,0,…]`); the
virial is not transposed; `accept()` has no timeout; a stale-socket cleanup deletes any file at
the path; malformed extras are dropped silently. The issue was `needs-design` and no design
doc was written. The branch is based on `main`, not on the engine stack. No engine change, so no
recompile. UnitcellMD PR #5 (Copilot, ΔH_vap and ε sources) has no commits yet (+0/−0) though its
text describes ledger entries. **CI:** `spec` was red since `b2a` was first pushed, from one
over-long line in `spec/fixtures/_generators/generate.py` (32c6def); formatted with the
validator's ruff config, fixtures byte-identical, 58 validator tests pass —
evidence: ucmd-engine PR #2 probe against ASE (scratch), `docs/design/A1.5.md` §10 — next: review
comments for Jo; the author approves or changes the two design notes

2026-11-21 — gate-b1a §4.1 fixed: validator 0.1.1 ships its schemas — the first outside
contribution (branch jo/validator-schema-packaging, merged into b2a by the author's request).
The wheel bundles spec/schemas; lookup order UCMD_SPEC_DIR, bundled copy, checkout. Spec stays
0.1.0. Review: hatchling added to the dev extras, otherwise the new packaging test skipped in CI —
evidence: 58 validator tests, none skipped; a non-editable 0.1.1 install validates the fixtures
without UCMD_SPEC_DIR, 0.1.0 fails with FileNotFoundError — next: the builder's UCMD_SPEC_DIR
workaround can go once it pins validator 0.1.1

2026-11-21 — research S2: Li⁺ preference replicas analysed — 4 runs per model, one Li⁺ in
EC:EMC 1:1: EC share of the first shell M0 17.7 ± 1.4 %, M1 30.4 ± 3.1 % (+12.7 ± 3.4); within
0.516 nm 29.3 ± 0.5 % against 39.2 ± 2.1 %; EC residence 21 → 40 ps. Every M1 run lies above
every M0 run, the criterion set before the runs. m1_r2 continued from its checkpoint after the
GPU hang; trajectories gap-free. Error found: the M1 study's first-shell command lacked
`--r-cut-nm 0.28` (the CLI then uses per-pair minima, EC 0.3175 nm); corrected, the replicas
reanalysed. Summary PDF rebuilt with all runs and the aug-cc-pVTZ QM, nothing pending —
evidence: studies/2026-11-21_li-preference-replicas/README.md, analysis/replicas.json — next:
M1 at 1 M against the DRS estimate (≈ 2.2 EC per Li⁺)

2026-11-21 — research: QM layer 0 at the default level; results summary — **Psi4 frozen
core:** bare Li⁺ was correlated (Psi4 unfreezes the core when no valence electrons remain), Li 1s
in the complex was not, so every E_bind was too weak by the Li⁺ 1s² correlation (0.3 kcal/mol at
6-31+G(d,p), 6.9 at aug-cc-pVTZ). Fixed in `tools/qm/li_binding_qm.py` (SCF for species without
active electrons, counterpoise by hand). **MP2/aug-cc-pVTZ after the fix:** EC −48.15, DMC
−41.27 kcal/mol against Olguin's −47.8, −41.3; EMC −41.92, PC −49.86 (ours, not in Olguin).
EC − EMC −6.24 kcal/mol against M0 +0.84 and M1 −1.24; Li–O 1.75–1.76 Å against 1.94–2.04 Å in
the force fields. **Summary PDF** for the JMU contacts (`docs/research/summary/`, rules in
docs/research/publication.md): built by script, every number computed, from the ledger, or
checked verbatim against a report. **Replicas (queue 6):** m1_r2 was ended at 3340 ps by the
GPU-hang telemetry (bridge in kfd_wait_on_events); the queue resumes it from its checkpoint —
evidence: tools/qm/README.md, tools/qm/results/, tools/ffcheck/README.md — next: replicas
analysed; summary rebuilt

2026-11-21 — E2.9 rung EC done; bridge LJ tail fixed — **rung EC** (2 ns NPT on HIP, 0.5–2 ns):
OPLS-AA EC ρ = 1319.2 ± 0.3 g/L, ΔH_vap = 64.36 ± 0.05 kJ/mol against Caleman 2012's 1320.7 and
64.90; LigParGen EC 1280.1 g/L (−3.1 %) and 62.00 kJ/mol under identical settings. **Water on
the GPU:** the conformance failure was not precision (double: energy 6.3e-6 off, forces
7.6e-8). OpenMM's LJ long-range correction averages over N(N+1)/2 pairs of all atoms, including
H without LJ; the engine's is 2π/V Σ n_a n_b I_ab. For 500 waters the two differ by 0.1668
kJ/mol, the whole gap. The bridge now weights OpenMM's tail integral per class pair (engine
`e25-constraints` afbc3b2, test-first; bridge 30 tests): water agrees to 1.4e-9 on the
Reference platform and 4.1e-8 on HIP double. HIP mixed stays at 2.1e-6 (single-precision
rounding), so rung W runs in double precision (author, 2026-11-21): queue 7 after queue 6,
profile `machine-gpu-double-identity.toml`. HIP so far: no hang in about 2.3 GPU hours (EC test,
M1) — evidence: studies/2026-11-20_ec-opls-test/README.md, bridge tests — next: twin and Wu
water (queue 7), CPU viscosity (≈ 23:00Z), then the rung W report.

2026-11-21 — research S2 (M1 Li⁺ preference) done — one LiPF₆ in EC:EMC 1:1 with OPLS-AA EC,
5 ns NPT on HIP (58 min, no hang). Last 4 ns: EC 31 ± 7 % of the first-shell carbonyl O (M0
19 ± 4 %), 39 % within 0.516 nm (M0 29 %; Lehnert ≈ 47 %); EC residence 42 ps (M0 24 ps). Trend
towards EC as layer 0 predicts, 1.4 SEM from one ion; not yet significant and below the 50 %
share — evidence: studies/2026-11-20_li-preference-m1/README.md — next: more statistics
(several independent Li⁺ or longer runs) before deciding on the pair-specific Li⁺–O term.

2026-11-20 — A4 done (20:06Z, OpenCL with hang restarts; 0 label swaps) — one Li⁺, last 4 ns:
pure EC 4.8 EC O=C (free); pure EMC 3.4 EMC O=C + 0.88 PF₆⁻ (contact pair); EC:EMC 1:1 first
shell EC 0.89 / EMC 3.65 = EC 20 % at 50 % of the molecules (29 % within 0.516 nm); residence EC
24 ps, EMC 250 ps — evidence: calculation plan A4 row — next: M1 (queue 4, HIP) against this.

2026-11-20 — research layer 0 — `tools/ffcheck/li_binding.py` (gas-phase Li⁺–solvent binding,
flexible, OpenMM via the oracle; 5 tests incl. an exact 1D case). Against G4 (Olguin, Borodin et
al. 2016, Table 1): QM puts EC 6.2 kcal/mol below DMC; M0 +0.1, M1 −2.0. Both under-bind by
12–18 kcal/mol (no induction). The carbonyl charges explain part of the EC depletion, not all
of it — evidence: tools/ffcheck/README.md, results JSON — next: M1 liquid run (queue 4); if EC
stays depleted, a pair-specific Li⁺–O term (needs spec per-pair overrides).

2026-11-20 — research S2 prepared; A4 preliminary — author approved M1 (test set) and the ECC
trial (M3) with a caution on refractive indices; strategy §8 now places ECC's failure in the
first Li⁺ shell and adds cluster QM there (Leontyev & Stuchebrukhov 2011, Kirby & Jungwirth
2019, both in ../Lit). A4 1:1, first 2 ns: EC 21 % of the first-shell carbonyl O at 50 % of
the molecules; Li⁺ in pure EC binds 4.9 EC, so the depletion is parametric, not crowding. The
identity repair stops on these NPT trajectories (molecule moves 0.96 / 1.14 nm after
relabelling); shell counts do not need it. New study `studies/2026-11-20_li-preference-m1`
(OPLS-AA EC + LigParGen EMC; trial build 6258 atoms, `ucmd-build check` OK, Caleman charges in
the package), GPU queue 4 after queue 3 — evidence: strategy §8, calculation plan A4 — next:
M1 vs M0 shells when queue 4 is done; S1 sources (n_D, ε of EMC).

2026-11-20 — research (stage B strategy) — Li⁺ shell compared with Lehnert at his radius
(rs = 5.16 Å, SI Fig. S10): EC 0.98 / EMC 3.91 / PF₆⁻ 0.28 per Li⁺ (EC 20 % of the carbonyl O;
Lehnert ≈ 47 %, same ζ). κ_exp = 0.84 S/m (Landesfeind 2019, Eq. 15) against our 0.42 S/m;
Lehnert's κ uses formal charges. Strategy draft `docs/research/forcefield-strategy.md`
(M1 EC types → M2 QM charges + small LJ refit → M3 ζ from n_D (ECC) → M4 Drude only if needed).
A4: pure EC ended at 1.76 ns (exit −9 after a stall); the 1:1 run continues — evidence: report
§3.4, §3.5 — next: A4 analysis, S1 sources, S2 after approval.

2026-11-20 — GPU hang test on HIP (author approved) — image `ucmd-openmm:gfx906-hip`
(Dockerfile.hip on `e25-constraints`: OpenMM 8.5 + OpenMM-HIP-7 from PyPI).
- **Short test (pilot electrolyte, 100k steps):** conformance 1.6·10⁻⁸; 92.6 ns/day while
  sharing the GPU with A4 (OpenCL alone ≈ 80); T and U consistent with OpenCL.
- **Queue switch:** queue 3 (and queue 4, same profile) runs on HIP via
  `machine-gpu-mixed-identity.toml` (OpenCL backup `.opencl.toml.bak`). The hang rate per GPU
  hour is the test.
- **Found on the way:** the strict identity tracker without the afternoon's relaxation stopped
  a run because methyl rotation moved an EMC by 0.21 nm in 0.25 ps. `e25-constraints` now merges
  `e37-identity`.

2026-11-20 — E2.5 complete (engine branch `e25-constraints`) — constraints in every mode of
the engine and the bridge.
- **Modes:** VV, NHC, Langevin BAOAB (constrained BAOAB), C-rescale (molecular scaling for
  constrained molecules), FIRE (projected forces), and the OpenMM CustomIntegrators.
- **Evidence:**
  - rigid dimers: atomic + constraint virial = molecular pressure at every step to 1.5·10⁻¹⁵;
  - constrained Langevin: T 299.4 ± 0.5 K, P 98.25 ± 0.23 bar (exact 98.18);
  - NPT: H holds to 0.012 kJ/mol against 0.16 for a stiff bond;
  - FIRE reaches the analytic constrained minimum;
  - CPU and OpenMM agree to 3.8·10⁻⁷ kJ/mol over 200 fs;
  - engine 113 tests, bridge 26.
- **Found on the way:**
  - the end-of-step constraint virial was wrong in BAOAB (now exact instantaneous constraint
    forces);
  - atomic scaling + SHAKE broke NPT energy bookkeeping;
  - OpenMM holds constraint lengths in float32 (≤ 6·10⁻⁸).
- **Also:**
  - identity tracker: accepts fast unambiguous moves; repair `--skip-ps`. A4 has 0 swaps.
  - Water rung: 512 molecules (216 too small for cutoff + skin). First CPU result: ρ 1.0060 ±
    0.0017 (Wu 1.012), ΔH_vap 10.80 kcal/mol (Wu 10.72).
  - GPU hangs continue under the clock cap: a lost completion event, per session unitcellmd-3f.
    The logger now ends a hang after 3 min; the HIP platform would need a new image (question
    for the author).
- **Next:** GPU queue results; merge order of the branches (e37-identity → e29-pressure-tensor
  → e25-constraints).

2026-11-20 — E2.9 continued (author: order approved, Wu 2006 added, pressure tensor yes, EC
test yes, "best decision" on performance) —
- **Spec 0.1.1:** `[output.thermo] pressure_tensor` (umbrella 32c6def); engine and bridge
  refusal on branch `e29-pressure-tensor`.
- **Analysis:** `viscosity` (Green–Kubo, tested on OU processes).
- **Engine (found and fixed):** constraints were counted in N_dof but not enforced, now refused
  until E2.5 (d9a6b19). E2.5 first step (RATTLE) on `e25-constraints`.
- **Rung W:** parameters verified against Wu Table I. Wu-matched GPU study and GPU twin queued
  after A4 (queue 3, identity-fixed bridge). CPU viscosity run queued after the CPU density run.
- **Rung EC:** OPLS-AA EC from Caleman's files reproduces OpenMM on the originals to 1.2·10⁻¹⁵.
  Gas phases done; liquids queued.
- **Performance decision:** GPU for production; CPU at most 8 threads, nice 10.
- **Evidence:** engine 111 tests; bridge 24; analysis 26; validator 57.
- **Next:** GPU queue results (P1, rung W, rung EC), CPU viscosity, E2.5 second step.

2026-11-20 — E2.9 started (design draft `docs/design/E2.9.md`: problems P1–P8, each with a
check that can fail) — ucmd-analysis `a1`: `dielectric` (A7) and `hvap` (A5), tested against
exact answers (random dipoles; synthetic thermo tables). Rung W, SPC/Fw water: CPU NPT running
(`studies/2026-11-20_water-spcfw-cpu`). Gas phase reproduces equipartition, ⟨U_gas⟩ = 3/2 k_BT
at 0.25/0.5/1 fs. The BAOAB kinetic temperature falls with the timestep (O–H stretch), as
expected. GPU hangs: 3 more in A4 (`kfd_wait_on_events`, normal temperatures). The local
telemetry logger now ends a confirmed hang after 6 min (logged in resume.log), until the
driver fix (P2) can go in after A4 — evidence: analysis tests 23/23 — next: water density vs
the GPU backend, then ε and D on the GPU, Wu 2006 targets once the paper is in ../Lit.

2026-11-20 — A3 pilot done; E3.7 identity defect found and fixed — 20 ns at 20 °C on the GPU
(10 hangs, all recovered; bridge threads stuck in `kfd_wait_on_events`). The OpenMM output
exchanged identical molecules every 84 000 steps (237 events); collective κ, t₊, L_ij were
right, self-diffusion 3.5× wrong. Fix on ucmd-engine branch `e37-identity` (tracker every 250
steps, permutation in checkpoints, emergency checkpoint now keeps its own step) plus
`python -m ucmd_bridge.repair`; the pilot repaired. Results: κ 0.42 ± 0.09 S/m, t₊ 0.29 ± 0.11,
D_Li 4.74 ± 0.20·10⁻¹¹ m²/s, ionicity 0.90 ± 0.19, EMC residence at Li⁺ ≈ 0.6 ns (report §3.5)
— evidence: `ucmd-engine/validation/e37-identity/REPORT.md`, bridge tests 23/23 — next: GPU
check of the fix after A4 (A4 runs on the old bridge and needs the repair), then the gate.

2026-11-20 — A1 done; association corrected — all ten pure-solvent densities: DMC, PC, MP
within 2 % of Table S2; EMC +2.9 % (25 °C) and EC −3.5 % (40 °C, where Table S2's liquid value
applies) fail (report §3.2). The automatic g(r) cutoff stopped at a noise dip inside the Li–P
peak; fixed (ucmd-analysis 6c1e368, test with the real shapes). Corrected: 77 ± 1 % of Li⁺ free
(not 93.5 %), 19.5 ± 0.9 % in contact pairs, 0.25 PF₆⁻ per Li⁺ (report §3.4) — evidence:
analysis tests 17/17 — next: pilot A3 (GPU, until about 06:10Z), then A4.

2026-11-19 — research plan, stage A (A1–A4, B1; D1, D4, D5 tools) — calculation plan and report
draft (`docs/research/calculation-plan.md`, `report/report.md`). Electrolyte NPT to 3 ns:
ρ = 1.1850 ± 0.0008 g/cm³ (−1.4 % vs Lehnert's model); the Li⁺ shell holds 3.7 EMC, 0.4 EC and
0.07 PF₆⁻, with 93.5 % of Li⁺ free. The B1 survey (`docs/research/forcefield-survey.md`) finds
no open copy of Lehnert's Maestro charges; the GROMACS OPLS-AA EC types are the closest open
candidate. ucmd-analysis `a1`: κ self/distinct split, clusters, shell, residence times — evidence:
analysis tests 14/14 (exact Markov-chain and pair-walk cases) — next: transport pilot A3 (GPU,
running), then A4 (queued), decision D1.

2026-11-18 — E3.7 / ADR 0012 / ADR 0011 — mixed precision admitted for thermostatted runs
(`ucmd-engine/validation/e37-precision`: PASS); study driver with watchdog, retry and ready
packages; LJ tail correction on (ADR 0009 amendment) — evidence: REPORT.md files, study tests
10/10 — next: overnight densities and the electrolyte NPT.

2026-11-17 — E3.7 (research plan, GPU first) — OpenMM backend on the Radeon VII through the
machine profile (`ucmd-engine/bridge`, branch `e37-openmm`; design/E3.7.md) — evidence:
conformance 1.3e-8 / 8.7e-8; same-state NVE identical for 0.5 ps; NVT T = 293.0 K after
replacing OpenMM's half-step integrators by the engine's; 22–34 ns/day; bridge tests in CI —
next: pure-solvent densities on the GPU (running), A1 analysis.

2026-11-17 — E2.7 (at the author's request) — C-rescale barostat, isotropic, on engine branch
`e27-barostat` (design/E2.7.md, decisions open for review); NPT study
`studies/2026-11-17_ec-npt-first-look` running (5 mixtures at 1.0 M × −10/20/50 °C, 20 ps) —
evidence: argon density vs OpenMM MonteCarloBarostat −0.15 % (1.0 σ), ideal-gas ⟨V⟩ and Var V,
bitwise NPT restart; engine 97 tests — next: the NPT study's densities; water validation.

2026-11-17 — B1.3 + B2.6 (Gate B2a feedback) — force-field templates DMC, PC, MP, FEC
(LigParGen 3.0.1, as EC/EMC; ADR 0009 amendment, approved by the author); all 35 test boxes in
ucmd-builder `examples/EC` build (8–49 s), pass `ucmd check` and give finite single points.
GUI: **Run…** right after Build (asks where to export the package); **Open run…** and
`start-gui.sh RUN` show any finished run again (plots, playback), also runs from `ucmd run`,
with the output paths taken from its run.toml. — evidence: builder 171 passed, 1 skipped;
headless real-engine check on the 5886-atom EC:DMC:PC 0.5 M box (minimize 41 s, 0.3 ps in 19 s,
reopened run plays 16 frames) — next: the author's hands-on test, testing.md §9 steps 5, 10, 11.

- 2026-11-13 — B2a — GUI preview (B2.1, B2.2, liquid B2.3, export B2.5, B2.6) and the engine's
  graceful stop and restart records — evidence: builder 110 tests (GUI job under Xvfb), engine
  91 tests, real-engine runs through the GUI code, screenshots checked; found and fixed a locale
  bug that zeroed RDKit XYZ coordinates under Qt — next: Gate B2a (hands-on), then E2.7
- 2026-11-13 — Gate E2 core — approved; engine `e2` merged (`cbe5f8c`); PLAN v1.5 (priorities
  after B2a) — next: B2a
- 2026-11-13 — M2a — `validation/m2a` (build → single points vs OpenMM → minimize → 10 ps NHC
  → restart → threads → NVE check) — evidence: REPORT.md PASS, engine `6106ba7` — next: Gate
  E2 core, B2a
- 2026-11-13 — fixes found by M2a — pair chunks from the atom count (bitwise restarts),
  exact float parsing of JSON (`float_roundtrip`), XYZ frames flushed; the thermo column
  `conserved_energy_kjmol` — evidence: new tests fail without each fix — next: M2a rerun
- 2026-11-13 — threads — rayon with fixed chunks and fixed-order sums; PME by planes — evidence:
  1/4/16 threads bitwise identical (unit test; LP57 box, 100 NHC steps); 7.5× on 16 threads —
  next: M2a
- 2026-11-13 — E2.6 — Nosé–Hoover chains, Langevin BAOAB, checkpoint v2 — evidence: canonical
  moments within statistics (1 ns; 10 ns `--ignored`), BAOAB harmonic positions exact, bitwise
  CLI restarts — next: threads
- 2026-11-12 — E2.0 — `force-field` provider, FIRE, `ucmd minimize` — evidence: LJ₇/LJ₁₃
  minima; 424-atom box minimized — next: E2.6
- 2026-11-12 — E2.1–E2.4 — bonded terms, nonbonded with exclusions, Ewald, PME — evidence:
  molecules vs OpenMM ≤ 3×10⁻¹⁴, Madelung 9×10⁻¹⁶, LP57 PME box 1.6×10⁻¹³ — next: E2.0
- 2026-11-12 — E2.R — libm, own samplers, scalar FFT, golden hash — evidence: CI reproduces the
  workstation hash — next: E2.1
- 2026-11-12 — E2 design — `docs/design/E2.md` (E2 core → M2a; no spec change; FIRE as
  `ucmd minimize`; NHC, BAOAB; deterministic threads proposed) — next: author approval, then
  E2 core, M2a, B2a
- 2026-11-12 — B1a — builder B1.1–B1.5, B1.8, XYZ export; oracle v1 — evidence: 83 tests, CI
  green; EC/EMC vs OpenMM-GROMACS to 1.5e-12; LP57 box runs in OpenMM — next: Gate B1a; E2
  design
- 2026-11-12 — B1 design approved — ADR 0009; testing guide — next: B1.1
- 2026-11-12 — B1 design — `docs/design/B1.md`:
  - force-field sources with registry, `library` and `gromacs-top`, and a source test kit;
  - working-horse proposal;
  - composition, packing with the Packmol PyPI wheel, export;
  - B1a/B1b split.

  Evidence: research notes in ADR 0008. Next: author approval, then B1a.

- 2026-11-12 — Gate 0 — approved; `phase-0` merged; `spec-v0.1.0` tagged; ADR 0008; PLAN v1.3
  — evidence: gate-0.md §7; CI green in all four repos — next: B1 design; Gate E1
- 2026-11-12 — E1 — engine E1.1–E1.12 on branch `e1` — evidence: gates/gate-e1.md
  (48 tests; LJ vs OpenMM to 1e-15; bitwise restart; argon 8/8) — next: Gate E1
- 2026-11-12 — P0.6 — E1 design — next: Gate 0 (E1 provisionally on branch `e1`)
- 2026-11-12 — P0.5 — four spikes — evidence: ADRs 0004–0007 with measured numbers — next: P0.6
- 2026-11-12 — P0.4 — validator + fixtures — evidence: 53 tests green, all 15 error codes
  covered, fixtures reproducible byte for byte — next: P0.5
- 2026-11-12 — P0.3 — spec v0.1 — evidence: ADR 0003; schemas valid Draft 2020-12 — next: P0.4
- 2026-11-12 — housekeeping — licence, CI triggers, URLs, commit identity, publish script —
  evidence: all checks re-run green — next: P0.3
- 2026-11-11 — P0.2 — audit confirmed and amended — evidence: reference-check 46/46 — next: P0.3
- 2026-11-11 — P0.1 — workspace and component skeletons — evidence: all checks green; guard
  rejects injected violations — next: P0.2
