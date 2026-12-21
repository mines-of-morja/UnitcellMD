# Trials: contested choices decided by a test

A trial settles a choice that is not a clear improvement: two (or more) ways are defensible and
the literature does not decide between them. Both ways are run, and a test fixed in advance picks
one. Author's request, 2026-11-21.

## Rules

1. **Written before the runs.** Question, options, test, metric and decision rule go into
   `T<n>-<name>.md` and are committed before any run starts. The commit time is the record.
2. **The test never uses transport agreement.** κ, t₊ and D are our test data (publication.md,
   rule 1). Choosing the option that matches them is fitting by another name. A decision may use:
   - whether the difference matters at our precision (if not, the simpler or standard option
     wins and the other becomes a stated band);
   - internal consistency (an identity that must hold, a sum rule, frame invariance);
   - data on the fit side of the ladder: QM, pure-liquid density and ΔH_vap, structure (shell
     composition against dielectric, Raman, NMR).
   Transport numbers from the runs are reported, never used to choose.
   *2026-12-21, after [ADR 0027](../../decisions/0027-ab-initio-first.md) (decision b):* for a choice inside the predictive
   model, the last item shrinks to QM. Measured density, ΔH_vap and structure are validation there and do not choose. The
   ban on transport stands, and the decided trials stay decided.
3. **Both options run under the same protocol**, with replicas where the noise needs them.
4. **Results go into the same file**, below the plan, with commands and versions; the losing
   option stays documented (rule 5 of publication.md).
5. **The author confirms the decision.** A convention that sticks becomes an ADR.
6. **Run length must be worth it** (author, 2026-11-21). Simulation cost grows with the
   simulated time, and short runs often show the relevant effect already. So:
   - the plan justifies the length from measured time scales (residence times, relaxation
     times, the time a property takes to settle), not from habit;
   - every long run reports how much of it was needed: the property against time in windows,
     and the time after which it stays within a stated tolerance of its final value;
   - that measured time sets the length of later runs of the same kind, so the second run of a
     kind is shorter whenever the first one shows it can be.
7. **Discussion:** each trial has a GitHub issue labelled `discussion` in UnitcellMD, where
   anyone, Jo and his agents included, can argue for another option or another test before the
   runs. After the runs, the issue gets the result and is closed when the author confirms.

## Trials

| ID | question | needs | state | discussion |
|---|---|---|---|---|
| [T1](T1-tplus-frames.md) | t₊ frames: ion-volume convention; per-solvent frames; is the note's Eq. (2) right? | pilot trajectory (CPU) | **decided** (ADR 0013) | [#6](https://github.com/mines-of-morja/UnitcellMD/issues/6) |
| [T2](T2-ec-model-1M.md) | EC model M0 (LigParGen) or M1 (OPLS-AA, Caleman) at 1 M | 6 GPU runs | **decided**: M1 (ADR 0014) | [#7](https://github.com/mines-of-morja/UnitcellMD/issues/7) |
| [T3](T3-density-protocol.md) | transport at the model's own density (NPT) or at the measured density (NVT) | arm (b), 3 NVT runs (GPU); arm (a) is V-2 1x (Amendment 2) | **decided: rule 2** (D +23–26 % for Li⁺, EC, EMC at the measured density): fix on the fit side (M2, SC-7), production stays NPT | [#8](https://github.com/mines-of-morja/UnitcellMD/issues/8) |
| [T4](T4-slow-ions.md) | slow ions: solvent too viscous, or Li⁺ bound too strongly | V-1 (Green–Kubo η) | **decided**: (a) solvent too viscous, next M2 | [#9](https://github.com/mines-of-morja/UnitcellMD/issues/9) |
| [T5](T5-charge-scaling.md) | ion-charge scaling ζ fitted to κ, or from the refractive index | a model that passes T4 (M2, SC-7: no candidate) | **run dropped** by the author 2026-12-09 (polarizability.md Q7: M1 at ζ = 0.75 is the control; ions at ±1 in iteration 2). **Decided 2026-12-19: superseded**; revive conditions in the file | [#10](https://github.com/mines-of-morja/UnitcellMD/issues/10) |
| [T6](T6-li-carbonyl-correction.md) | first-shell correction: one Li⁺ σ (ECC-R) or a pair-specific Li⁺–O(carbonyl) term | QM clusters (CPU); ωB97M-V single points; for B, spec per-pair overrides (approved, ADR 0015) | **decided 2026-12-19**: stages 2–3 superseded by POL-R1's Li⁺ pair variants S/P; stage 1 kept as R1's cluster check (L7), its single points released and queued | [#11](https://github.com/mines-of-morja/UnitcellMD/issues/11) |
