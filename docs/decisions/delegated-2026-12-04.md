# Decision taken under the author's delegation, 2026-12-04 (open to overrule)

The author, 2026-12-04: "answer the Q7 question and apply the changes". Q7 is in
[route-plan.md](../research/ion-model/route-plan.md) §6: *which measured failure of route A starts the polarizable route, stated
before A runs?* Status: decided 2026-12-04 by the agent, for review. Nothing in this file chooses a force-field parameter or
starts a run.

## Q7 — the trigger for route C (explicit polarization, strategy M4)

**Decision.** Route C is opened (a design doc, then the author's approval; not a build) when the preconditions hold **and** one
of the two failures (T1, T2) is measured. All of it is measured after route A has been run with its three pair terms, on the
Gruber 1 M, 25 °C state point and the EC:EMC 1 M, 20 °C point.

**Preconditions (so that no solvent or density error is blamed on the ions).**
1. SC-7 (EMC refit) is done and the solvents pass their own checks.
2. ρ and V_φ of the electrolyte are inside the bands of route-plan §5.
3. ζ is fixed before the pair terms (route-plan §2 item 3).

**T1, transport.** The Onsager conductivity κ (formal-charge convention, the one comparable to a measurement) is lower than the
measured σ by more than **max(25 %, 2 × SEM)**, at both state points, where κ is the finite-size-corrected value:
- from the box-size series of V-2 (at least three sizes, the same protocol, extrapolated in 1/L);
- cross-checked with Yeh–Hummer using the **model's own** viscosity from V-1, never the measured one.

**T2, structure.** Either of:
- the EC share of the Li⁺ first shell stays outside the error of the DRS estimate although the Li–O terms are inside their QM
  bounds (route-plan §3A, §4);
- route A needs a fourth term, or a value outside the range a cited source supports, to hold ρ and V_φ.

**Not triggers.**
- The uncorrected κ or κ_NE (route-plan §3C: it would fire too early).
- The ζ-scaled κ (the model's own charges, not comparable to a measurement).
- A single replica, or any value inside its own block scatter.
- A failure of κ together with a model viscosity that is itself off by more than the band: that is a solvent problem first (SC-7).
- κ, D, t₊ or η used as a fit target. They stay out of every fit (strategy principle 2).

**Reasons.**
- **Why 25 %:** the experimental uncertainty is not the limit (Gruber SI: σ sd 0.038 mS/cm of 11.09, 0.3 %). Ours is: three 20 ns
  replicas give a κ standard error of about 15 % (current summary). A band narrower than twice that cannot be tested. This
  number is a judgement, to be overruled by the author; the rule "twice the SEM" is what matters.
- **Why the corrected value:** see the reading below. The size of the correction is as large as the gap.
- **Why T2 as well:** Maiti 2023 found that the polarizable model changes the Li⁺ neighbourhood and the Li–anion pairing, and agrees best
  with FTIR on the EC/EMC shell composition. A shell failure that survives the Li–O terms is the same physics.

**Reading today (indicative, not a result).** From the preliminary 25 °C results (`combined_prelim.json`, 3 × 20 ns):
κ = 0.60 ± 0.09 S/m and κ_NE = 0.69 ± 0.02 against 1.109 S/m measured (−46 %, −37 %). The Yeh–Hummer estimate in the summary,
with the **measured** viscosity, would raise each D by 0.41×10⁻¹⁰ m²/s (59 % of D(Li⁺)). Applied to κ_NE that gives about 1.01 S/m (−9 %),
and to κ at constant ionicity about 0.87 S/m (−22 %). This flatters the model: the model's own viscosity is probably higher, so the
true correction is smaller, and Yeh–Hummer corrects the self terms, not necessarily the distinct ones. So **T1 has not fired and
cannot be evaluated** until V-1 (model viscosity) and V-2 (box sizes) have run. Until then there is no case for a Drude build.

**What would change it.** A polarizable model that is open and runs on our GPU (see
[polarizable-sources.md](../research/polarizable-sources.md)) would lower the cost of C and could justify an earlier,
exploratory test of one published set as a *diagnostic* (not a trigger). That is the author's call.

**Reversible:** yes. It is a stated rule, not a run.
