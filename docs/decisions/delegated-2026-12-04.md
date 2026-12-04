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


---

# Second set, 2026-12-04 (author: "work on the open questions and make decisions that fit into the project")

Status: decided by the agent for review, open to overrule. Each item says what it rests on and what would change it. None of them sets a force-field value or starts a GPU run.

## Q9, the bands for the ion model (route-plan §5) — **adopted as proposed**

ρ at 1–3 M and 10–50 °C ±0.5 %; V_φ at 1 and 3 M ±3 cm³/mol; Li–O(carbonyl) first peak ±0.05 Å of the neutron value; EC per Li⁺ inside the error of the DRS estimate.
*Why:* they are the project's own measurement limits (the density fit's ±0.6 %, the time-step band 0.2–0.3 %), stated before route A runs. *Would change it:* a second reading of Self 2024 (the DRS value) or V-4's reading of V_φ.

## A8–A10 and B2e, the five questions of `docs/design/A8-spectra-and-stefan-maxwell.md` §8

1. **Placement: `ucmd-analysis`, not `ucmd`.** One rule of CLAUDE.md. Reversible by ADR only.
2. **Quantum correction:** the tables carry **both columns** (classical and harmonic-corrected); headline numbers are the **classical** ones, because the correction is a model assumption; the effect on band-area ratios is stated beside them.
3. **Polarizability-derivative file:** analysis-private, written by `tools/qm`. It moves into the spec as an additive version only when a second consumer exists.
4. **Disk:** the first segment is **50 ps** (positions and velocities every 2 fs, about 8 GB), not 100 ps; frequency resolution is not the limit, statistics are. A second segment from a different equilibrium frame is run **only if** the block spread of the bound/free band-area ratio exceeds 25 % of its value (rule fixed now; no extension after seeing a result).
5. **Stefan–Maxwell reference values:** **none from the literature**. The library has no published Đ_ij for this system (Lehnert 2025 only mentions the method; Bergstrom 2021 only cites Villaluenga 2018 on *negative* Stefan–Maxwell coefficients, in its reference list, not read). The checks are the ones of A8: round trip (done), synthetic known-Đ trajectory, Einstein against Green–Kubo. Negative Đ_ij are not an error in themselves; 1/Đ_ij is reported next to Đ_ij.

*State of A8:* items 1–3 are implemented on `ucmd-analysis` (`stefan_maxwell`, `ucmd-analyze stefan-maxwell`, round-trip test, 1/Đ reported) and were merged into `ucmd-analysis` `main` on 2026-12-04 (`fa58967`, 71 tests, ruff clean, not pushed). A8.2 and A8.3 and all of A9, A10, B2e are not.

## The evidence for Q7 is waiting for CPU analysis, not for the GPU

V-1 (viscosity) and V-2 (box-size series) have finished runs and **no analysis**: their READMEs still say "none of the runs exists". **Decision:** analyse them now, as CPU queue jobs (`j20261204-195104-03d2` V-2, `j20261204-195505-661c` V-1). V-1's validity condition 4 (water Green–Kubo on the GPU against Wu 2006) passed; its judgement is taken from the queue log (the raw output was lost, see below). The V-2 NVT runs predate ADR 0020 (Nosé–Hoover at T₀): their slow modes are about 3.4 K warm, which the analysis states beside the result. The model's η and the box-size slope are the two numbers that decide whether T1 of Q7 can fire.

## GPU order (the p0 reruns are the author's and go first)

Unchanged: p0 reruns, then the T_com checks of replicas 2 and 3 (p5), then the second Gruber NVT batch (p4, about 57 h). *Why the batch stays:* three more 20 ns replicas halve the variance of κ, and Q7's band (2 × SEM) is limited by it. SC-7 (EMC refit) stays behind because its first fit needs the V-1 reading (is EMC also too viscous?), which is a CPU analysis now.

## DMC and VC

- **DMC** (+2.3 % density, fails ±2 %) remains the held-out test of SC-7's EMC factors; no change to DMC before that result.
- **VC** has no neat-liquid check. **New task SC-9** (literature first): density and ΔH_vap of vinylene carbonate with sources into the ledger, then one neat NPT run. No VC value enters a result as validated until then.

## Polarization

- **Go ahead** with the data transcription (`docs/research/opls-pol/`, done, all checks pass) and with the gas-phase diagnostic **designed** in `docs/design/M4-drude-diagnostic.md` (CPU, no GPU, no spec change). Task **M4-0**.
- **Not decided here:** the polarizable route proper. Q7 stands; V-1 and V-2 decide it.
- **No contact with the authors** (author's decision); the SI licence stays an open point.

## A mistake of the agent, for the record

On 2026-12-04 the agent removed merged-branch worktrees. That deleted the ignored raw output of the V-1 water run (`ucmd-engine-visc/.../out`) and removed the build that the queued T_com checks (`chain/tcom_check.sh`) use. **Fixed:** `ucmd-engine-consist` restored at 36b2837 and rebuilt; the V-1 judgement is in the queue log and in the report. The raw water trajectory is gone; re-running would cost two GPU jobs of about 2 h and is not planned.
