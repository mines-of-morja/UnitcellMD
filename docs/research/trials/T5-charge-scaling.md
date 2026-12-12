# T5 — ion-charge scaling: fitted to κ, or from the refractive index

## Why it is contested

Lehnert fits ζ = 0.75 to κ, which makes κ an input. The electronic continuum correction (ECC)
gives ζ = 1/√n² from the solvent's refractive index, which keeps κ a prediction. The n_D sources are in the
ledger and give **ζ_ECC = 0.721** for EC:EMC 3:7 w:w ([zeta-ecc.md](../zeta-ecc.md); convention in
[ADR 0024](../../decisions/0024-zeta-from-refractive-index.md), accepted 2026-12-07). ECC's standard justification is for
ions in polar solvents; whether it carries over to carbonates is the open point (strategy M3).

## Status (2026-12-07)

- **Sources:** done. n_D of the solvents is in the ledger; ζ_ECC = 0.721 (zeta-ecc.md).
- **Runs: not submitted.** They wait for M2 (SC-7, the EMC refit) and for the refit solvent to pass its own checks
  and V-1 again (T4, next step). Strategy §6 S5 and S6 say the same: ζ is a last-resort test, and it needs the model
  that is chosen after S5. A ζ run on the current EMC would be fitted to a solvent that is about to be replaced.

## Plan (fixed 2026-12-07; the model is not chosen yet)

- **System:** the model that passes T2–T4 (the SC-7 refit is the candidate; not chosen here). 1 M LiPF₆ in EC:EMC
  3:7 w:w at 20 °C, NPT for the volume, then NVT production at that volume (Lehnert settings, as in the V-2 box).
- **Arms:**
  - ζ_ECC = 0.721, from the ADR 0024 rules (Lorentz–Lorenz, n_D at 589 nm; EC index at 25 °C is an estimate);
  - ζ = 0.75, Lehnert 2025 SI Table S3, for comparison.
  Both are recorded as transforms with provenance (ADR 0008 §4).
- **Replicas:** three per arm, 30 ns of production each (strategy S6). Cost: S6 gives about 40 GPU h for 3 × 30 ns
  of one arm, so the two arms are about 80 GPU h at the same rate (estimate, to be checked on the queue).
- **Measured:** κ (Onsager, formal-charge convention, with its error from the replicas); the first-shell EC count
  against the DRS bound of 2.2 ± 0.1 (T2 rule); contact-ion-pair fraction against Raman (sources from UnitcellMD#2);
  t₊ and D reported.
- **Pass criteria (fixed here, as in strategy S6):** κ within ±15 % of 0.84 S/m (Landesfeind 2019, Eq. 15, 1 M,
  20 °C), and the κ maximum within ±0.2 M of Landesfeind's.

**Decision rule:**

1. ζ_ECC is the default; it is not tested against κ. It is replaced only if its structure fails
   the fit-side data: the first-shell EC count against the DRS bound as in T2, and contact-ion-pair
   fractions against Raman (sources from UnitcellMD#2).
2. The κ obtained with ζ_ECC is the prediction and is compared with the pass criteria (κ ±15 % at
   1 M, 20 °C; κ maximum ±0.2 M). If it fails, the failure is reported as a result, and ζ fitted
   to κ (C1) becomes the stated fallback, labelled as a fit.
