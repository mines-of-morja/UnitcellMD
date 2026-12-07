# Results summary of 7 December 2026 (task V-6)

- **What:** the dated successor of [`../summary_261126`](../summary_261126), which stays unchanged. It answers every
  point of Jo's feedback of 27 November, sections 1–5. The preparation with the arithmetic per point is in
  [`../summary_261126-corrections`](../summary_261126-corrections).
- **Held under decision 12 of `publication.md`:** built, not sent.

## Build

```sh
UCMD_LOCAL_ROOT=/path/to/main/checkout HDF5_USE_FILE_LOCKING=FALSE \
    ucmd-analysis/.venv/bin/python docs/research/summary_261207/build.py
```

- **Output:** `out1/summary.html` and `out1/summary.pdf` (ignored by git). The PDF needs `chromium`.
- **`UCMD_LOCAL_ROOT`:** run output that stays local (study indexes, the pilot's transport file) and the ucmd-analysis
  repo are read from there. Defaults to this checkout.

## Where the numbers come from

No number is typed into the text.

- **The 26 November part of `build.py` is unchanged:** same sources, same numbers.
- **The successor part reads:**
  - V-1 `studies/2026-11-28_v1-viscosity-gk/result/` (`viscosity.json`, `transport_t2.json`);
  - V-2 `finite-size/v2.json`;
  - V-3 `studies/2026-11-28_v3-thermo-consistency/result.json`;
  - V-4 `density-c-T/v4.json`;
  - `summary_261126-corrections/check.json` (the integer-step bounds of Lehnert's boxes, the Fig. 3 crossings, ζ* as used
    before);
  - the SI's measured density points, `landesfeind-density/fig_s1_points.json` (from `digitize_fig_s1.py`);
  - `quoted.json`: sentences of our own reports, each checked verbatim at its pinned commit.
- **Old text:** `build.py` renders the 26 November template (commit `8afb504`, the version Jo read) from the same
  sources. It stops if any quoted old text in the corrections table does not occur verbatim in that page.

## Map of Jo's points

| Jo | Point | Answer | Section of the successor |
|---|---|---|---|
| §1 | finite-box row without a size | corrected: +6 % (V-2 fit) to +17 % (Yeh–Hummer with V-1's η) | 2, 3, 5 (#1) |
| §1 | "the known biases point the same way" | corrected: for κ_NE the box and the 1 fs bias nearly cancel | 2, 3, 5 (#2) |
| §1 | "the gap is in the mobilities, not in the correlations" | withdrawn: κ/κ_NE = 0.66 at infinite size; a measured D is still missing | Summary, 2, 5 (#3) |
| §1 | probe epsEMC ×0.85 "inside the band" | corrected: above the band once the box correction is applied | 2, 5 (#4) |
| §1 | M1 has no collective κ | corrected: V-2 gives one | 2, 5 (#5) |
| §1 | D not corrected for box size | corrected: D∞ from V-2 added | 2, 5 (#6) |
| §2 | time step and "+3.4 K" are one bias | corrected, Jo right: one row (V-3, ADR 0020) | 1, 3, 5 (#7) |
| §2 | the 0.5 fs runs still carry an offset | corrected: +1.7 K, twice the theory; cause open | 3, 5 (#8) |
| §3a | no salt-free run | corrected: V-4 measured ρ₀ | 1, 6, 5 (#9) |
| §3b | the straight line at the ends | corrected: 3 M against the SI's measured point; no measured point at 0.1 M | Fig. 3, 6, 5 (#10) |
| §3c | Lehnert's implied densities rest on an assumption | corrected: their SI S1.2 removes it; integer-step bounds | Fig. 3, 6, 5 (#11) |
| §4 | the t₊ reference is soft | kept, with a band of ±0.1 | 2, 5 (#12) |
| §5 | ζ at 1 M: 0.95 or 0.98 | corrected: 0.92 with V-4's ρ₀, both at 0.5 fs | 6, 5 (#13) |
| §5 | Fig. 3 crossing points | corrected: 1.8 M and 1.5 M | Fig. 3, 5 (#14) |
| §5 | water density "unexplained" | corrected: pressure budget; a remainder stays open | 1, 3, 5 (#15) |

Section 5 of the summary also lists two corrections of our own:

- **ADR 0020's "D +6 to +9 %" does not follow from its +3.4 K.** The same Arrhenius arithmetic gives +8 to +13 %;
  6–9 % belongs to Jo's 2.55 K. The ADR's number is for the author to correct.
- **The pilot's κ/κ_NE:** 0.88 from its transport file, not 0.90.

Jo's section 6 (the group's measurements) enters only through the ledger entry `gruber2026_si1_eta_rho_ec_dmc_emc_vc`.
