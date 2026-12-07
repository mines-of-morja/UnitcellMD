# Decisions taken under the author's delegation, 2026-12-08 (open to overrule)

The author, 2026-12-08, on the two findings of V-6: "Go ahead and make informed decisions to fix the issues while keeping
the project scope in sight." Status: decided by the agent (session unitcellmd-48), for review. Nothing in this file
chooses a force-field parameter, changes `spec/`, or pushes to `main`.

## D1 — ADR 0020 item 5 corrected in place, not superseded

**Finding.** Item 5 gave the 1 fs D bias as "+6 to +9 % at Ea 16–25 kJ/mol" for slow modes at +3.4 K. With
exp(Ea ΔT/(R T²)) − 1 at 293.15 K, +3.4 K gives +7.9 to +12.6 %. The printed range is the factor for 2.55 K
(+5.9 to +9.3 %), the shift Jo derived from Δt² scaling (Jo's section 2). It was a slip in arithmetic, copied into the
V-3 README, trial T3 and the task board.

**Decision.** Correct the number in the ADR and in each copy, and mark each correction with its date and the old value.
No new ADR: the decision (BAOAB for statics, the lowered Nosé–Hoover target for transport) does not depend on this number,
and `docs/decisions/README.md` keeps superseding ADRs for changed decisions. The corrected range is computed in
`docs/research/summary_261207/build.py`, so it is not typed by hand again.

**What follows.** The 1 fs runs (T2, the scan, the pilot, V-2, T3's two arms) carry a D band of +8 to +13 %, not +6 to
+9 %. V-6 already uses the corrected range (net effect on κ_NE with the box correction: −6 to +8 %). T3 compares two arms
with the same bias, so its decision is unaffected.

**What would change it.** A measured activation energy of D for this model outside 16–25 kJ/mol. The range then follows
that value.

## D2 — Logan 2018 (A21) viscosities checked against the paper

**Finding.** The ledger entry `logan2018a21_eta_ec_emc_3_7` (η of LiPF₆ in EC:EMC 3:7 w:w, 0 and 1.0 mol/kg,
10–40 °C; EMC 0.65 cP) was an agent's transcription of 2026-11-27, marked `checked_vor: false`. V-1's "model η is
4.2× experiment" rests on it.

**Decision.** Read the open-access paper (CC BY 4.0) page by page: Tables II–V, row EC:EMC:MA 30:70:0, and Table I with
its footnote b (ref. 26, Barthel & Gores, *Handbook of Battery Materials*, 1998, p. 457). Each of the nine values matches
as printed, and the stated uncertainty is 2 % of the measured value (p. A24). The entry is now `checked_vor: true`. The
PDF is not committed, and it is not added to `../Lit` (the author's folder).

**What follows.** V-1's ratio stands. The 5–8 % offset of Lehnert's Arrhenius fit (SI Table S8) from these tables is on
the fit side: Lehnert cite Logan A3350, which shows the data only as figures. Compare models with the table values.
