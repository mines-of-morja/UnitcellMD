# The G3 check: do the polarizable model's vibrations respond to Li⁺? (proposal for C1 and D8)

- **Status: proposed, not approved (2026-12-27).** Written by Claude Opus 5.5 (`claude-opus-5-5`), the author's agent,
  to close a gap that ucmd-analysis#10 found. Nothing is decided, no job is queued, no physical parameter is chosen.
  Every threshold below is a **candidate, the author's to set**, and has to be fixed before the segment is analysed.
- **Which G3.** Decision G3 of [delegated-2026-12-08-gruber.md](../decisions/delegated-2026-12-08-gruber.md) ("the QM
  Raman intensities are not run"). Not gate G3 of `docs/publication/roadmap.md` and not band G3 of
  [gruber-campaign.md](gruber-campaign.md) §7.
- **Reads with:** [polarizability.md](polarizability.md) §6–§7 (C1, D5, D8), [A10-raman.md](A10-raman.md) (§13–§14 on
  branch `claude/10-raman-open-points`), study `2026-12-08_gruber-vc-spectra` (G2), D1 of
  [delegated-2026-12-03.md](../decisions/delegated-2026-12-03.md).

## 1. The gap

- G3 runs the QM polarizability derivatives only for "a force field or a machine-learned potential whose vibrations
  respond to Li⁺" (delegated-2026-12-08-gruber.md, G3, "What would change it").
- The author's review of A10 (UnitcellMD#82, comment of 2026-12-14): "G2 showed that the present force field's bands
  neither sit where experiment has them nor shift on Li⁺ binding, so no CPU should go to the QM derivatives before then."
- Nothing defines the check. polarizability.md §6 (row C1) asks for T1, T2, T3, T6 and the Li⁺ shell; §7 (row D8) says
  "separate gate"; task POL-D5 asks for "density, viscosity, Onsager conductivity …, self-diffusion, Li⁺ shell"; C1 has
  no study README. A10-raman.md §13.2 item 4 and §14.2 (other branch) sketch it and leave the pass rule to the author.

## 2. What the check has to show, and why

A10.3 compares bound/free band areas with Morita 1998 and Uchida 2021 and positions with Phelan 2025 (A10-raman.md §8).
The bound share *of the molecules* needs no QM: it is a distance count, which C1 reports anyway (T6, Li⁺ shell).
What the QM ∂α/∂x add is a spectrum with the shape of the measured one, in which the bound share is a **side band**:
experiment reads it from a band that Li⁺ shifts (D1 of 2026-12-03, "Experimental view"). If the model's bound and free
molecules vibrate at the same frequency, the QM intensities give one band at the force field's position, and A10.3 adds
nothing to the structure count for about 1–3 CPU days (A10-raman.md §13.2, "compute"). So the check asks one question:

> Do Li⁺-bound molecules of the polarizable model put the band that experiment counts with at a higher frequency than
> free molecules, by a resolved amount of the measured order?

- **The shift is gated, not the position.** D1 item 4 makes no claim on absolute positions, and A10.3 can centre its
  windows on the model's own bands. The author's sentence of 2026-12-14 also names positions ("sit where experiment
  has them"); whether positions are gated too is question Q1 (§8). Positions are reported either way (§3.4).
- **Why a fail is likely for R0, and why the check is still worth one segment:** R0 keeps the OPLS-AA bonded terms
  (polarizability.md §3, `V_bonded (OPLS-AA)`; §3 table, row R0). On M1, which has no polarization, every strong band
  moved by at most 6.6 cm⁻¹ on binding and the ring bands by 0.0 cm⁻¹ (delegated-2026-12-08-gruber.md, G2; G2 README
  §4). Whether induced dipoles on the
  carbonyl change the ring force constants enough is not known; the segment costs minutes of GPU (§3.1).

## 3. The check

### 3.1 Data

- **Run:** one C1 replica of the R0 arm. After its NVT production, 60 ps more from its last checkpoint, same thermostat,
  no velocity redraw; positions and velocities every 2 fs (Nyquist 8340 cm⁻¹), float32, cores only (spec §5.4). A run
  of its own, outside the transport chain, as D1 item 5 asked.
- **Size:** 30 001 frames × 7036 atoms × 2 arrays × 12 B ≈ **5.1 GB**. (The "about 9 GB" of G2 and of A10-raman.md
  §13.2 and §14.2 belong to G2's larger Gruber box.)
- **Windows:** 10 ps, as G2 (3.3 cm⁻¹ per bin; Hann half-power width 1.44 bins ≈ 4.8 cm⁻¹, below the candidate threshold of
  §3.5). A continued run needs no skip: six windows. If velocities are redrawn, skip 10 ps as G2 did: five windows.
  Windows of 5 ps would widen the instrument line to about 9.6 cm⁻¹, more than the threshold.
- **Thermostat:** C0 runs Nosé–Hoover τ = 0.2 ps (C0 README §3, OPLS&Pol's 200 fs); G2 used 1 ps. Bound and free
  molecules share it, so the shift is compared under one thermostat; the README records the value.
- **Same analysis on later arms:** the R1 arm of C1 (D7) and, as a null test of the estimator, the M1 control (Q4).

### 3.2 Bound and free

- **Contact per frame** (A10-raman.md §13.1 point 1, recommended there; G2's script checked every 0.1 ps). A molecule is
  bound in a window if its carbonyl O is in contact in every frame, free if in none; mixed molecules are dropped (G2,
  and the author's review item 1 of 2026-12-14). A10.3 must use the same rule, so that the gate and the spectrum count
  the same molecules (Q5).
- **Cutoffs per species** (A10-raman.md §13.1 point 2): the first minimum of that species' g(Li–O carbonyl) from C1's
  own NVT, searched up to 0.45 nm; PF₆⁻ is paired by the Li–P contact-pair minimum, searched up to 0.55 nm (G4 of
  delegated-2026-12-08-gruber.md). The numbers go into the README before any spectrum is computed.

### 3.3 Spectra and band assignment (blind)

- **Spectra:** G2's `analyze.py` (per-molecule mass-weighted periodogram, Hann window, 8× padding, class average) and
  `peaks.py`, adapted: species from the package instead of the hard-coded Gruber list, contact per frame
  (`raman_model.block_membership` of ucmd-analysis), per-molecule band spectra kept for the bootstrap of §3.4. In C1's
  study folder, with tests, committed before the run.
- **Assignment before the bound spectra are looked at** (G2's lesson: windows from the experimental positions missed the
  model's bands, and `peaks.py` became post hoc; G2 README §4):
  1. compute the free spectra only;
  2. assign each band of §3.5 to one model peak: the free peak whose gas-phase normal mode of the same template has the
     same character (ring breathing, ring deformation, O–C stretch, A₁g); if no force-field normal-mode analysis
     exists by then, the nearest peak, said so;
  3. commit the assignment and the search windows (G2's ±25 cm⁻¹ free, ±40 cm⁻¹ bound, `analyze.py`);
  4. only then compute the bound spectra and the shifts.

  A band with two model peaks of comparable height inside its window counts as **not assignable** (§3.5).

### 3.4 The statistic

- **Shift:** Δν = mean over windows of (bound peak − free peak), G2's `shift_windows_mean`.
- **Error:** SE = the larger of (a) the standard error over windows (G2's `shift_windows_se`) and (b) a bootstrap over
  Li⁺ ions (resample Li⁺ with the molecules bound to them, recompute the pooled shift).
  - (b) is needed because the same molecules stay bound through most of the 60 ps (EC residence "tens of ps" on M1,
    [li-shell-experiments.md](../research/li-shell-experiments.md), "The definitions are not interchangeable"): the
    windows see spectral noise, not the spread between shells.
  - With five or six windows, ±2 SE covers about 88–90 % (Student t, 4–5 degrees of freedom). The rule keeps 2 SE
    knowingly; the t quantile is the alternative (Q3).
- **Reported with it:** bound and free counts per window; the free band's FWHM and Δν/FWHM (could a side band be
  separated as experiment does?); model position against experiment (Q1).

### 3.5 Bands and pass rule

| role | band, free → bound (cm⁻¹) | Δν_exp | source (ledger) |
|---|---|---|---|
| **decides** | EC ring, 893 → 904 | 11 | Phelan 2025, EC:EMC 3:7 (`raman_phelan2025_bands_ec_emc`; preprint); 894 → 904 in EC/DMC (`raman_uchida2021_ec_dmc`, Table 1) |
| reported; decides whether A10.3 claims this band | EC ring, 715 → 730 | 15 | Phelan 2025 |
| reported; decides whether A10.3 claims EMC's bound share | EMC, 928/937 → 946 | 9–18 | Phelan 2025 |
| reported only | PF₆⁻ A₁g (ν₁) ≈ 741, contact pair against unpaired | **none in the ledger** | Phelan 2025 prints one position, no paired value |

**Why the 893 band decides:** it is the band every Raman count of EC uses (Morita 1998, "EC ring deformation at
900 cm⁻¹"; Uchida 2021, 894 → 904), and EC's share of the shell is the comparison that matters most (T6;
li-shell-experiments.md, "EC preference").

**Pass rule for the deciding band** (candidate, the author's to set; f = 0.5 is the #10 agent's candidate,
A10-raman.md §14.2):

| outcome | condition | meaning with f = 0.5, Δν_exp = 11 cm⁻¹ |
|---|---|---|
| **pass** | Δν − 2 SE ≥ f · Δν_exp | Δν ≥ 5.5 cm⁻¹ + 2 SE |
| **fail** | Δν + 2 SE < f · Δν_exp, or Δν < 0, or the band is not assignable | resolved below the threshold, red-shifted, or no band to read |
| **inconclusive** | otherwise (the threshold lies inside ±2 SE) | a second replica's 60 ps segment, pooled with the first; that decision is final, no third segment |

The inconclusive branch is fixed now so that the segment is not extended until it passes.

**Per-band outcomes and what follows** (the QM job itself also needs D8, the author's confirmation of D1's route,
A10-raman.md §13.2):

| EC 893 | EMC | PF₆⁻ | action |
|---|---|---|---|
| pass | pass | any | QM ∂α/∂x for EC, EMC, PF₆⁻ at D1's level; A10.3 on this segment with EC's and EMC's bound shares |
| pass | fail | any | QM for all three: EMC and PF₆⁻ bands lie in the 600–1100 cm⁻¹ headline window (D1 item 1), so the total spectrum needs their intensities; PF₆⁻ is the cheapest species (A10-raman.md §13.2). A10.3 claims EC's bound share only; EMC is reported as "no response" |
| pass | any | no resolved shift | as above; ion pairing is reported from the structure (Li–P contact pairs), not from ν₁ |
| fail or not assignable | any | any | no QM job: G3 stays unmet for this model (§5) |
| inconclusive | | | second replica, once (above) |

EC fails and EMC passes: recommended **fail**. EMC's band is a doublet that merges on binding, and the ledger has no
Raman count for EMC (Phelan prints positions, no areas). The author may decide otherwise (Q6).

## 4. Is one replica of 60 ps enough?

**Counts** in the 7036-atom box: 47 Li⁺, 47 PF₆⁻, 168 EC, 332 EMC ([lehnert2025-si-notes.md](../lehnert2025-si-notes.md),
Table S1). On M1, EC makes 0.39–0.47 contacts per Li⁺ and EMC 3.71 (A10-raman.md §13.1 point 2, from
`docs/research/report/report.md`): about 18–22 EC in contact at a time. Bound through a whole 10 ps window: **assumed
10–20 EC**, about 130 free. G2 had 45–61 bound EC in the larger Gruber box (G2 README §4). R0's EC preference is not
known. PF₆⁻: G2 had 5–12 paired; **assumed ≤ 10**.

**From G2's committed results:** `result/peaks.json` holds the pooled shifts, without errors. The window errors were in
`result/vdos.json`, which is not committed and was not found on this machine. G2's README §4 gives the ring and
O–CH₃ shifts as "0 ± 1 cm⁻¹". The three strongest EC peaks (664, 871, 1222 cm⁻¹) have pooled shifts of 0.00, +0.02 and
−0.03 cm⁻¹ with 45–61 bound EC. That fits a noise well below 1 cm⁻¹ at that count, if their true shift is zero, which
cannot be told apart.

**Synthetic estimate** ([pol-g3/shift_precision.py](pol-g3/shift_precision.py), 200 trials per cell, about 2 CPU
minutes): one Lorentzian mode per molecule (the fewest degrees of freedom, so conservative), bound and free at the same
centre, G2's estimator, five 10 ps windows, 130 free molecules. Noise of the shift in cm⁻¹, true scatter of the mean
shift / median window SE:

| intrinsic FWHM (cm⁻¹) | 5 bound | 10 bound | 20 bound | 45 bound |
|---|---|---|---|---|
| 3 | 0.43 / 0.35 | 0.27 / 0.23 | 0.18 / 0.17 | 0.14 / 0.12 |
| 6 | 0.77 / 0.69 | 0.53 / 0.48 | 0.40 / 0.37 | 0.25 / 0.25 |
| 12 | 1.30 / 1.27 | 1.17 / 1.04 | 0.90 / 0.83 | 0.68 / 0.62 |
| 24 | 2.32 / 2.32 | 2.01 / 1.93 | 2.02 / 1.81 | 1.61 / 1.39 |

Command: `python3 docs/design/pol-g3/shift_precision.py --trials 200` (seed 1, NumPy 2.5.5). The scatter itself is
known to about 5 % at 200 trials.

**Reading:**

- For an intrinsic band width up to 12 cm⁻¹ and at least 10 bound EC, SE ≤ 1.2 cm⁻¹, so 2 SE ≈ 2.4 cm⁻¹ or less against
  a candidate threshold of 5.5 cm⁻¹: **the threshold decides, not the noise.** One replica of 60 ps is enough.
- At 24 cm⁻¹ width, SE ≈ 2 cm⁻¹ and a pass needs Δν of about 9.5 cm⁻¹, nearly the full measured shift. Then the
  inconclusive branch (a second replica, SE/√2) is the remedy.
- The window SE runs up to about 15 % below the true scatter for broad bands; one more reason for §3.4's larger of two
  errors.
- The model's band widths are not known: `vdos.json` is missing, and C1's EC template is not G2's (§6). The free FWHM
  is reported (§3.4), so the estimate can be checked against the real segment.
- Not covered: background from neighbouring modes, and shell-to-shell spread (§3.4 (b)). 60 ps does not renew the Li⁺
  shells. The check asks whether bound molecules vibrate differently, which needs no renewal; it is not a count.

## 5. On a fail

- **Not a route back to D8.** D8 chooses where α comes from (QM or Drude). Neither source changes the frequencies,
  which come from the bonded terms and the forces (A10-raman.md §13.2, "Neither route repairs what G2 found"). D8's
  confirmation still un-parks the software (A10-raman.md §14.1).
- **What stops:** the QM ∂α/∂x job and A10.3 for this model. The miss goes into C1's README result and into A10.
- **What goes on:** the same check on every later model arm at the cost of one segment, first C1 with R1 (D7). A pass
  there queues the QM job then.
- **A model revision for vibrations is not in the plan.** R0 and R1 keep the OPLS-AA bonded terms (polarizability.md
  §3). Bands that respond to Li⁺ need intramolecular terms that depend on the environment (a machine-learned
  potential), or vibrations from QM on Li⁺ shells cut from the MD (cluster normal modes or short ab initio MD; G3
  "What would change it"; `docs/research/summary_260412/build.py`, Raman item). Either is a new design and the
  author's decision, not a parameter change.
- **Recommended on a fail:** close ucmd-analysis#10 with the core and the assembly merged, and move the intensity run to
  a new issue gated on this check, as A10-raman.md §13.2 item 4 offers.

## 6. Dependencies

- **C0 (POL-D4):** arm L stopped on 2026-12-23 (run `dmc_200/T25C` marked failed, exit 0); five C0 jobs wait behind
  it, and C1 comes after C0. Not diagnosed here.
- **EC template (RV-14, done 2026-12-27):** R0 and R1 pin their library templates by SHA-256; which EC they use once
  Caleman's is in the set stays the author's choice (`docs/tasks.toml`, RV-14 result). The ring bands depend on the
  template. The assignment of §3.3 holds for the pinned template only; a template change means a new check. G2's band
  positions were measured on M1's templates and do not carry over.
- **D8** (the author's confirmation of D1's route) gates the QM job, not the segment.

## 7. Where it goes

- **C1's study README** (POL-D5) adopts §3 as its spectra-segment section, and fixes f, the SE rule and the band
  assignment before the segment is analysed.
- **polarizability.md** §6 and §7 point here (rows C1 and D8, marked proposed).
- **A10-raman.md** §14.2 could point here once its branch is merged.

## 8. Questions for the author

| | question | recommendation |
|---|---|---|
| Q1 | Gate positions too, as the sentence of 2026-12-14 could be read ("sit where experiment has them")? | no: report them. D1 item 4 makes no claim on positions, and the bonded terms are not refitted in this campaign, so a position gate would only be decided by the template |
| Q2 | f, the fraction of the measured shift, and Δν_exp (Phelan's 11 for EC:EMC, or Uchida's 10 for EC/DMC) | f = 0.5 as the #10 agent proposed, Phelan's 11 cm⁻¹ (same solvent; preprint, so Uchida's 10 as the cross-check) |
| Q3 | 2 SE, or the t quantile for 5–6 windows (2.6–2.8 SE) | 2 SE with SE the larger of window SE and Li⁺ bootstrap; the inconclusive branch absorbs the borderline cases |
| Q4 | Run the same 60 ps on the M1 control as a null test of the estimator? | yes: fixed charge, minutes of GPU, about 5 GB; G2 predicts no shift, so a "pass" there would show a broken analysis |
| Q5 | Contact rule: every frame (A10-raman.md §13.1 point 1) or G2's 0.1 ps | every frame, the same as A10.3 |
| Q6 | EC fails, EMC passes: pass or fail? | fail (§3.5) |
| Q7 | One replica, second only if inconclusive | yes (§4) |
| Q8 | PF₆⁻: keep it report-only, or add a ledgered contact-pair ν₁ shift before the run? | report-only unless a source is ledgered first; no number is set here |
