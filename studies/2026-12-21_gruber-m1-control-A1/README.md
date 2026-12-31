# M1 control of the Gruber campaign, set A1: 1 M at -20, -5, 10, 25 and 45 °C (planned 2026-12-21)

**Status: done; result in §6 (2026-12-31).** §1 to §5 are as written before the first run. Design:
`docs/design/gruber-campaign.md` §5, §6 and §10 (B1, item 4: "the M1 control on A1 may run before"). Task GRU-4. The author
approved it on 2026-12-21, under one condition: it starts only if the engine check passes (§3). It passed (reading A).

## 1. Question

What does the frozen fixed-charge model M1 (ζ = 0.75) give for ρ, η, σ and their temperature dependence, on the
campaign's own composition and box? R1 is later run with the same boxes and lengths, so the difference between
the two is the effect of the model and not of the setup.

M1 is known to be too slow (1 M, 25 °C: η 2.5 times (2.7 before #119) and σ 0.49 of the measured value, on an older
composition with 12 975 atoms). This study does not test whether M1 is good. **No parameter is chosen from its results** (ADR 0027).

## 2. System and protocol

1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, 500 carbonates, three packings: the recipes
`../2026-12-12_gruber-campaign/recipes/m1_c100_n500_s{1,2,3}.toml`. Common to all runs: 1 fs, no constraints, PME 10⁻⁵,
cutoff 1.4 nm with LJ tail, HIP mixed. `control.py` writes every input.

| stage | per temperature | protocol | from |
|---|---|---|---|
| `npt` | 3 × 3 ns | Langevin BAOAB γ = 1/ps, 1.01325 bar; ρ from the last 2 ns | design §6.1 |
| (in `npt`) | 1 × 20 ps | ΔT_half from the forces, skip 5 ps; T_set = T₀ − (2/3) ΔT_half | ADR 0020 |
| `nvt` | 3 × 30 ns | Nosé–Hoover τ = 0.1 ps at the replica's mean NPT volume; a frame every 2 ps; skip 0.5 ns | design §6.2 |
| `gk` | 6 × 1 ns (25, 45, 10 °C) or 6 × 2 ns (-5, -20 °C) | Nosé–Hoover τ = 1 ps, pressure tensor every 3 fs; starts at 15 and 30 ns of each `nvt` run | design §6.3 |

- The Green–Kubo length follows the design's rule on the *measured* viscosity (≤ 5 mPa s: 1 ns, else 2 ns).
- 25 °C starts from the minimized packings. The others follow the design's chains, replica by replica: 25 → 45 and
  25 → 10 → -5 → -20 °C, each from the end of the neighbouring NPT run.
- **Not included** from the design: the 1 ns runs at the measured density, and the 10 fs Green–Kubo segment for L_ij at the
  anchor. Both have no band and can be added from the packages of this study.

## 3. Start condition

`control.py gate` runs the analysis of `2026-12-21_emc-openmm-crosscheck` (#105, D1) unchanged and passes only on its
**reading A** (plain OpenMM and our engine agree within 2 SE on neat EMC). On reading B or C, or if a run is not valid, no
job of this study starts, and the author decides.

## 4. Analysis and readings (fixed now)

As design §6: ρ, σ (Onsager, formal charges ±1), D_i, t₊, Đ_ij, ion pairs, and η (Green–Kubo, `ucmd-analysis viscosity`,
segments of 300 ps, 600 ps for the 2 ns runs). Errors over the three replicas.

- **Validity:** T_com of every `nvt` and `gk` run within 2 SE or 0.5 K of T₀ (ADR 0020). Transport is reported only where
  the MSD of every ionic species has a log–log slope ≥ 0.9 over the fit window; η only where τ₂ < t_cut, else a lower bound.
  At -20 and -5 °C this may well fail: M1 is about three to four times too viscous. "Not diffusive" is then the result.
- **Bands** G1, G3 and G4 of design §7 are printed next to M1's values. They judge R1, not M1.
- **Against the older M1 runs** at 25 °C (12 975 atoms, slightly different composition): within 2 SE, or the difference is
  reported as a box or composition effect.

## 5. Running

Data on ext4 (`~/ucmd-runs/2026-12-21_gruber-m1-control-A1`, linked from `studies/`). From the UnitcellMD root:

    python3 studies/2026-12-21_gruber-m1-control-A1/control.py submit --d1 D1_STUDY D1_RUNS --after D1_JOB...

This queues `prep` (build and minimize, CPU), the gate (CPU, after `prep` and the engine check) and the 25 GPU jobs.

Priority -1: these jobs fill the GPU only when nothing else is ready. A stopped job continues from its checkpoint, a
finished run is skipped. **Cost:** 7.5–12.8 GPU days (design §8); disk about 45 GB.

## 6. Result (2026-12-31; written by Claude, for the author to check)

All 65 runs are complete (last one: `gk` Tm20_s3b, 2026-12-30), about 6 GPU days. `analyze.py` applies §4 and writes
[`result/result.json`](result/result.json): every replica, window, run id and code commit is there.

**In short.** M1 gets the density right (within 0.4 %) and is 2.3 to 4.6 times too viscous. The viscosity error grows on
cooling. Conductivity can be reported only at 25 and 45 °C, where it is 0.48 and 0.63 of the measured value.

| T / °C | ρ / g cm⁻³ (against measured) | η / mPa s: ± segments (± replicas) | measured η, ratio | β Li⁺ / PF₆⁻ | σ / mS cm⁻¹ | measured σ, ratio |
|---|---|---|---|---|---|---|
| 45 | 1.2064(4) (+0.01 %) | 4.53 ± 0.47 (± 0.16) | 1.94, 2.33(24) | 0.98 / 0.98 | 9.47 ± 2.13 | 14.99, 0.63(14) |
| 25 | 1.2276(2) (−0.13 %) | 6.85 ± 0.65 (± 0.83) | 2.83, 2.42(23) | 0.93 / 0.94 | 5.35 ± 1.00 | 11.09, 0.48(9) |
| 10 | 1.2445(1) (−0.16 %) | 10.6 ± 1.3 (± 1.7) | 4.02, 2.64(32) | 0.86 / 0.91 | not diffusive | 8.25 |
| −5 | 1.2604(3) (−0.28 %) | 24.8 ± 3.1 (± 1.6) | 6.21, 4.00(50) | 0.84 / 0.90 | not diffusive | 5.72 |
| −20 | 1.2764(7) (−0.37 %) | 50.4 ± 6.8 (± 5.8), see below | 10.85, 4.6(6) | 0.74 / 0.79 | not diffusive | 3.33 |

Measured: Gruber SI1 at 1 M (ledger `gruber2026_si1_eta_rho_grid`, `gruber2026_si1_sigma_grid`). Errors of ρ and σ are
standard errors over the three replicas.

**Two errors for η.** §4 asks for errors over the three replicas. V-1's method gives a bootstrap over all segments. Both are
in the table; ratios use the bootstrap. The replica error is the same fit (same window and weights) on each replica's
segments. It rests on three numbers, and at 25 and −5 °C one replica has only one run left.

### Readings of §4, by the letter

- **T_com:** all 15 `nvt` runs pass. Two `gk` runs fail and are left out: T25_s3a (297.13 ± 0.47 K, −1.02 K) and Tm5_s1a
  (267.50 ± 0.16 K, −0.65 K). So 25 and −5 °C rest on five runs, the others on six.
- **Transport (β ≥ 0.9 for both ions):** reported at 25 and 45 °C. At 10, −5 and −20 °C the result is "not diffusive".
  (PF₆⁻ at −5 °C is 0.896 before rounding.) The fits there give 3.26(31), 1.30(18) and 0.47(5) mS/cm. These are not
  conductivities of the model, and no reading uses them. β is one straight line over the fit window (0.59
  to 2.95 ns). At 25 °C it passes in every replica, but between neighbouring lags the slope falls to 0.86 (Li⁺) and 0.88
  (PF₆⁻), so 25 °C is close to the limit.
- **η (τ₂ < t_cut):** passes at all five temperatures.
- **−20 °C passes only just, and the value is weak.** τ₂ = 74.4 ps against t_cut = 81.4 ps with all six runs. If any one of
  s1b, s2a, s3a or s3b is left out, the same rule gives only a lower bound (without s3b: ≥ 46 ± 5 mPa s, the state before
  the last run ended). The model-free check, the running integral at t_cut/2, gives 21.4 ± 1.6 mPa s, less than half of
  the fit. At t_cut the fitted curve has reached two thirds of its final value; the last third is extrapolation.
- **Bands of design §7 (they judge R1; for M1 they are only shown):**
  - G1, ρ ± 1 %: inside at all five temperatures.
  - G3, η ± 20 %: outside at all five.
  - G4, σ ± 15 %: outside at 25 °C, undecided at 2σ at 45 °C.

### Transport at 25 and 45 °C, and the older M1 box

The older box has 12,975 atoms at 1.030 mol/L (design §2.1; η from `../2026-12-16_gruber-vc-viscosity-gk-T` §5). The new one has
6485 atoms at 0.997 mol/L (25 °C). D in 10⁻¹⁰ m²/s, as simulated.

| quantity | 45 °C | 25 °C | older box, 25 °C | new − old, in SE |
|---|---|---|---|---|
| ρ / g cm⁻³ | 1.2064(4) | 1.2276(2) | 1.2298(3) | **−6.0** |
| η / mPa s | 4.5(5) | 6.9(6) | 7.2(1.4) | −0.2 |
| σ / mS cm⁻¹ | 9.5(2.1) | 5.3(1.0) | 5.4(7) | −0.1 |
| σ, Nernst–Einstein | 12.0(1) | 6.5(3) | 6.7(1) | −0.8 |
| t₊, centre of mass / solvent frame | 0.57(22) / 0.52(25) | 0.33(5) / 0.24(6) | 0.56(19) / 0.50(21) | −1.2 / −1.2 |
| D Li⁺ / PF₆⁻ | 1.37(5) / 2.10(2) | 0.674(14) / 1.062(63) | 0.673(17) / 1.068(24) | +0.1 / −0.1 |
| D EC / DMC / EMC | 3.30(4) / 2.59(4) / 2.30(5) | 1.791(14) / 1.320(14) / 1.188(19) | 1.767(18) / 1.280(12) / 1.204(18) | +1.1 / **+2.2** / −0.6 |
| free Li⁺ fraction | 0.820(4) | 0.862(3) | 0.846(3) | **+3.7** |

- **Within 2 SE:** η, σ, t₊, the ions' D, EC and EMC.
- **Outside, so reported as a box or composition effect (§4):** ρ, D of DMC (+3 %) and the free Li⁺ fraction. For ρ the
  composition is enough: Gruber's measured ρ(c) gives −0.003 g/cm³ for 3 % less salt, against −0.002 found. For the free
  Li⁺ it is not: mass action with the older box's constant would give about 0.85. The two are not separated further here.

**Ion pairs** (contact up to the first minimum of g(Li–P), searched at r ≤ 0.55 nm in each run: 0.44 to 0.48 nm). The free
Li⁺ fraction is 0.820(4), 0.862(3), 0.870(6), 0.902(8), 0.9242(2) at 45, 25, 10, −5, −20 °C: more pairs in the warm liquid.
K_a^MD = 0.268(9), 0.185(6), 0.171(10), 0.121(12), 0.0888(2) L/mol. Pairs exchange more slowly in the cold (not measured here),
so the errors there are probably too small.

**Stefan–Maxwell**, solvents as one species, 1/Đ in 10⁹ s/m² with the bootstrap error over the replicas:

| pair | 45 °C | 25 °C | older box, 25 °C (16–84 %) |
|---|---|---|---|
| Li⁺–solvent | 10.4(6), Đ = 0.96 × 10⁻¹⁰ m²/s | 27.3(5.2), Đ = 0.37 | 18.0 (13.9 to 25.1), Đ = 0.56 |
| PF₆⁻–solvent | 5.0(1.6), Đ = 2.0 | 9.6(4), Đ = 1.04 | 10.8 (8.7 to 14.4), Đ = 0.93 |
| Li⁺–PF₆⁻ | 10.6(6.5), not resolved | 12.6(9.8), not resolved | 18.1 (−14.8 to 41.9), not resolved |

A bootstrap over three replicas is coarse. The six-species values are in `result.json`; most are noise, and one that counts as
resolved is negative (DMC–VC at 10 °C), so "resolved" there should not be trusted.

### Limits

- **D has no finite-size correction.** With the model's own η, the Yeh–Hummer term is +0.22 × 10⁻¹⁰ m²/s at 25 °C (+32 % of
  D(Li⁺), +20 % of D(PF₆⁻)) and +0.35 × 10⁻¹⁰ at 45 °C (+25 %, +17 %). σ is not corrected (design §6.4).
- **Is the low σ just the viscosity? Undecided.** σ against Gruber's Walden relation at the model's own η and ρ (band G6,
  ± 15 %): 1.09 ± 0.22 at 25 °C and 1.36 ± 0.33 at 45 °C. Both intervals contain a band edge. No ion error beyond the
  viscosity is resolved, and none is excluded.
- **Temperature dependence.** α_P = 8.70(8) × 10⁻⁴ K⁻¹ against 9.27 measured (G2, ± 15 %: inside). Activation energy of η over
  10, 25 and 45 °C: 18.0 ± 3.4 kJ/mol against 15.5 (G5: undecided at 2σ). None for σ, because 10 °C is not reported.
- **Pressure check (G8).** ⟨P⟩ of the `nvt` runs is within 2 SE of 1 bar except at 25 °C: −6.2 ± 3.6 bar, 2.04 SE. By the letter
  this fails. With three replicas, 2 SE is exceeded by chance in 18 % of cases (Student's t, 2 degrees of freedom), and
  that holds for every "2 SE" over three replicas on this page.
- **t₊** has only three independent values per temperature. The volume frame needs ν_e from set A2. The thermodynamic factor
  is not part of this study.
- The first 100 ps of each `gk` run are skipped, as in the 2026-12-16 study. §4 did not state this.

### Reproduce

    ucmd-analysis/.venv/bin/python studies/2026-12-21_gruber-m1-control-A1/analyze.py [--data FOLDER_WITH_RUNS]

About 20 min with four threads. Test: `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-21_gruber-m1-control-A1`.
