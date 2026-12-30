# Screening: short tests that can stop a force-field variant before its gates (design)

- **Status:** design for the author's approval. **Not approved; nothing here runs before it is.** Written 2026-12-30 by
  Claude Opus 5.5 (`claude-opus-5-5`) from proposal A of 2026-12-22 ("a fast screening protocol for transport, shared
  by every fix"), which agents wrote and which is not in the repo. Its claims were checked against the repo where this
  document uses them (§9).
- **Every threshold, margin and multiplier below is proposed, pending the author.** Each one is marked *(proposed)*
  and collected in §6.
- **Design only:** no driver code, no job, no change to any gate or band.
- **Builds on:** [forcefield-iteration.md](forcefield-iteration.md) §4 (the gates) and §7 (F1–F4);
  [ADR 0027](../decisions/0027-ab-initio-first.md) (experiment is held-out validation);
  [ADR 0020](../decisions/0020-thermostat-kinetic-energy.md) (temperature at 1 fs);
  [V-1](V-1-viscosity-gpu.md) §7 (Green–Kubo protocol); [gruber-campaign.md](gruber-campaign.md) §6.3 and §7.

## 1. What a screen is, and what it may not do

The gates of forcefield-iteration.md §4 cost 0.5–5 GPU h per neat solvent and 1.3–15 GPU days per electrolyte point.
A screen is a shorter run of the same physics, placed in front of gates 2–4, so that a variant that clearly misses does not
spend a gate's cost.

1. **A screen can only stop a variant.** A stopped variant goes back to gate 1, as the stop rule of §4 says. A variant
   that is not stopped goes on to the gate, which decides.
2. **A screen never fills the scorecard** (forcefield-iteration.md §6) and is never cited as a model result. Only gates
   do that.
3. **A screen never chooses a parameter value.** Comparing variants by their screen values and keeping the best would be
   fitting to η or σ by selection. ADR 0027 (decision a) and F1 forbid that. The driver therefore reports pass, stop or
   inconclusive per variant and does not rank.
4. **Every candidate is paired with M1** in the same box and the same protocol: the same packings, molecule counts,
   state point, run template, build and analysis. M1 is the frozen control (forcefield-iteration.md §5). The pair gives
   the screen's own bias (finite size, 1 fs, short runs), which then cancels in the ratio of §5.1.
5. **The asymmetry is deliberate.** A noisy screen lets too many variants through, and the gate catches them. It must not
   stop a good variant. Hence the wide intervals of §5.

This is a layer, not a gate: it adds no band, moves no band and changes no acceptance criterion. Whether the author wants
it as such is question Q1 (§8).

## 2. The M1 validation run comes first

Before any variant is screened, M1 runs tiers 0b and 1 at the screening size (200 molecules of neat EMC and of neat DMC).
It must reproduce M1's known numbers, measured with longer runs in larger boxes:

| quantity | M1 reference | source | screening run must give |
|---|---|---|---|
| ΔH_vap EMC, 25 °C | 54.56 ± 0.05 kJ/mol | ADR 0020 item 1 (BAOAB at 1 fs) | within 2 combined SE *(proposed)* |
| η EMC, 25 °C | 1.80 ± 0.13 mPa s (500 molecules, 12 segments) | V-1 `result/viscosity.json` | within 2 combined SE *(proposed)* |
| D_EMC, 25 °C, box of 4.37 nm | 3.952 ± 0.023 · 10⁻¹⁰ m²/s | `studies/2026-12-21_emc-openmm-crosscheck` (D1) | compared as D∞ = D + ΔD_YH(η, L) of each box, within 2 combined SE *(proposed)* |
| −u_inter + RT on fixed frames (tier 0a) | 55.0 kJ/mol against 54.56 | `studies/2026-12-21_m1-emc-cohesion-terms` (D2) | recomputed by the tool of §7.1; the 0.4 kJ/mol is the relaxation tier 0a ignores |

What the validation run gives besides the check:
- **M1's DMC η and D**, never computed so far. They become the M1 arm of every DMC screen.
- **The repo's first η against box size** (200 against 500 EMC molecules). η should not depend on N: the stress is one
  collective variable, and its 1/V fluctuations cancel the prefactor V. The run tests that.
- **The calibration of the D proxy** of tier 1-D (§4.3).

**If it fails:** the screening size is too small or the protocol is biased. The design returns to the author with the
numbers, and 200 molecules is not used. Cost: about 1.5 GPU h fixed charge (estimate, proposal A).

## 3. Pairing in practice

- **Packages.** A variant's package is made from M1's packing: the same molecules and positions, the variant's
  parameters (`ucmd-build positions --match names`; for Drude variants the twin route of
  `studies/2026-12-12_pol-c0-neat-r0` §3: minimize the fixed-charge twin, copy its positions), then minimized.
- **Seeds.** The same velocity seeds for both arms. The trajectories decorrelate within picoseconds, so the two arms
  are treated as independent in every SE.
- **M1's arm is run once per protocol version** and reused: the version is the build (engine and bridge hashes), the
  queue tag, the run templates, the packings and seeds, and the analysis version. Any change reruns M1 *(proposed)*.
- **What pairing does not cancel:** a variant may change the finite-size or time-step bias itself (polarization may
  change the coupling of D and η). Tier 1 measures both η and D, so a change in D∞η/T is visible.

## 4. The tiers, cheapest first

Bands: T6 and T7 of [polarizability.md](polarizability.md) §2; G1, G3, G5 of gruber-campaign.md §7. References: the
primary rows of `docs/research/targets/targets.json`.

| tier | system | runs | observables | cost per variant (estimate, proposal A) |
|---|---|---|---|---|
| 0a | stored M1 frames | none (single points) | u_Coul, u_LJ, ΔH_vap at fixed structure | minutes CPU; Drude 10–30 min |
| 0b | 200 molecules neat EMC, DMC; one molecule in gas | liquid NPT 0.5 ns, gas 3 × 2 ns CPU | ρ, ΔH_vap, conformer histogram | about 6 min GPU + 8 min CPU (fixed charge) |
| 1 | the same liquids at tier 0b's volume | NVT 3 × 0.4 ns with the tensor | η, D, D∞η/T, T_com | 0.8–1.2 GPU h per solvent (fixed charge); 6–9 in double (Drude) |
| 1-D | the same, Drude variants | NVT 3 × 0.6 ns, no tensor | D, η predicted from D | about 2 GPU h in double |
| 2 | Gruber 1 M + VC, 500 carbonates, 45 °C | NPT 1 ns, NVT 2 ns, GK 3 × 1 ns per packing | ρ, η, solvent D | about 0.3 GPU day fixed charge; about 3.7 in double |

### 4.0 Tier 0a: cohesion at fixed structure (no MD)

- **Input:** M1's stored EMC frames (the 33 frames of V-1's runs used by D2) and DMC frames, and the variant's package
  with the same atoms in the same order.
- **Tool:** the fixed-structure energy tool of §7.1. Per frame: E_inter,term = E_liquid,term − Σ E_molecule alone,term,
  Coulomb and LJ separately, the bonded terms as a cancellation check. Drude variants: Drude positions relaxed
  self-consistently per frame, in the liquid and in each molecule alone.
- **Output:** u_Coul, u_LJ per molecule, and ΔH_vap,fixed = −u_inter + RT.
- **Rule:** stop if ΔH_vap,fixed misses the T7 band by more than **5 kJ/mol** *(proposed)*. A variant restructures the
  liquid, which tier 0a ignores; for M1 that relaxation is 0.4 kJ/mol, for a variant it is unknown. Recalibrate the
  margin against tier 0b after two or three variants *(proposed)*.

### 4.1 Tier 0b: density and enthalpy of vaporization

- **Liquid:** 200 molecules (C0's N and OPLS&Pol's, SI Tables 3–4; more if L < 2(r_c + skin) = 3.0 nm, C0 §3), NPT,
  Langevin BAOAB γ = 1 ps⁻¹ at 1 fs with the barostat (ADR 0020 item 1). Skip 100 ps, average 400 ps, velocities every
  1 ps. Drude variants: the bridge's NPT with Drude particles (ADR 0028) and the integrator ADR 0020's review requires;
  the target is set from a T_com measurement (ADR 0020, review of 2026-12-22).
- **Gas:** one molecule, the CPU engine, BAOAB γ = 5 ps⁻¹, 3 seeds × 2 ns, skip 0.2 ns (the protocol of
  `studies/2026-11-27_emc-dhvap-baseline`, shortened). The C–O–C–O histogram is reported against M1's 10 ns runs:
  torsion variants (R1-t) move conformer populations.
- **Drude gas phase: no protocol yet.** The CPU engine refuses Drude dynamics and the bridge refuses Langevin with
  Drude particles. Until one is decided (Q5), tier 0b of a Drude variant gives ρ only, and ΔH_vap comes from tier 0a.
- **Analysis:** `ucmd-analyze density`, `ucmd-analyze hvap`, `ucmd-analyze t-com` on the liquid.
- **References:** ρ EMC 1.00688 g/cm³ (Oh 2018, measured), DMC 1.06333 g/cm³ (Pereiro 2004, measured); ΔH_vap DMC
  38.02 ± 0.19 kJ/mol (Kozlova 2008, measured): **the clean ΔH_vap test**. ΔH_vap EMC 40.35 kJ/mol is *derived* by the
  repo from Antoine coefficients, with no uncertainty assigned (targets.json): a soft reference (Q11).
- **Outcomes:** both pass → tier 1. ΔH_vap passes and ρ misses → the LJ form, which is the declared-calibration question
  of ADR 0027 a) and goes to the author. ΔH_vap misses → stop; D3 and F4 say which term.

### 4.2 Tier 1: neat viscosity and self-diffusion

- **Runs:** 200 molecules at tier 0b's mean volume (`tools/study/package_from_run.py`); NVT, velocity Verlet 1 fs,
  Nosé–Hoover chain τ = 1 ps (V-1 §7); the tensor every 3 fs (0.68 % from 1 fs, inside V-1's 1 % rule; gruber-campaign.md
  §6.3); frames with velocities every 1 ps. 3 seeds × 0.4 ns, skip 50 ps, segments of 100 ps.
- **Target:** fixed charge T_set = T₀ − (2/3)·ΔT_half from a 20 ps run with forces (`ucmd-analyze dt-half`). Drude: from a
  T_com measurement, not from the formula (ADR 0020 review); `ucmd-analyze dt-half` refuses Drude packages for this
  reason.
- **Segments:** 0.35 ns per run after the skip gives **3 segments per run, 9 in all, 0.9 ns analysed**. The rest of each
  run is dropped. (Proposal A counted 10 segments and 1.05 ns; that pools across runs, which the method does not.)
  0.45 ns per run would give 12 segments for 12 % more cost (Q10).
- **Analysis:** `ucmd-analyze viscosity T1 T2 T3 --method time-decomposition --segment-ps 100 --skip-ps 50
  --trajectory …` (§7.2); D with `ucmd-analyze diffusion --viscosity-mPa-s η`, the run's own η (Yeh–Hummer).
- **References:** η EMC 0.65 mPa s (quoted by Logan 2018 from Barthel & Gores), η DMC 0.57 mPa s (Uchida 2021), D_DMC
  2.48 · 10⁻⁹ m²/s (Uchida 2021, PGSE NMR): T7 and T6. No measured D for neat EMC (targets.json, gap).
- **Expected SE:** η about 9 % (V-1's 7.4 % from 1.5 ns, scaled by 1/√t; estimate), D about 5 % (the #83 floor;
  estimate). M1's EMC η is 2.77× the reference; ln(2.77/1.2)/0.09 ≈ 9 SE beyond the band edge, so M1 itself would be
  stopped clearly.
- **Outcomes:** tier 0 passes and tier 1 misses → η is not set by cohesion alone: torsions or shape (F2, R1-t). Both pass
  → gates 2–3 with full runs.

### 4.3 Tier 1-D: a D proxy for Drude variants

- The tier 1 runs without the tensor, 3 × 0.6 ns: about 2 GPU h in double against 6–9 with the tensor (estimate).
- η_pred = η_M1 · D_M1/D_var in the same box. At fixed L, D∞ and the Yeh–Hummer shift both scale as 1/η, so this holds if
  D∞η/T is unchanged. Proposal A's arithmetic on M1's runs: it holds within one composition (±11 % over 0–45 °C) and
  is off by 1.16–1.55× from neat solvent to electrolyte (not rechecked here). Polarization may change it, so the
  validation run (§2) and every tier 1 run with the tensor recalibrate it.
- **Rule:** stop if η_pred/1.2 > 1.2 η_exp *(proposed)*: the proxy is given ±20 %, about twice the spread within one
  system.

### 4.4 Tier 2: the electrolyte point

- **System:** Gruber 1 M + VC, 500 carbonates, 6485 atoms; the A1 packings `m1_c100_n500_s{1,2,3}` as the three seeds.
  Fixes that change only ion terms (Li⁺ pairs) start here, after a single point shows the neat energies unchanged.
- **Why 45 °C:** the 12-16 Green–Kubo there is well behaved (fit 4.83, model-free 4.80 mPa s, 9 segments), while at
  25 °C it gave 7.2 against 4.4 from 6 segments (`studies/2026-12-16_gruber-vc-viscosity-gk-T`, README §5). M1's ratio
  to experiment is about the same at both (2.49 at 45 °C; 2.55 at 25 °C). Gate 4 stays at 25 °C (Q3).
- **Runs:** NPT BAOAB 1 ns (ρ); 20 ps for ΔT_half; NVT 2 ns per packing to relax the ions; Green–Kubo 3 × 1 ns, tensor
  every 3 fs, skip 0.1 ns, segments of 0.3 ns (3 per run, 9 in all; the 12-16 protocol). **2b:** NPT and NVT also at
  25 °C, for the slope of the solvent D.
- **The M1 arm:** the A1 control (`studies/2026-12-21_gruber-m1-control-A1`) shares the packings but not the protocol (its
  Green–Kubo runs start after 15 and 30 ns of NVT, 6 × 1 ns). So M1 also runs the tier 2 protocol once *(proposed)*, and
  its A1 values check whether 2 ns of NVT relaxes the ion structure (risk 6 of §5.4).
- **Rules:** ρ by G1; η by G3 against 1.944 mPa s (Gruber SI1, 45 °C). The slope: E_a(D_EMC) − RT against 14.8 kJ/mol
  from Gruber's η at 25 and 45 °C (2.831, 1.944 mPa s), G5 ±15 %; M1 gives about 22.8 (proposal A's arithmetic). Whether
  the slope stops or is only reported is Q4. σ is not screened: its collective noise does not fall with N, and 3 × 20 ns
  gave ±13 %.
- **Outcomes:** tier 1 passes, tier 2 misses → the salt adds its own factor → ion terms. Tier 2 passes → gate 4 at 25 °C.

## 5. Decision rules

### 5.1 The estimate that is compared with the band

For a quantity X measured in both arms of a pair:

- **Paired estimate** *(proposed)*: X̂_var = X_M1,anchor · (X_var / X_M1), where X_M1 is the M1 arm of the same screen
  and X_M1,anchor is M1's value from the full protocol (§2's references, or the validation run where there is none, as
  for DMC). The ratio cancels the screen's own bias; its relative SE is the quadrature sum of the three relative SEs.
- **The alternative** is to compare X_var directly with the band and use the M1 arm only as a validity check. It is
  simpler and has no anchor error, but keeps the screen's bias. Which one is Q7.
- ΔH_vap is compared as a difference instead: X̂_var = X_M1,anchor + (X_var − X_M1) *(proposed)*.

### 5.2 Stop, pass, inconclusive

- **Stop** if the whole interval X̂_var ± k·SE lies outside the band; otherwise **pass** to the next tier or the gate.
- **k** *(proposed)*: 2 for an error from at least 9 segments or blocks (the bootstrap of the time decomposition, block
  errors); t₀.₉₇₅ with n − 1 degrees of freedom for an SE over n replicas (4.30 for 3). An SE from three runs is itself
  uncertain by about ±50 % (#83).
- **Inconclusive, and the runs are extended** (never the rule loosened) if any of *(proposed)*:
  - the time decomposition flags `lower_bound` (τ₂ at the window's edge, V-1 condition 3);
  - |fit − model-free| > 2 combined SE (`fit_minus_model_free_in_combined_se` of the viscosity output);
  - fewer than 9 segments remain after the T_com rule;
  - the M1 arm fails its validity check.
- **Validity of a screen:** every run passes ADR 0020's T_com check (`ucmd-analyze t-com`; the viscosity command leaves
  a failing run out by itself), and the M1 arm agrees with its anchor within 2 combined SE *(proposed)*.
- **Many screens inflate false passes.** That is accepted here because a pass only buys a gate run; gates rerun with
  fresh seeds.

### 5.3 What a result says

The driver writes the verdict and the numbers. It writes no reading beyond the outcome lines of §4. A stop names the
quantity, X̂_var ± k·SE, the band and the tier.

### 5.4 How a short test can mislead (from proposal A §4)

1. **Finite size:** the Yeh–Hummer shift is 20 % of D_EMC at L = 4.37 nm (V-1) and about 29 % at 3.23 nm. An
   experimental D needs the model's own η. η against L was never measured: hence §2.
2. **Short Green–Kubo runs:** few segments put t_cut early, and the two-exponential fit extrapolates (25 °C: 7.2 against
   4.4). Hence the 9-segment and fit-against-model-free rules.
3. **Statistics:** three runs give two degrees of freedom; D_EMC differed by 6 % (2.7 SE) between two seed sets (#83).
4. **Temperature:** an on-step thermostat at T₀ puts the slow modes about 4 K high (ADR 0020): ΔH_vap −1.39 kJ/mol, D
   +8–13 %. ΔT_half changes with the variant: measured each time. Drude runs need the T_com-based target.
5. **Cold:** at 0 °C fit and model-free still differ (22.1, 15.8 mPa s); at −20 °C Li⁺ is subdiffusive after 20 ns. **No
   short screen tests the cold end** or the ×4.2 of η there; tier 2b gives the 25–45 °C slope, G5 at the gate the rest.
6. **Start memory:** density relaxes in about 100 ps, stress in τ₂ ≈ 4–16 ps, but Li⁺ shells and ion pairs may outlast
   2 ns. Check the drift between run halves in D and in the Li–O coordination number.
7. **References:** EMC's ΔH_vap is derived and its η quoted; labs scatter 15–25 % (V-1 §5). At 1 fs η is low by about
   SC-1's 6–13 %; that cancels in the ratio to M1, not against experiment.

## 6. Every proposed number in one place

| # | what | proposed value | basis |
|---|---|---|---|
| P1 | screening size, neat solvents | 200 molecules | C0's and OPLS&Pol's N; validated by §2 |
| P2 | M1 validation agreement | 2 combined SE | the convention of T4 and V-1 |
| P3 | tier 0a stop margin | band missed by > 5 kJ/mol | M1's relaxation 0.4 kJ/mol; a variant's unknown |
| P4 | tier 0b lengths | liquid skip 100 + 400 ps; gas 3 × 2 ns, skip 0.2 ns | proposal A's block analysis of SC-1 runs; the baseline gas seeds differ by SD 0.055 kJ/mol |
| P5 | tier 1 lengths | 3 × 0.4 ns, skip 50 ps, segments 100 ps (9 segments) | V-1's SE scaled by 1/√t |
| P6 | tier 1-D proxy | stop if η_pred/1.2 > 1.2 η_exp | about twice the within-system spread of D∞η/T |
| P7 | tier 2 lengths | NVT 2 ns; GK 3 × 1 ns, skip 0.1 ns, segments 0.3 ns | the 12-16 protocol |
| P8 | the estimate | paired ratio (difference for ΔH_vap) | cancels the screen's bias |
| P9 | interval multiplier k | 2 (≥ 9 segments or blocks); t₀.₉₇₅,n−1 over n replicas | asymmetric on purpose |
| P10 | inconclusive triggers | lower bound; fit − model-free > 2 SE; < 9 segments; M1 arm invalid | V-1 condition 3; proposal A |
| P11 | M1 arm reuse | once per protocol version | M1 is frozen |
| P12 | tier 2 M1 arm | M1 runs the tier 2 protocol once | A1's protocol differs |

## 7. Interfaces a screening driver would use

The driver itself is not designed here beyond its inputs and outputs. Proposal A places it in a new `tools/screen/`,
stdlib Python like `tools/study`. It prepares packages and study folders and writes `screen.json`; it does not submit to
the queue on its own (CLAUDE.md: compute goes through the queue; agents prepare, the author submits where asked). It is
also the "score script" that forcefield-iteration.md §8 lists as missing, except that it never writes §6.

### 7.1 Inputs and tools per tier

| tier | inputs | tool | output read |
|---|---|---|---|
| all | a variant file: ID (forcefield-iteration.md §5), parent, the one change and its reason (written before the run), packages or recipes per system, tiers | the driver | — |
| all | references and bands | `docs/research/targets/targets.json` (primary rows), polarizability.md §2, gruber-campaign.md §7 | value, unit, kind |
| 0a | M1 frames (positions, box), the variant's package | **fixed-structure energy tool** in `tools/` (branch `claude/fix-cohesion-step0`, being built by another agent; no commit on 2026-12-30) | per term: u_Coul, u_LJ, bonded check; −u_inter + RT; Drude relaxation converged or not |
| 0b | variant and M1 packages from M1's packing | `ucmd-build positions --match names`, `ucmd minimize`, `ucmd run` (bridge NPT; CPU gas) | thermo, trajectory with velocities |
| 0b | thermo tables | `ucmd-analyze density`, `ucmd-analyze hvap` | `density_g_cm3`, `hvap_kj_per_mol` (mean, sem) |
| 1, 2 | the NPT run | `tools/study/package_from_run.py` | the NVT package at the mean volume |
| 1, 2 | a 20 ps run with forces | `ucmd-analyze dt-half TRAJ --timestep-fs 1 --temperature-K T0` | `targets.on_step.T_set_K` (refused for Drude and constrained packages) |
| all | each run's trajectory | `ucmd-analyze t-com TRAJ --temperature-K T0 --skip-ps S` | `ok`, `T_com_K`, `se_K`, `reason` |
| 1, 2 | thermo tables with the tensor, trajectories | **`ucmd-analyze viscosity … --method time-decomposition`** (§7.2) | see §7.2 |
| 1, 1-D, 2 | trajectory, η | `ucmd-analyze diffusion --viscosity-mPa-s η` (Yeh–Hummer, cubic boxes) | `D_<species>_m2_per_s`, `D_<species>_YH_m2_per_s` |

**What the driver needs from the fixed-structure tool** (to be reconciled with the tool when it exists): it accepts any
package whose atoms match the frames' order; it reports the Coulomb and LJ parts separately with the LJ tail; it relaxes
Drude positions self-consistently per frame and says whether that converged; it writes JSON with the tool's version and
the package hash.

### 7.2 The viscosity command (ucmd-analysis, branch `claude/fix-gk-time-decomposition`)

    ucmd-analyze viscosity T1.tsv T2.tsv T3.tsv --temperature-K T0 --method time-decomposition \
        --segment-ps 100 --skip-ps 50 --trajectory 1.h5 --trajectory 2.h5 --trajectory 3.h5

- V-1's method, ported into the library with its tests: Zhang, Otani, Maginn 2015, V-1's settings, bootstrap over
  segments, model-free value η̄(t_cut/2), lower-bound flag, ADR 0020's T_com rule (a run that fails or has no check is left
  out; `--t-com-report-only` is the opt-in).
- It reproduces `studies/2026-12-16_gruber-vc-viscosity-gk-T`'s published η at 0, 25 and 45 °C to rounding, including
  the exclusion of `T25_s2` (ucmd-analysis `validation/v1-time-decomposition/REPORT.md`).
- Keys the driver reads: `eta_mPa_s`, `eta_sd_mPa_s`, `model_free_mPa_s`, `model_free_sem_mPa_s`,
  `fit_minus_model_free_in_combined_se`, `lower_bound`, `segments`, `t_cut_ps`, `fit.tau2_ps`, `runs_used`,
  `excluded_runs`, `T_com`; or `missing` when fewer than three segments remain.
- The block method (`--method blocks`, the default) is unchanged.

### 7.3 Output: `screen.json` per variant

Per tier and quantity: the variant's value and SE, the M1 arm's, the anchor, X̂_var ± k·SE, the band and its reference
row, the verdict (pass, stop, inconclusive) and which rule decided, with every proposed parameter of §6 as used. Run
provenance: build hashes, queue tag, package hashes, tool versions, job IDs. A field `scorecard: false` states that the
file is not a gate result.

### 7.4 What the runs need from the queue

- **Velocities:** every tier needs T_com. `gpu-hip-mixed` and `gpu-hip-double` run a build that drops trajectory velocities
  and forces (`tools/queue/docs/agents.md`, #117); the build `eb50e42` writes them. Until a tag moves (Q6), screening
  runs need a command job on a build that writes them.
- **Drude runs** use HIP double until mixed is admitted (gruber-campaign.md §6, #73; ADR 0029 is a draft).

## 8. Questions for the author

- **Q1.** Is the screen a layer that is not a gate: it may stop a variant, never chooses a parameter value, never fills the
  scorecard (§1)? Recommended: yes, as written here.
- **Q2.** Tier 1 at 200 molecules, after the M1 validation of §2?
- **Q3.** Tier 2 at 45 °C, with gate 4 staying at 25 °C?
- **Q4.** Tier 2b: should the slope of the solvent D (E_a − RT against 14.8 kJ/mol, G5 ±15 %) stop a variant, or only be
  reported? Recommended: reported, unless you make it a rule now, before any variant is screened.
- **Q5.** The Drude gas phase for ΔH_vap: (a) a bridge integrator with Langevin on the cores and Nosé–Hoover on the
  Drudes; (b) many single-molecule `DrudeNoseHooverIntegrator` seeds with an ergodicity check; or (c) wait for the
  engine's Drude dynamics? Until then a Drude variant's ΔH_vap comes from tier 0a only. (Another agent is drafting the
  ADR on branch `claude/fix-drude-gas-adr`.)
- **Q6.** Move `gpu-hip-mixed` to a build that writes velocities (`eb50e42`, as agents.md recommends; not decided)?
- **Q7.** The paired ratio (§5.1) or the direct comparison with the M1 arm as a validity check only?
- **Q8.** The proposed numbers P1–P12 of §6, one by one.
- **Q9.** Does M1's arm count as reusable across variants (P11), or should every variant get a fresh M1 arm with new
  seeds? Fresh arms double the cost of tiers 1 and 2.
- **Q10.** 3 × 0.4 ns gives 9 segments, the minimum of P10. Take 3 × 0.45 ns (12 segments, +12 % cost)?
- **Q11.** EMC's ΔH_vap reference is derived, without an uncertainty. Should a miss on EMC alone stop a variant, or only a
  miss on DMC (measured, ±0.19 kJ/mol) or on both?
- **Q12.** The Yeh–Hummer D of `ucmd-analyze diffusion` carries the block SE of D only, not the error of η. In tier 1,
  η's 9 % on a shift of 20–29 % of D adds 2–3 % to D's error, about half of D's own 5 %. Add η's error as a separate
  error part in ucmd-analysis (as `transport` does for ν_e) before tier 1 decides on D?

## 9. Proposal A's claims, checked against the repo (2026-12-30)

| claim | checked against | result |
|---|---|---|
| M1 EMC ΔH_vap 54.56 ± 0.05 kJ/mol | ADR 0020 item 1 | holds |
| η EMC 1.80 ± 0.13 mPa s (500 molecules) | V-1 `result/viscosity.json` | holds (1.799 ± 0.133) |
| D_EMC 3.952 ± 0.023 · 10⁻¹⁰ m²/s | emc-openmm-crosscheck README, table of §8 | holds (V-1's runs, L = 4.37 nm) |
| 12-16: 45 °C fit 4.83, model-free 4.80; 25 °C 7.2 against 4.4 | `viscosity_t_com_gated.json` | holds; reproduced by the library |
| references EMC η 0.65, DMC η 0.57, D_DMC 2.48 · 10⁻⁹, DMC ΔH_vap 38.02 ± 0.19, ρ 1.00688 and 1.06333 | targets.json | hold; EMC η is quoted, not measured |
| EMC ΔH_vap 40.35 kJ/mol | targets.json | 40.3485, derived by the repo, no uncertainty |
| tier 1: 10 segments, 1.05 ns analysed | the method (segments per run) | **does not hold:** 9 segments, 0.9 ns |
| Drude NVT target "T₀ + (1/3)ΔT_half, confirmed by T_com" | ADR 0020, review of 2026-12-22 | **imprecise:** the review sets Drude targets from a T_com measurement; T₀ + (1/3)ΔT_half is for OpenMM's NoseHooverIntegrator |
| tier 2's M1 values "from the A1 control (same box)" | A1 README §2 | same packings, **different protocol** (15–30 ns NVT before GK, 6 runs); hence P12 |
| velocities dropped on `gpu-hip-mixed` | tools/queue/docs/agents.md | holds (#117) |
| D∞η/T within 11 % per composition, 1.16–1.55× neat to electrolyte | proposal A's arithmetic on five result files | not rechecked; the validation run recalibrates it |
| GPU costs per tier | proposal A's estimates from measured speeds | not rechecked; marked as estimates |
| V-1's analysis: t_cut searched "after T_MIN_PS (0.5 ps)" | V-1 `analyze.py` | its code searches after 1 ps; the published numbers use 1 ps, and the library keeps that |
