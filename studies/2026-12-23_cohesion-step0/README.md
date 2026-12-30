# 2026-12-23 — Cohesion step 0: at M1's LJ, can any charge set give the measured ΔH_vap of EMC and DMC?

- **Label:** diagnostic at fixed structure. Nothing is fitted and no parameter is chosen. Proposal B (2026-12-22) step 0;
  proposal A (2026-12-22) tier 0a is the same computation.
- **State (2026-12-30): plan only.** The rules, scripts and tests below were committed before any step-0 number. Only a
  smoke test on one frame per system has run. The full step waits for the author's yes (proposal B §5, question 1:
  "May step 0 run now on CPU? It uses a scratch `r1_params.json` (no Li⁺ overrides, no r_CoM), reads no SAPT and
  chooses no parameter.").
- **Cost:** CPU only, about 1.5 h in one queue job (below). No GPU, no QM, no SAPT, no D3 reading.

## Question

M1's EMC and DMC are about 12–14 kJ/mol too cohesive (D2, `studies/2026-12-21_m1-emc-cohesion-terms`; DMC
calibration, `studies/2026-11-27_dmc-dhvap-calibration`). D2 put 72 % of EMC's intermolecular energy in the LJ part.
- **0a:** does the LJ part alone already use up the measured ΔH_vap? Then no charge set can fix it.
- **0b:** with M1's LJ and structure kept, what ΔH_vap do the candidate charge sets give (B1, B2, R0, R1)?

## Pre-registered rules (copied from proposal B)

Source: proposal B, "Over-cohesive linear carbonates (EMC, DMC): fixes and short tests", 2026-12-22, §3 "Test
ladder, cheapest first", rows 0a and 0b, verbatim:

| step | system, length or level | observable | cost | rule (repo band where one exists) | what each outcome says |
|---|---|---|---|---|---|
| **0a** | D2's decomposition on existing frames: DMC (500 molecules, 26 frames, `2026-11-17_solvent-densities-tail-on`) and M0's EC (`2026-11-20_ec-opls-test`, 39 °C) | u_Coul and u_LJ per molecule; LJ-only bound −u_LJ + RT − relaxation | minutes (D2: about 4 min for 33 frames) | DMC: bound ≥ 38.02 − 1 kJ/mol (Kozlova, `targets.json`) | **yes:** the LJ alone uses up the measured cohesion of both linear carbonates, no charge set passes T7, and R1's gate 2 is predicted to fail. **no:** the charges stay in play. EC's split shows whether EC is right only because CM1A charges are weak |
| **0b** | the same frames (EMC from D2, DMC), re-evaluated at fixed structure with B1 (no 1.14), B2 (R1 q′, fixed), R0, and R1 (Drudes relaxed by SCF, OpenMM Reference) | ΔH_vap at fixed structure per variant | minutes to about 1 CPU h (estimate: Drude SCF on about 3500 particles) | predicted within 1 + 2 kJ/mol of experiment. The 2 kJ/mol is a proposed relaxation allowance that B1 calibrates | **in:** go to step 3. **out:** expect a gate-2 miss and report before any GPU time in double |

**The 2 kJ/mol relaxation allowance is proposed, pending the author** (proposal B §5, question 6). It sits in
`config.toml` (`relaxation_allowance_kJ_mol`), and the report labels it so. The 1 kJ/mol is T7's band, read from
`docs/research/targets/targets.json`.

**How `step0.py` applies them** (fixed here, before any number; the author may read B otherwise):
- **0a.**
  - u_LJ is the intermolecular LJ per molecule with the analytic tail (D2).
  - The relaxation is ⟨E_alone⟩ − ⟨U_gas⟩: the molecules' own energy in their liquid conformations (frame mean)
    minus M1's gas-phase runs. It is what separates −u_inter + RT from the MD value. D2 found about 0.4 kJ/mol for
    EMC; the report shows it per species.
  - **DMC:** "yes" if −u_LJ + RT − relaxation ≥ 38.02 − 1, else "no".
  - **EMC:** B gives no number. The bound is reported against 40.35 − 1 (the derived target of `targets.json`); whether
    EMC counts towards "both linear carbonates" is the author's call.
  - **EC (M0):** the split and the bound are reported against 60.96. No rule.
- **0b.**
  - ΔH_vap at fixed structure is −u_inter + RT, D2's definition, with u_inter = u_Coul + u_LJ + u_ind.
  - "in" if |ΔH_vap(fixed) − experiment| ≤ 1 + 2 kJ/mol, else "out". The allowance stands for the relaxation, so no
    relaxation is subtracted. ΔH_vap(fixed) minus M1's relaxation is shown beside it, without a verdict.
  - B's outcomes concern R1, which step 3 runs. B1, B2 and R0 are diagnostics.
- **No verdict from part of the data:** the report gives verdicts only when every frame of every model of a species
  is in. A smoke test or a partial set gives numbers only.
- **Proposal A's tier 0a** suggests stopping a variant only if it misses the band by more than 5 kJ/mol ("estimate;
  recalibrate against 0b after 2–3 variants"). That margin is not applied here. The report gives each distance to the
  target, so the author can read off either margin.

## Systems, frames and references

| species | frames (whole molecules, checked) | settings (from each run.toml) | gas phase ⟨U_gas⟩ (M1/M0) | MD ΔH_vap of these runs | target (`targets.json`, T7) |
|---|---|---|---|---|---|
| EMC | D2's 33: V-1 `emc_s{1,2,3}a`, 100–600 ps every 50 ps; NVT, package cell | PME 10⁻⁵, LJ 1.4 nm + tail | −21.843 ± 0.032 (`dhvap_baseline.json`) | 54.56 ± 0.05 (ADR 0020, corrected) | 40.35, derived (Antoine) |
| DMC | 26: `2026-11-17_solvent-densities-tail-on` `dmc_pure/T25C`, 250–500 ps every 10 ps; NPT, each frame's box | PME 10⁻⁵, LJ 1.4 nm + tail | −56.698 ± 0.017 (`dhvap_dmc.json`) | 50.23 ± 0.03 (same run and window) | 38.02 ± 0.19, measured (Kozlova 2008) |
| EC | 31: `2026-11-20_ec-opls-test` `ec_ligpargen_1000/T39C`, 0.5–2 ns every 50 ps; NPT | PME 10⁻⁵, LJ **1.1 nm** + tail (Caleman's settings) | 73.97 ± 0.03 (that study's README) | 62.00 ± 0.05 | 60.96 at 39 °C, quoted (DIPPR via Caleman 2012) |

RT at 298.15 K (EMC, DMC) and 312.15 K (EC). The frames come from the original runs B names, not from the reruns of
`2026-11-29_engine-rerun`.

## Models

| model | what it is | source | Drude | K_LJ (EMC, DMC) |
|---|---|---|---|---|
| m1 (EC: m0) | the run's own package: LigParGen OPLS-AA, 1.14·CM1A-LBCC | the frames' package | no | — |
| B1 | M1 with every charge divided by 1.14 | `library`, `charge_scale = 1/1.14` | no | — |
| B2 | R1's q′ on M1's LJ and bonded terms | `qm-pol`, `fixed_charge = true` | no | — |
| R0 | OPLS&Pol as published | `opls-pol` | 7 (EMC), 6 (DMC) | 0.9764, 0.9642 |
| R1 | our QM: q′, α, K_LJ | `qm-pol`, scratch parameters | 7, 6 | 0.97556, 0.972709 |

- **Same LJ, same bonded terms.** `step0.py` checks every variant against the frames' package before it computes:
  σ and ε per atom, every bonded term and the 1-4 rules must equal M1's. B1's charges must be M1's / 1.14 (to
  10⁻⁹ e), and B1 and B2 may carry no Drude particle and no K_LJ. The packages built on 2026-12-30 pass.
- **Recipes** in `recipes/`. Each builds one molecule, because only its molecule type and force field are used:
  `fixed_structure.py --composition` puts them on the stored frames. The packages, the scratch parameters and every
  output stay in `local/` (git-ignored).
- B's "0.964 for DMC" is R0's K_LJ; R1's scratch file gives 0.972709.

### R1 as written, and what is left to the author

- **Scratch parameters.** `run.sh` writes `local/r1_params_neat.json` with `tools/qm/pol_r1_params.py --species EC DMC
  EMC`. Its choices are MK radii, two-stage RESP on the lowest minimum, and the α-V split (MBIS volumes). It is **not**
  the reviewed R1 file: the R1 review (POL-D6) is still to come. Neat solvents need no Li⁺ overrides and no r_CoM, so
  `missing_k_lj` is empty here.
- **The recorded misses are used as written** (`docs/design/polarizability.md` §4, "Note on Q6"). They enter B2 and
  R1:
  - q′: band max |Δq| ≤ 0.05 e, RMS ≤ 0.03 e. **EC 0.116/0.073 and DMC 0.103/0.044.** B names only DMC's miss. EC's
    miss does not enter step 0, because EC runs only as M0.
  - The lumped heavy-atom α: band 10 %. **Carbonyl C 0.83 Å³ against 1.24 printed (−33 %), carbonyl O +18 %.** This
    enters EMC and DMC alike.
- **The choice left to the author** (polarizability.md §4; proposal B §5, question 3): for each of the two quantities
  (DMC's q′; the carbonyl α of EMC and DMC), use R1's value or R0's. Step 0 does not make that choice. If the author
  picks R0's value for either quantity, the parameter file changes, B2 and R1 are rebuilt, and those models run
  again: about 40 min for both species.
- **Rounding.** R1's DMC q′ sum to −1·10⁻⁶ e, because `pol_r1_params.py` rounds charges to 10⁻⁶ e. The builder
  refuses two or more such molecules (neutrality check), which is the reason the recipes build one. On the frames, the
  500-molecule box carries −5·10⁻⁴ e. PME's neutralizing background shifts its energy by about 10⁻⁷ kJ/mol, far below
  every other error here. The rounding belongs in `pol_r1_params.py` (an open problem, not fixed here).

## Method

- **Energies:** `tools/ffcheck/fixed_structure.py` (tests and numbers in `tools/ffcheck/README.md`). It uses D2's
  split: per frame, E_inter = E_liquid − Σ E_molecule-alone, term by term.
  - For Drude models the Drude particles are relaxed by SCF in the liquid and in each molecule alone.
  - u_Coul is the permanent part (every Drude particle on its core). u_ind = E_SCF − E_permanent, liquid minus the
    molecules' own.
  - The OpenMM CPU platform pre-converges the SCF; every energy is the Reference platform's.
- **Checks:**
  - **bonded terms cancel** to 10⁻⁶ kJ/mol (D2's check);
  - **M1's EMC must reproduce D2's printed result,** −14.64 and −37.89 kJ/mol per molecule (to 0.005);
  - each frame holds whole molecules, or the tool refuses it;
  - the variant definitions (above);
  - an SCF that does not converge is an error.
- **Errors:** for EMC, the SE over its three runs (D2). For DMC and EC, which have one run each, half the difference
  between the means of the two halves of the frames (the DMC calibration's approach).

## Caveats

- **Fixed structure** (B §4): when the charges change, conformers are re-weighted. M1 favours EMC's stretched ethyl
  conformer by 8 kJ/mol through Coulomb, and 0b cannot see that. Step 2 checks it.
- **Temperature of the DMC frames:** the 2026-11-17 run used the Nosé–Hoover chain at 1 fs (τ = 0.1 ps). With the
  NHC at 1 fs, EMC's slow modes ran about 4 K warm (ADR 0020; −1.39 kJ/mol in ΔH_vap). T_com of the DMC frames is not
  measured.
  - A warm liquid gives a less negative u_LJ, so DMC's bound comes out low.
  - So a "yes" is robust, and a narrow "no" is not.
  - The EMC frames (V-1) are at T_com = 298 K. The EC run used τ = 1 ps, and its T_com is not measured either.
- **Targets** (B §4): EMC's value is derived from Antoine parameters, with no calorimetry. DMC's is calorimetric, which
  makes DMC the decisive case. EC's is quoted.
- **Relaxation of the variants is unknown.** M1's is the only measured one (about 0.4 kJ/mol for EMC, D2). The 2 kJ/mol
  allowance stands for it until B1's liquid (step 2) calibrates it.
- **Induction can come out positive** (seen on one smoke frame, below). u_ind is the liquid's induction minus the sum of
  the molecules' own self-induction, and the self-induction can be the larger of the two. This is the model as
  specified (system-package.md §5.4): the tool matches `ucmd singlepoint` to 3.9·10⁻¹³ on the SCF state. Whether
  QM agrees is a many-body question (proposal B step 5c).

## Run

    # the author submits, after their yes (not submitted by the agent):
    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> \
        --title "cohesion step 0 (about 1.5 h CPU)" -- bash studies/2026-12-23_cohesion-step0/run.sh

`run.sh` runs five steps, and each skips what is done, so a restarted job carries on:
1. scratch R1 parameters;
2. variant packages;
3. frames (analysis venv, h5py);
4. energies, `local/terms/<run>_<model>.json` (oracle venv);
5. report, `local/result.json` with both rules.

`UCMD_TOOLS` and `UCMD_DATA` point at the venvs and at the run data when they are not in this checkout. Exit 0
means complete and 1 means failed (studies/README.md rule 6). There is no 3, because nothing stops at a time limit.

**Estimated cost** (frame times measured on 2026-12-30 with 16 threads; R0 is assumed to cost what R1 does, since it
has the same number of Drude particles):

| species | frames | fixed charge (m1, B1, B2) | Drude (R0, R1) | total |
|---|---|---|---|---|
| EMC, 7500 atoms | 33 | 3 × 7.7 s | 2 × 35 s | about 51 min |
| DMC, 6000 atoms | 26 | 3 × 7.2 s | 2 × 31 s | about 36 min |
| EC, 10 000 atoms | 31 | 1 × 6.5 s | — | about 4 min |
| | | | | **about 1.5 h** |

## Smoke test (2026-12-30): one frame per system, not a result

`SMOKE=1 bash run.sh` evaluates frame 0 of EMC `emc_s1a` (M1), DMC (M1 and R1) and EC (M0). It took 57 s and exited 0.
The report withheld every verdict ("INCOMPLETE").
- **EMC frame 0** reproduces D2's frame 0 exactly: Coulomb −7328.13 and LJ −18441.05 kJ/mol per box. The extracted
  frames are bit-identical to D2's.
- **Bonded terms** cancel to 4·10⁻¹¹ kJ/mol in every model.
- **DMC R1:** the SCF converged in 7 CPU and 3 Reference iterations (max |F_D| 0.51 kJ mol⁻¹ nm⁻¹), and in at most 7
  for each molecule alone. Liquid induction −2388 kJ/mol; the molecules' own sum is −3412 kJ/mol.
- **EC:** ΔH_vap from frame 0, −u_inter + RT − relaxation, is 62.00, against the study's 62.00 ± 0.05.

Per molecule, frame 0 only (kJ/mol; one frame, no error, no verdict):

| | u_Coul | u_LJ | u_ind | −u_inter + RT |
|---|---|---|---|---|
| EMC M1 | −14.66 | −37.60 | 0 | 54.73 |
| DMC M1 | −16.42 | −32.00 | 0 | 50.90 |
| DMC R1 | −8.15 | −31.13 | +2.05 | 39.71 |
| EC M0 | −25.89 | −33.96 | 0 | 62.45 |
