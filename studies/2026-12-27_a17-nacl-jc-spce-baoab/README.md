# A1.7 target 2 again: Mester 2015's Γ of NaCl in SPC/E, under ADR 0020 (planned 2026-12-27)

**Status: Step 0 approved (author, 2026-12-27), submitted on its own once this study is merged; production planned,
not approved. Written before any run; nothing has run and nothing is queued.**
- Design A1.7 §9 (`docs/design/A1.7-tdf.md`) is merged with #151. The author decided its reference, criterion and
  Step 0 on 2026-12-27 (§9.6 points 2 and 3): Step 0 may be submitted once this study is merged. Nothing after Step 0
  is submitted before the author decides the time step and the GPU time of the full study (§9.6 points 4 and 5). That
  approval is step 1 of ucmd-analysis#25.
- This study replaces the cancelled `2026-11-27_a17-nacl-jc-spce`. It reuses that study's reference, recipes and
  criterion, and none of its data.
- Text marked *proposed* is an addition to design §9 that the author decides with it (§9 of this README).
- Text marked *mine* is a derivation or estimate of the agent who wrote this, not a printed equation.

## 1. Question

Does the structure-factor TDF of A1.7 reproduce the published non-ideality of a 1:1 electrolyte? The test is
Γ(m) = 1 + d ln γ±/d ln m of NaCl (Joung–Cheatham ions in rigid SPC/E) at 1, 2 and 3 mol/kg, 298.15 K and 1 bar, against
Mester & Panagiotopoulos 2015.

Until it passes, every electrolyte TDF and every D± computed from one stays "not validated" (`_meta.validation`,
ucmd-analysis#18).

## 2. Reference (unchanged from 2026-11-27)

| m (mol/kg) | Γ_ref | σ_ref |
|---|---|---|
| 1 | 1.078 | 0.029 |
| 2 | 1.389 | 0.075 |
| 3 | 1.760 | 0.146 |

- **Source:** Mester & Panagiotopoulos 2015, SI Table IV (ln γ± at nine molalities) and Eq. 3 with SI Table XIII (their
  fit). Ledger entry `mester2015_jc_spce_lngamma`.
- **How it is computed:** `reference.py` writes `reference.json`. Γ_ref is the derivative of the printed fit. σ_ref is
  the spread of 20 000 refits to Table IV, times the Birge ratio 2.08.
- `reference.py` is the 2026-11-27 script unchanged, and writes the same `reference.json` bit for bit (`cmp`, and a test).
- Γ is `TDF_molal` of ucmd-analysis: the ions as one species, water as the solvent.

## 3. Model and systems (unchanged)

- **Model:** builder set `nacl-jc-spce` on ucmd-builder `main`, approved 2026-11-27.
  - SPC/E as printed by Berendsen, Grigera & Straatsma 1987, p. 6271.
  - Na⁺ and Cl⁻ from Joung & Cheatham 2008, Table 5, SPC/E column; Lorentz–Berthelot mixing.
  - Cross-checked against Mester's SI Tables I–II (builder `tests/test_nacl_spce.py`).
- **Packages:** `recipes/` are the 2026-11-27 recipes, unchanged except for their comments. They are packed at Mester's
  ⟨V⟩ (SI Table IV) and minimized with the constraints (`control.py prep`).

| system | water | NaCl | m (mol/kg) | atoms | role |
|---|---|---|---|---|---|
| nacl_m3_w4000 | 4000 | 216 | 3 | 12 432 | judged |
| nacl_m2_w4000 | 4000 | 144 | 2 | 12 288 | judged |
| nacl_m1_w4000 | 4000 | 72 | 1 | 12 144 | judged |
| nacl_m3_w2000 | 2000 | 108 | 3 | 6 216 | size check (reported only); Step 0's system |

- **Model protocol:** Mester's (p. 044507-5): rigid SPC/E; LJ and Coulomb cut at 0.9 nm; LJ potential-shift; PME 10⁻⁶;
  298.15 K and 1 bar.
- **Assumption:** no dispersion correction, because Mester mention none.

## 4. Step 0: the temperature question (design §9.4)

The cancelled run read 280.6 K against 298.15 K under the Nosé–Hoover chain at 2 fs. Step 0 tests that the new protocol
puts this system where ADR 0020 says it should be, before any target run.

### 4.1 Runs and criteria (the gate)

**Runs:**

| run | engine | protocol | length | frames |
|---|---|---|---|---|
| `step0` | GPU (bridge, HIP mixed) | Langevin BAOAB γ = 1 ps⁻¹, Monte Carlo barostat, 2 fs; fresh velocities at T₀ | 1 ns | positions, velocities, forces every 1 ps |
| `step0_cpu` | CPU reference engine | the same, with C-rescale; starts from the pilot's last frame, its velocities included | 60 ps | all three every 0.1 ps |

**Criteria** (`step0.py gate`; the GPU run after 100 ps, the CPU run after 2 ps; standard errors from 10 blocks):
1. T_com = 298.15 K within 0.5 K or 2 SE. This is the check of ADR 0020 item 2.
2. The on-step temperature reads T₀ − ΔT_half, as ADR 0020 item 1 expects for BAOAB.
   - The test is that the per-frame difference T_on − (T₀ − ΔT_half) lies within 0.5 K or 2 of its SE, whichever is
     larger, as in criterion 1.
   - ΔT_half is computed on every frame; ADR 0020 asks for at least 20.
3. The CPU engine's T_on and T_com equal the GPU's, each within 2.7 combined SE, with no 0.5 K floor.

- **Tolerances** (decided by the author on 2026-12-28; design §9.4):
  - Criterion 2 has criterion 1's 0.5 K floor, for the terms §4.2 leaves out.
  - Criterion 3 uses 2.7 combined SE, the 5 % limit for two comparisons: Student's t with 9 degrees of freedom gives
    2.685 (10 blocks). The CPU run is 60 ps, which makes the limit about 1.2–1.7 K for T_on (reviewer's estimate).
  - False alarms for correct engines, as estimated by the session that reviewed this study, from a simulation with an
    assumed correlation time of 0.5–1 ps: below 1 % for criterion 2 and 5–6 % for criterion 3. With 2 SE and a 20 ps
    CPU run, the whole gate failed wrongly in 29–40 % of cases. That simulation is not in this repository.
- **Pass:** all three. Only then do the production jobs start; they wait for the gate job.
- **Fail:** stop and report. No production job runs.

**What Step 0 does and does not show (design §9.6 Q3):** it shows that the new protocol is sound. It does not explain the
280.6 K. §4.3 proposes an explanation and a test of it.

### 4.2 ΔT_half with rigid water (*mine*)

- ADR 0020 defines ΔT_half = Δt² ⟨Σ F²/(4m)⟩ / (N_dof k) for flexible molecules. The Gruber chain's `dthalf.py` says it
  assumes no constraints.
- With constraints, only the part of the force projected onto the constraints changes the velocities. For a rigid
  molecule: Σᵢ |f⊥,ᵢ|²/mᵢ = |F|²/M + τ·I⁻¹τ, with total force F, torque τ about the centre of mass and inertia tensor I.
  `rigid.py` uses this with N_dof = 3N − N_c − 3. The tests check it against the projection with plain linear algebra.
- **Left out:** the curvature and centripetal terms of the constrained dynamics.
  - My estimate is a few tenths of a kelvin, up to about 0.5 K for SPC/E at 2 fs (order of magnitude, *mine*).
  - So criterion 2 at 2 SE alone could fail on this formula rather than on the engine. It therefore has criterion 1's
    0.5 K floor (author, 2026-12-28; §9 of this README).
- **Beside it:** the unprojected value, what `dthalf.py` would give, is reported. It is larger by T_c (§4.3).

### 4.3 A likely cause of the 280.6 K (*proposed, mine*; reported, never a gate)

**Update (2026-12-28).**
- **The order is fixed in ucmd-engine#28** (merged 2026-12-27 as `b2611e2`; E2.5 §7, UnitcellMD#168). R now acts
  before the thermostat's second half step, in the engine and in the bridge. Whether the old order explains all of the
  cancelled run's 17.55 K is open: no rigid-water run has shown it.
- **The BAOAB arms never took that path, so none of them waits for the fix.**

  | arm | thermostat, constraints | reads K before RATTLE? |
  |---|---|---|
  | `step0` (GPU) | bridge `langevin_baoab`: velocities constrained after O and at the end; Monte Carlo barostat (no K) | no |
  | `step0_cpu` | engine BAOAB: R after O; C-rescale reads the committed (constrained) velocities (`dynamics.rs`, `scaling_pressure`) | no |
  | production, extensions | as `step0` | no |
  | `step0_nhc` | velocity Verlet with the Nosé–Hoover chain, on a build with ucmd-engine#28 | no (the old order: yes) |

- **`step0_nhc` stays in `submit-step0`, on a build with the fix, reported only** (author, 2026-12-28, on the recommendation
  to keep it; the proposal of 2026-12-27 to leave it out is withdrawn).
  1. `control.py step0-nhc` refuses a binary whose `ucmd --version` names a commit without `b2611e2`, and a dirty or
     unknown build (`require_thermostat_order_fix`). The checkout's HEAD does not count: after a `git pull` without a
     rebuild it is newer than the binary. One study runs one build (§8), so this arm runs on the build of every other
     arm.
  2. **Reading (`step0.py nhc`; it replaces the reading below):** "at T0" if T_on − T₀ lies within 0.5 K or 2 SE,
     criterion 1's rule (ADR 0020 item 2). It is the fix's first test in rigid water with ions.
  3. **Reported, without a verdict:** T_c/2 from the same frames, the deficit the old order would give in this system
     (E2.5 §7), beside the cancelled run's 17.55 K. That run had twice the water, τ = 1 ps and no recorded SE, so the
     two numbers are a comparison of size, not a test. `step0.py gate` reports T_c/2 from `step0`'s BAOAB frames as
     well (`reported.half_T_c_K`).
  4. Never a gate; no job waits for it. About 30 CPU minutes.

The text below is the plan as written before the update. Its reading (T_on = T₀ − T_c/2) assumed the old order and
is replaced by item 2 above.

**The operator order.**
- E2.5 §2 places the thermostat before the velocity constraint: O(½) B(½) A(1) S F B(½) O(½) **R**.
- Both backends do exactly this:
  - the engine: `crates/ucmd-md/src/dynamics.rs`, `step_with`: kick, then `thermostat.apply`, then `rattle`;
  - the bridge: `bridge/src/ucmd_bridge/integrators.py`, `nose_hoover_chain`: `_kick`, then `_chain`, then
    `addConstrainVelocities`.
  - The bridge code is the same in `c2cc427` (the cancelled run's bridge) and in `main` (checked with `git diff`).
- E2.5 notes that "thermostat scaling preserves v_ij·r_ij = 0". That is true of the scaling. But the chain's force term
  reads the kinetic energy (`twoK = Σ m v²`) before R.
  - At that point the velocities still carry components along the constraints: from B(½), since the provider forces
    contain no constraint forces, and from the SHAKE velocity correction.
  - R then removes K_c = (Δt²/8) Σ |F_c|²/m, with F_c the constraint force (to leading order).

**The prediction.**
- The first O(½) of each step reads the true K; the second reads K + K_c.
- The chain holds the mean of what it reads at T₀. So the displayed on-step temperature settles at
  **T_on = T₀ − T_c/2**, with T_c = 2⟨K_c⟩/(N_dof k).
- Size (order of magnitude, *mine*): intermolecular forces of about 10³ kJ mol⁻¹ nm⁻¹ on the H atoms along their O–H
  bonds give T_c/2 of order 15 K at 2 fs. The cancelled run was 17.55 K low.
- Without constraints R removes nothing. That fits every flexible run, for example V-3's `nhc-shift` with its molecule
  centres at 293.65 ± 0.49 K against 293.15 K.

**The test.**
- `rigid.py` computes the exact constraint force of every rigid molecule, m a − f. The acceleration a comes from the
  rigid-body equations, with ω from the stored velocities.
- `step0_nhc`: 20 ps on the CPU engine, from the pilot's last frame. Nosé–Hoover chain τ = 0.1 ps, chain 3, target T₀,
  no barostat; frames as `step0_cpu`.
- **Reading, fixed now (`step0.py nhc`):** "consistent with the hypothesis" if T_on − (T₀ − T_c/2) lies within the
  largest of 0.5 K, 2 combined SE, or 10 % of T_c/2. Here T_c/2 comes from the same frames. The 10 % allows for the
  discrete RATTLE multiplier against the exact constraint force (*mine*).
- **Also reported:** the cancelled run's deficit of 17.55 K beside this T_c/2. That run had 4000 water at the same
  composition and Nosé–Hoover τ = 1 ps; its SE is not recorded.
- **Cost:** about 30 CPU minutes. No GPU.

**What it means either way.**
- *Consistent:* the 280.6 K was the operator order, not this system. Every Nosé–Hoover run with constraints holds its
  displayed temperature T_c/2 below the target. The engine's CSVR sits at the same place, so it is affected too.
  - Runs with constraints so far: the cancelled NaCl run, and V-3's arm X. Arm X's T_com − T_on is unaffected; its
    displayed temperature is not.
  - The fix is an engine matter: an amendment of E2.5 §2 (R before the second O(½), or the chain reading K after R).
    It is not part of this study.
- *Not consistent:* the cause stays open. Step 0's gate does not depend on it.

## 5. Production (design §9.4 Step 1)

### 5.1 Protocol

- **Integration** (ADR 0020 for statics): Langevin BAOAB, γ = 1 ps⁻¹, at T₀ = 298.15 K.
- **Barostat:** Mester's 1 bar and 2 ps; on the GPU the bridge's Monte Carlo barostat, every 25 steps.
- **Precision:** mixed, as ADR 0012 admits for thermostatted runs.
- **Time step:** 2 fs, Mester's (design §9.6 Q4). For 1 fs only `DT_FS` in `control.py` changes: its intervals are set
  in ps, and `analyze.py` and `step0.py` read the step from each run's `run.toml`.
- **Velocities:** fresh at T₀. Centre-of-mass motion is removed every 1000 steps.
- **Length:** 42 ns per system (21·10⁶ steps); the first 2 ns are not analysed.

### 5.2 Outputs

- Positions **and velocities** every 5 ps; the thermo table every 1 ps; a checkpoint every 1 ns.
- **Deviation from design §9.4, outputs only:** §9.4 asks for velocities every 1 ps in the first ns. Here they come with
  every frame, through the whole run.
  - *Why:* an extension is a restart of the same run with more steps. The engine leaves `steps` out of its restart
    fingerprint (ucmd-io `RunConfig::fingerprint`), so the output intervals cannot change inside a run.
  - T_com is then checked over the whole analysed run.
  - *Cost:* disk. About 2.5 GB per 4000-water run at 42 ns, 1.25 GB for the 2000-water run; about 20 GB in all if every
    judged run reaches 102 ns.

### 5.3 Extension rule (fixed now; it reads only the SE, never the value)

`analyze.py extension SYSTEM` keeps only the standard error. A judged system continues in 20 ns segments, up to 102 ns:
- at 2 and 3 mol/kg, while SE(Γ) > σ_ref (design §9.4);
- at any of the three concentrations, while the code refuses its blocks as shorter than 5 relaxation times of the
  slowest mode (the rule of 2026-11-27).

Still refused at 102 ns, the system is "not resolved". The size check is never extended.

## 6. Criterion (fixed before any run; design §9.5)

1. **Each 4000-water system:** |Γ − Γ_ref| ≤ 2 √(SE² + σ_ref²).
   - Γ is `TDF_molal` from all analysed frames (every second frame, 10 ps), form `matrix`, k ≤ 4 nm⁻¹.
   - SE is the standard error over 10 blocks.
   - Blocks shorter than 5 τ of the slowest mode are refused; the run is continued (§5.3).
2. **Precision condition:** at 2 and 3 mol/kg, SE ≤ σ_ref after any extensions.
   - Inside the band but with SE > σ_ref, the result is "not resolved", not a pass.
   - Outside the band it is a FAIL, whatever the SE (*proposed clarification*: §9.5 leaves this case unstated).
   - At 1 mol/kg the band excludes Γ = 1 only if SE ≤ 0.026. That point still counts, as approved on 2026-11-27.
3. **Validity:** a run whose T_com is not within 2 SE or 0.5 K of T₀ is flagged (ADR 0020 item 2) and not judged
   (*proposed*: §9.5 does not say what a failed T_com check means).
4. **Target 2 passes** if Step 0 passed and all three systems pass.
   - FAIL if any judged system fails. "Not resolved" if none fails and one is not resolved.
   - Only after a pass is `VALIDATION` in ucmd-analysis `thermodynamic_factor.py` updated, test-first, naming the
     report.
5. **Nothing is tuned on the result.** A failure is reported as one, and the TDF stays "not validated".

## 7. Reported, not used for the verdict (design §9.5 item 4)

- The 2000-water box against the 4000-water box at 3 mol/kg: difference and combined SE.
- Γ at k ≤ 3 and 5 nm⁻¹, and with the forms `coulomb` and `scalar`.
- Newman's molar TDF and ν_e.
- ⟨V⟩ per 500 water against Mester's SI Table IV. A difference above 0.5 % is reported as a model or protocol difference.
- ln γ±(3) − ln γ±(1) = ∫ (Γ − 1) d ln m: the trapezoid over our three points, against the printed points of Table IV
  (0.34 ± 0.07).
  - The rule's own bias is reported beside it: 0.394 with Γ_ref, against 0.371 from Mester's fit.
- Step 0: the volume of the 2000-water box after 1 ns against Mester's (an early check of the dispersion assumption); the
  unprojected ΔT_half; T_c/2.

## 8. Running (on the workstation, after approval)

**Build.**
- `control.py` runs `ucmd` and the `ucmd-openmm` client of the main checkout `ucmd-engine/`, as M1 control A1 does.
  - Its bridge writes trajectory velocities and forces. The `gpu-hip-mixed` tag's bridge `c2cc427` drops them
    (`tools/queue/docs/agents.md`, #117), so this study does not use the study driver's build.
  - `A17_UCMD` and `A17_OPENMM_CLIENT` name another build instead, for example the pinned `eb50e42` build of the `-pol`
    tags.
- The first engine stage writes `build.json` (paths, the binary's sha256 and `ucmd --version`, both git heads). Every later stage stops on
  another build: one study, one build (`docs/decisions/delegated-2026-11-28.md` §2 G).
- While A1 runs, nobody rebuilds `ucmd-engine/` (agents.md). A rebuild between Step 0 and production would stop this
  study at its next stage, which is intended.

**Data:** on ext4, before the first run:
`tools/study/runs_on_ext4.sh studies/2026-12-27_a17-nacl-jc-spce-baoab`. The GPU worker mounts `~/ucmd-runs`
(`UCMD_OPENMM_MOUNTS`).

**Jobs**, submitted in two steps (`--dry-run` prints them):

| submitted by | job | tag | waits for | about |
|---|---|---|---|---|
| `submit-step0` | `prep` | cpu | `--after` jobs, if any | 30 min |
| | `step0` | gpu-hip-mixed | prep | 1 h |
| | `step0-cpu` | cpu | step0 | 1.5 h |
| | `step0-nhc` | cpu | step0 | 30 min |
| | `gate` | cpu | step0, step0-cpu | minutes |
| `submit-runs` | `run SYSTEM` (×4, strongest first) | gpu-hip-mixed | the gate job in `jobs.json` | design §9.4 |
| | `extension SYSTEM` (×3) | cpu | its run | minutes; may submit the next segment |

- `submit-step0` is what the author approved on 2026-12-27 (design §9.6 points 2 and 3). It writes the job ids to
  `jobs.json` and refuses a second time.
- `submit-runs` comes only after the author's decision on the time step and the GPU time (design §9.6 points 4 and
  5). It refuses if Step 0 was not submitted, if the runs were submitted before, or if `result/step0.json` records a
  failed gate. A failed gate job also releases none of its waiting jobs in the queue.

When every run is complete and no extension is pending, the last job writes `result/result.json` (`analyze.py verdict`).

**Priorities** (the author's; design §9.6 Q5):
- The M1 control A1 runs at −1 on the GPU into January.
- A job with a higher priority runs when the GPU next frees, before A1's remaining jobs; it does not stop a running job.
- My recommendation: `--priority-step0 0` (it delays A1 by about an hour); `--priority-runs -2` (after A1), or −1 or 0
  if the TDF should be validated sooner (A1 then moves by 1–4 GPU days).

**Commands, from the UnitcellMD root:**

    ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-27_a17-nacl-jc-spce-baoab
    python3 studies/2026-12-27_a17-nacl-jc-spce-baoab/control.py inputs /tmp/a17-inputs      # look at every input
    python3 tools/queue/ucmd_queue.py jobs
    python3 studies/2026-12-27_a17-nacl-jc-spce-baoab/control.py submit-step0 --priority-step0 0 --as <session> --dry-run
    python3 studies/2026-12-27_a17-nacl-jc-spce-baoab/control.py submit-step0 --priority-step0 0 --as <session>
    # only after design §9.6 points 4 and 5 are decided:
    python3 studies/2026-12-27_a17-nacl-jc-spce-baoab/control.py submit-runs --priority-runs -2 --as <session> --dry-run
    python3 studies/2026-12-27_a17-nacl-jc-spce-baoab/control.py submit-runs --priority-runs -2 --as <session>

**Not checked here** (this was prepared on another machine, without the engine, Packmol or a GPU):
- the build and minimization of the packages;
- a CPU smoke run of the generated inputs;
- that a restart with raised `steps` continues the trajectory. The engine excludes `steps` from its restart
  fingerprint, and the production checkpoint interval divides 42, 62, 82 and 102 ns.

Before the first submission, the author runs `prep` by hand, or as a CPU job, and a 20-step CPU run of `inputs/step0`.

## 9. Open for the author

The questions of design §9.6 (Q1 is decided: option (c), #25), plus three that this study adds:
1. The tolerances of Step 0's criteria 2 and 3: 2 combined SE, as proposed. Criterion 2 may need "or 0.5 K" (§4.2).
   **Decided 2026-12-28 (author):** criterion 2 within 0.5 K or 2 SE; criterion 3 within 2.7 combined SE, no floor,
   with a 60 ps CPU run (§4.1).
2. The Nosé–Hoover arm (§4.3): run it (about 30 CPU minutes, reported only) or leave it out of `submit`.
   **Decided 2026-12-28 (author):** run it, on a build with ucmd-engine#28, reported only (§4.3, update). The
   proposal of 2026-12-27 to leave it out of `submit` is withdrawn.
3. §6 items 2 and 3: outside the band is a FAIL whatever the SE; a failed T_com check means "not judged".
4. *Proposed, not approved (2026-12-27):* design §9.5 items 6–8 and §9.6 Q6 now carry items 1 and 3 and say what
   follows each outcome (Step 0 fails, FAIL, "not resolved", `incomplete`, pass). `incomplete` is the state
   `analyze.py overall()` gives when Step 0 did not pass or a system is not judged; §6 item 4 does not name it yet.

## 10. Files

| file | what |
|---|---|
| `control.py`, `test_control.py` | inputs, stages and queue jobs (standard library) |
| `step0.py`, `test_step0.py` | Step 0's criteria (§4.1) and the Nosé–Hoover reading (§4.3) |
| `rigid.py`, `test_rigid.py` | temperatures, ΔT_half and T_c of rigid molecules |
| `analyze.py`, `test_analyze.py` | Γ, the criterion (§6), the extension rule (§5.3), the reported items (§7) |
| `reference.py`, `reference.json` | Γ_ref and σ_ref (§2), unchanged |
| `recipes/` | the four systems (§3), unchanged |
