# C0 (POL-D4): neat EC, EMC and DMC with the published OPLS&Pol (R0), the reproduction gate (planned 2026-12-12)

**Status: set up, not submitted. Nothing here is a result.** The protocol, the analysis and the pass criterion
are fixed here before the first run (publication rule). The two proposed numbers of the criterion (§5, Q1) were
confirmed on 2026-12-19 (§9). Arm L can run now (ucmd-engine #5 is merged). Stages 1 and 2 also need a GPU worker
with POL-D3p (NPT with Drude particles; §6).

Three study folders belong to C0. This README is the plan for all three:

| folder | what | needs |
|---|---|---|
| `2026-12-12_pol-c0-neat-r0` (this one) | stage 1: NPT, 10 ns | ucmd-engine #5, **POL-D3p** |
| `2026-12-12_pol-c0-neat-r0-nvt` | stage 2: NVT, 20 ns, at the mean NPT volume of stage 1 | stage 1 done |
| `2026-12-12_pol-c0-neat-r0-lit` | arm L: NVT, 20 ns, at OPLS&Pol's printed density | ucmd-engine #5 |

## 1. Question

Does our implementation of the published OPLS&Pol model (Wang & Wu 2026, npj Comput. Mater. 12, 248; stage R0 of
`docs/design/polarizability.md` §4) give OPLS&Pol's own numbers for the neat solvents?

- density ρ: their SI Table 12, column OPLS&Pol;
- self-diffusion D of the molecules: their SI Table 13, column OPLS&Pol.

This is step D4 of the plan (§7): "reproduction gate: within the paper's scatter, else stop and report". It tests
the whole chain (builder source `opls-pol`, spec 0.2.0, the Rust reference forces, the OpenMM bridge) against a
published number before any result of the polarizable model is trusted (publication rule 4).

Second, reported but not part of the gate: the same numbers against experiment (targets T6 and T7 of
`docs/design/polarizability.md` §2, rows in `docs/research/targets/targets.json`).

## 2. Systems and states

| system | molecules | atoms + Drude particles | temperature | start box (OPLS&Pol's printed ρ) |
|---|---|---|---|---|
| `ec_200` | 200 EC | 2000 + 1200 | **20 °C** (author, 2026-12-11) | 1.3158 g/cm³, 2.8116 nm |
| `emc_200` | 200 EMC | 3000 + 1400 | 25 °C (298.15 K) | 1.0266 g/cm³, 3.2294 nm |
| `dmc_200` | 200 DMC | 2400 + 1200 | 25 °C (298.15 K) | 1.0670 g/cm³, 3.0379 nm |

- **200 molecules, as OPLS&Pol** (SI Tables 3 and 4, "Neat EC/EMC/DMC"). The same N matters for D: D from a
  periodic box depends on the box size (Yeh–Hummer), and OPLS&Pol print D without a correction (SI Note 10). With
  the same N the uncorrected values compare directly.
- **Temperatures.** SI Figs. 23 and 32 (images, read 2026-12-12) put neat EMC and neat DMC at 298.15 K. Neat EC is in
  SI Table 3 (system 7), but no figure or table gives its temperature. So EC runs only at 20 °C, the author's choice
  (a supercooled liquid: EC melts near 36 °C; no measured ρ or D exist there). **EC therefore cannot enter the gate**
  (§5); its numbers are reported next to OPLS&Pol's with this caveat. EC at 298.15 K runs too, as a labelled extra
  (Q2, decided 2026-12-19): never a gate value.
- **Model:** the builder's source `opls-pol` (ucmd-builder main from 27f25bb): q′, α, K_LJ of SI Tables 7–10, the LJ
  table of SI Fig. 2, Drude springs K_D = 500 kcal mol⁻¹ Å⁻², Drude mass 0.4 amu, Thole a = 2.6 to 1.2 nm; bonded terms,
  masses and geometries of the library set `opls-aa-carbonates` (OPLS&Pol's own bonded values are in an image, SI
  Fig. 1). Neat liquids need only the self pairs EC–EC 0.4518, EMC–EMC 0.9764, DMC–DMC 0.9642 (SI Table 10). No
  unprinted K_LJ is used.

## 3. Protocol

OPLS&Pol's protocol (main text, Methods; SI Note 11, their LAMMPS input): minimization; NPT 10 ns at 1 atm; NVT
20 ns; the last 10 ns analysed. 1 fs; dual Nosé–Hoover with the atoms at T (200 fs) and the Drude relative motion at
1 K (50 fs); barostat 1000 fs; LJ and real-space Coulomb cut at 12 Å with the LJ tail correction; PPPM to 10⁻⁵;
1-4 scaling 0.5; SHAKE on C–H bonds.

Ours (`study.toml` of each folder, spec 0.2.0):

| setting | value | source or reason |
|---|---|---|
| step | 1 fs, velocity Verlet | OPLS&Pol |
| thermostat | `nose-hoover-chain`, τ 0.2 ps, chain 3 | OPLS&Pol's 200 fs; chain length 3 is ours (not printed) |
| `[drude]` | `temperature_K = 1.0`, `tau_ps = 0.05` | SI Note 11 (`tgnpt/drude temp T T 200 1.0 50`) |
| barostat (stage 1) | `c-rescale`, 1.01325 bar, τ 1 ps, every 50 steps | 1 atm and 1000 fs as OPLS&Pol; the kind is what our spec has (the bridge maps it to OpenMM's MonteCarloBarostat) |
| nonbonded | cutoff 1.2 nm, PME 10⁻⁵, LJ truncated with tail correction | OPLS&Pol |
| neighbour skin | 0.1 nm | technical: the reference single point needs cutoff + skin ≤ half the cell (EC box 2.81 nm) |
| constraints | none | the bridge refuses constraints with Drude particles (deviation, §3.3) |
| COM motion | removed every 100 steps | our convention |
| seeds | 20261212 (stage 1), 20261213 (stage 2), 20261214 (arm L), plus crc32 of the run id | — |

### 3.1 Start packages (`make_packages.sh`)

No engine minimizes a package with Drude particles (`ucmd minimize` refuses them; the bridge only relaxes the Drude
particles at fixed atoms). A packed box run without minimization starts badly: the CPU smoke test of the DMC box
(§8) had 42 kbar virial pressure, +20 700 kJ/mol LJ (overlaps of the 0.2 nm packing tolerance) and +7100 kJ/mol bond
and angle strain, and the atoms were at 600–800 K after 10 fs. So:

1. build the polarizable package from `recipes/<s>_200.toml`;
2. build its **fixed-charge twin**: the same recipe with `source = "library"`, `set = "opls-aa-carbonates"`. It has
   the same packing (same seed and templates; the positions are byte-identical, checked) and the same bonded terms;
3. minimize the twin with `ucmd minimize` (FIRE to max |F| < 100 kJ/mol/nm; 110–200 steps);
4. put the twin's minimized positions into the polarizable package (`ucmd-build positions --match names`, which
   refuses packages whose atoms differ and validates the result). The provenance of the package says so. The
   packages of 2026-12-12 were made by the former `tools/study/positions_from_package.py`; the builder command,
   which replaced it (#74), gives byte-identical positions and the same documents apart from provenance (checked
   2026-12-17 on all three).

The twin's charges and LJ differ from OPLS&Pol's; they only remove overlaps and strain before 10 ns of equilibration.
Accepted 2026-12-19 (Q3, §9). The run itself then relaxes the Drude particles before its first step (spec 0.2.0,
ADR 0026 choice 8).

Stage 2's packages are the last frame of each stage-1 run, scaled isotropically to the mean volume of its last 5 ns
(`../2026-12-12_pol-c0-neat-r0-nvt/make_packages.sh`, `tools/study/package_from_run.py --average-ps 5000`).

### 3.2 Arm L: NVT at OPLS&Pol's printed density

The packages of stage 1 are built at OPLS&Pol's printed densities. Arm L runs them in NVT for 20 ns and analyses the
last 10 ns, as stage 2 does. It needs no barostat, so it can run before POL-D3p. It answers the D half of the
question at OPLS&Pol's own density, so a difference in D is not a difference in density.

- **EMC and DMC only.** EC's printed density belongs to a temperature that is not printed, and EC at 20 °C has no
  printed density.
- Arm L is the first check: if its D fails the criterion of §5, the result is reported before stages 1 and 2 run.
- **Author's decision, 2026-12-21, before arm L ran:** stages 1 and 2 may start without waiting for the author if arm L
  meets the criterion. `gate.py` decides this as a queue job (§7); anything but a clear pass stops the chain.

### 3.3 Known differences from OPLS&Pol (stated with every result)

1. **No SHAKE on C–H.** Flexible C–H bonds at 1 fs. Their effect on ρ and D of a carbonate is expected to be small,
   but it is not measured here.
2. **Barostat:** Monte Carlo (via `c-rescale`) instead of their Nosé–Hoover barostat. Both sample NPT; the mean
   density is the same in equilibrium.
3. **No separate thermostat of the molecular centres of mass** (`tgnpt/drude` has one; spec 0.2.0 does not).
4. **Bonded terms** of `opls-aa-carbonates`, not their own (SI Fig. 1 is an image; M4-0 §3). The LJ table of SI Fig. 2
   was read by eye (confirmed by a second reading).
5. **Start:** minimized as the fixed-charge twin (§3.1), not with the polarizable model.

## 4. Analysis (fixed now)

- **Density (stage 1):** mean over 5–10 ns of the NPT run, from the thermo table's `volume_nm3` and the package mass;
  uncertainty: standard error of 5 blocks of 1 ns.
- **Self-diffusion (stage 2 and arm L):** `ucmd-analyze diffusion out/trajectory.h5 --temperature-K T --skip-ps 10000
  --blocks 5` (molecular centres of mass, barycentric frame, multiple time origins; 5 blocks of 2 ns, MSD slope fitted
  over 0.1–0.5 of the block length, i.e. lags 0.2–1.0 ns; mean ± standard error). As OPLS&Pol (SI Note 10), the fit
  window must lie where the log–log slope β = d ln MSD/d ln t is 1: β is computed (`ucmd_analysis.transport.beta`) and
  must lie within 0.9–1.1 over the window; otherwise the window is moved to where it does, and this is reported. No
  finite-size correction for the gate (OPLS&Pol print none, same N).
- **Against experiment (not the gate):** ρ against T7 (EMC 1.00688 g/cm³, Oh 2018; DMC 1.06333 g/cm³, Pereiro 2004;
  both 25 °C; band ±1 %); D against T6 (DMC 2.48·10⁻⁹ m²/s at 24.85 °C, Uchida 2021; EMC: no measured value), with the
  Yeh–Hummer correction using the measured viscosities (EMC 0.65, DMC 0.57 mPa s, T7 rows) as an input, because the
  model's own η needs the pressure tensor (POL-D3p) and is not computed in C0.
- **Health of every run:** T_atoms within 2 % of the target, `drude_temperature_K` near 1 K (mean < 2 K), the largest
  core–Drude distance (`drude_max_distance_nm`) without a runaway (below 0.02 nm, the usual wall), drift of the
  conserved energy reported. A run that fails these is reported, not analysed.
- **Molecule-centre temperature (added 2026-12-21, before the first run of arm L and stage 2):** arm L and stage 2
  write velocities, and `gate.py arm-l` reports T_com of each run (V-1's `com_temperature`, last 10 ns). It is not part
  of the pass criterion. Reason: the thermostat target is T₀ itself, while ADR 0020 lowers it for transport runs,
  because the bridge's Nosé–Hoover integrator holds the half-step kinetic energy. T_com may therefore sit about
  ΔT_half/3 below T₀. ΔT_half of a Drude box is not measured; for M1 it is 4–6 K, which would mean 1.5–2 K. At an
  activation energy of about 14 kJ/mol, 1 K moves D by about 2 %, against the ±20 % band. If OPLS&Pol's LAMMPS
  thermostat holds the on-step kinetic energy, the comparison is not like for like by that amount. Whether to
  change the target is the author's decision; the measured T_com is what it is decided on.
- **Not in C0:** ΔH_vap (needs gas-phase Drude runs), η (needs the pressure tensor, POL-D3p) and ε (T8; the trajectory
  holds no Drude positions, so the induced dipoles are missing). They are follow-ups.

## 5. Pass criterion (fixed; Q1 confirmed 2026-12-19)

The gate quantities are ρ (stage 1) and D (stage 2) of **EMC and DMC at 298.15 K**. OPLS&Pol print no uncertainty
for SI Tables 12 and 13 and no number of runs, so "the paper's scatter" has to be made numeric:

| quantity | OPLS&Pol | tolerance | interval | why this number |
|---|---|---|---|---|
| ρ EMC | 1.0266 g/cm³ | ±0.007 g/cm³ | 1.0196–1.0336 | OPLS&Pol's own scatter about experiment: MAE 0.007 g/cm³ over EC, FEC, EMC, DMC (main text, Fig. 4c). A reproduction should be at least as close to them as they are to experiment. It is 0.7 %, inside the T7 band |
| ρ DMC | 1.0670 g/cm³ | ±0.007 g/cm³ | 1.0600–1.0740 | as above |
| D EMC | 0.9150·10⁻⁹ m²/s | ±20 % | 0.732–1.098·10⁻⁹ | no printed scatter; the approved T6 band for D |
| D DMC | 1.5730·10⁻⁹ m²/s | ±20 % | 1.258–1.888·10⁻⁹ | as above |

- **Pass:** all four inside their intervals.
- **Fail:** any value outside its interval by more than two of our standard errors. Then C0 stops, and the numbers
  are reported with the differences of §3.3 (no tuning, no rerun with other settings before the author has seen it).
- **Inconclusive:** a value outside its interval by less than two standard errors, or a standard error larger than a
  quarter of the tolerance: the run is extended (same protocol), not judged.
- **Arm L** uses the same D intervals as a first check (§3.2). Stage 2 is the gate value.
- **EC** (20 °C, and 25 °C as a labelled extra): reported next to OPLS&Pol's 1.3158 g/cm³ and 0.3164·10⁻⁹ m²/s with the temperature caveat; no
  verdict.

## 6. Before the first run

- ucmd-engine #5 merged, and a GPU profile whose bridge and `ucmd` binary contain it (§7).
- Stage 1 only: POL-D3p merged. If D3p changes what a barostat with Drude particles means in run.toml, the
  `[run_template.barostat]` table of stage 1 is revised to it before the first run (no run exists yet, so this is
  allowed by rule 2 of `studies/README.md`). The bridge of ucmd-engine #5 already runs the stage-1 run.toml (smoke
  test, §8), but its NPT with Drude particles is not validated: that is D3p's task.
- Q1–Q4 confirmed: done 2026-12-19 (§9).
- For stages 1 and 2: the GPU worker restarted after 2026-12-19, so that its `-pol` tags run ucmd-engine `eb50e42`.

## 7. Running (by the lead; agents do not submit GPU jobs here)

The three folders live on the Linux disk (`~/ucmd-runs/<study>`, linked from `studies/`; kernel 7.3.4 cannot read
some large files on the data disk). The packages of stage 1 and arm L are built (`make_packages.sh`).

The queue worker runs the root checkout's `tools/study/ucmd_study.py`, which does not have
`[scan.temperature_C_by_system]` yet; it would plan every system at 20 and 25 °C. **Always submit with `--runs`**, which
names exactly the C0 runs and works with both versions of the driver.

    # Tag (corrected 2026-12-17, Claude): Drude packages need the `-pol` tags (`gpu-hip-mixed` runs an engine without
    # Drude support), and double (#73, Q4; tools/queue/docs/agents.md). Stage 1 also needs the GPU
    # worker restarted after 2026-12-19 (its -pol tags then run ucmd-engine eb50e42 with POL-D3p).
    # arm L
    python3 tools/queue/ucmd_queue.py submit study 2026-12-12_pol-c0-neat-r0-lit --needs gpu-hip-double-pol \
        --runs emc_200/T25C dmc_200/T25C --title "C0 arm L: neat EMC, DMC at OPLS&Pol's density (R0)" --as <session>

    # Submitted 2026-12-21 as one chain with --after: arm L -> gate.py arm-l -> stage 1 -> gate.py density
    # -> make_packages.sh -> stage 2. A gate that does not pass exits non-zero, and the jobs behind it keep waiting.
    # gate.py checks §4's health limits, beta (at six lags, even in ln t, over the fit window) and §5's rules.

    # stage 1, after POL-D3p
    python3 tools/queue/ucmd_queue.py submit study 2026-12-12_pol-c0-neat-r0 --needs gpu-hip-double-pol \
        --runs ec_200/T20C ec_200/T25C emc_200/T25C dmc_200/T25C --title "C0 stage 1: NPT of neat EC, EMC, DMC (R0)" --as <session>

    # stage 2, after stage 1 is done: packages first, then the runs
    bash studies/2026-12-12_pol-c0-neat-r0-nvt/make_packages.sh
    python3 tools/queue/ucmd_queue.py submit study 2026-12-12_pol-c0-neat-r0-nvt --needs gpu-hip-double-pol \
        --runs ec_200/T20C ec_200_T25C/T25C emc_200/T25C dmc_200/T25C --title "C0 stage 2: NVT of neat EC, EMC, DMC (R0)" --as <session>

- **EC and mixed precision:** on the OpenMM CPU platform (single-precision pair forces) the EC box fails the
  conformance check, energy 2.1·10⁻⁶ relative against the limit 10⁻⁶ (forces pass); on the Reference platform it
  agrees to 3.8·10⁻¹⁰. EMC and DMC pass on the CPU platform. If `ec_200/T20C` fails the check on HIP mixed too, it is
  refused (nothing runs) and needs `gpu-hip-double-pol`. *(Decided 2026-12-19, Q4: all of C0 runs in double.)*
- **Cost (a guess; the first run measures it):** the 7036-atom LJ box ran 99 ns/day on the MI50 and the complete
  Drude model costs 1.39× (ucmd-engine #5). Small boxes use the GPU less well; at 50–150 ns/day arm L takes 6–20 GPU
  hours (2 × 20 ns), stage 1 5–15 h (3 × 10 ns), stage 2 10–30 h (3 × 20 ns). Disk: about 0.2 GB per 20 ns run.

## 8. Evidence so far (2026-12-12, CPU only)

- **Packages:** `make_packages.sh` builds all three; each validates (`ucmd-build check`, ucmd-spec 0.2.0). Two builds
  from the recipes give byte-identical positions. Twin minimizations (FIRE, max |F| < 100 kJ/mol/nm): EC 201 steps (E 40 946 → 309 kJ/mol;
  repeated, bitwise identical), EMC 111 steps (9965 → −17 699 kJ/mol), DMC 134 steps (10 038 → −24 167 kJ/mol).
- **run.toml:** the driver writes all eight run.toml files of the three folders; each passes `ucmd-spec validate-run`
  and `ucmd check`.
- **Smoke test** (engine at ucmd-engine #5's head 15f457d, which contains main's #4; OpenMM 8.6.1 CPU platform,
  4 threads, nice; 200 steps):
  - arm L, `dmc_200/T25C`: `ucmd run` writes the extended reference single point (3600 particles: 2400 atoms and
    1200 Drude particles); conformance energy 5.5·10⁻⁷, forces 3.4·10⁻⁶ (relative); T_Drude 0.3–0.7 K; largest
    core–Drude distance 0.0078 nm; the trajectory validates (ucmd-spec) and `ucmd-analyze diffusion` reads it.
  - stage 1, `dmc_200/T25C` (with the barostat): runs; conformance 2.1·10⁻⁷ / 7.0·10⁻⁶; the volume moves. Not a
    validation of NPT with Drude particles (POL-D3p).
  - stage 1, `ec_200/T20C`: refused by the conformance check on the CPU platform (energy 2.1·10⁻⁶, §7); Reference
    platform: energy 3.8·10⁻¹⁰, forces 1.1·10⁻¹³.

## 9. Questions (answered 2026-12-19, see the end)

- **Q1. Tolerances of §5:** ρ ±0.007 g/cm³ (OPLS&Pol's MAE against experiment) and D ±20 % (the T6 band), since the
  SI prints no uncertainty? *(Recommended: yes.)*
- **Q2. EC at 298.15 K as well?** It is the temperature of every other neat run in SI Figs. 23 and 32, so it is the
  most likely temperature of their EC numbers, but the SI does not say so. One more run per stage (about +30 % cost).
  *(Recommended: yes, as a labelled extra, never as a gate value.)*
- **Q3. Start from the fixed-charge twin's minimization (§3.1)?** The alternative is a minimizer for Drude packages in
  the bridge (a new task). *(Recommended: accept the twin.)*
- **Q4. EC in double precision** if HIP mixed fails its conformance check as the CPU platform does (precedent: SPC/Fw
  water, 2026-11-21)? *(Recommended: yes, for EC only.)*

**Answers recorded by Jo, 2026-12-14** (kept as the record; #77 carries no comment delegating it to Jo, so they did
not count as decided. The decision below agrees on Q1–Q3 and differs on Q4). Q1 yes: rho +-0.007 g/cm3 and D +-20 % for EMC and DMC. Q2 yes: EC at 298.15 K as a labelled extra, never a gate value. Q3 yes: start from the fixed-charge twin's minimization. Q4 yes: EC in double if HIP mixed fails its conformance check; EMC and DMC pass it.

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).** The author adopted Claude's recommendations
of 2026-12-17.

- **Q1: yes.** ρ ±0.007 g/cm³ is OPLS&Pol's own mean absolute error against experiment (main text, Fig. 4c); D ±20 %
  is the approved T6 band (polarizability.md §8, 2026-12-09). The SI prints no uncertainty, so nothing tighter is
  sourced. Same as Jo's answer.
- **Q2: yes, as a labelled extra, never a gate value.** Same as Jo's answer. Implemented 2026-12-19 (no run
  exists, so `studies/README.md` rule 2 allows it): `ec_200 = [20, 25]` in this study. Stage 2 starts each temperature
  from its own stage-1 volume, so there the 25 °C run is a system of its own, `ec_200_T25C`. §7 lists both runs; about
  +30 % cost.
- **Q3: yes, start from the fixed-charge twin's minimization** (§3.1; same as Jo's answer). A Drude minimizer would be
  a new bridge task, and 10 ns of NPT relax what the twin leaves.
- **Q4: double for all three liquids, not only EC** (differs from Jo's answer). Reasons: (1) ADR 0012 §1 puts
  validation runs in double, and C0 is the reproduction gate; (2) mixed is not admitted for Drude packages yet (ADR 0012
  §3 needs a statistical comparison with double, which exists only for the plain model), so a gate in mixed would test
  something production may never use; (3) EMC and DMC pass the CPU platform's check with little margin (DMC 5.5·10⁻⁷,
  §8), and HIP mixed has not been tried on them; (4) the cost is small. Estimate, to be replaced by the first run:
  scaling the R0 box's 7.7–8.0 ns/day (10 744 particles) linearly to 3200–4400 particles gives about 20–27 ns/day, so
  arm L (2 × 20 ns) takes about 2 GPU days and C0 with the EC extra (about 170 ns) about 6–9; small boxes use the GPU
  less well, so this is a lower bound. If #73 later admits mixed, C0 is not repeated.
- **Tag:** `gpu-hip-double-pol` (§7, corrected). Arm L can be submitted now; stage 1 waits for the
  restart of the GPU worker (§6).

## 10. Arm L (2026-12-23, job `j20261221-093522-eb2b`; added 2026-12-29): not decided, the chain is held

- **DMC did not start.** The start check found an energy deviation of 1.5·10⁻⁶ (−0.209 kJ/mol) against the limit 10⁻⁶, in HIP double;
  forces 8.9·10⁻⁸. The cause is OpenMM's 32-bit storage of charge products, not the model
  (`../2026-12-17_pol-precision-terms/README.md` §9).
- **EMC finished, 20 ns:** D = 9.86 ± 0.33 · 10⁻¹⁰ m²/s against OPLS&Pol's 9.15, inside ±20 %. **Provisional:** the molecule centres are at
  303.29 ± 0.27 K, 5.1 K above the target, and the internal vibrations at 296.69 ± 0.13 K. The missing thermostat for the molecular
  centres (§3.3 item 3) is the likely cause.
  **2026-12-31:** the time step and the forces are excluded; a grouped thermostat is proposed
  ([drude-thermostat.md](../../docs/design/drude-thermostat.md)). Son et al. 2019 also find that flexible C–H bonds (§3.3 item 1) make this error worse.
- **Held:** stages 1 and 2 do not start before the thermostat is tested
  ([delegated-2026-12-29.md](../../docs/decisions/delegated-2026-12-29.md) D1, D2).
