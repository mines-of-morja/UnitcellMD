# 2026-12-12 — pol-chain smoke: a polarizable run through the whole production chain

- **Question:** does a polarizable (Drude, spec 0.2.0) run go through the chain that every earlier study used?
  Builder package → `tools/study` → queue GPU worker → `ucmd run` (Rust engine, reference single point in the extended
  order) → OpenMM bridge in the HIP container → spec outputs → restart from the checkpoint → ucmd-analysis.
  **Plumbing only.** 20 ps answer no physical question; no number of this study is a result.
- **Why now:** the Drude engine pieces are merged (ucmd-engine #4 Rust forces, #5 bridge backend; ucmd-builder #5
  source `opls-pol`). The C0 and C1 campaigns of `docs/design/polarizability.md` §6 need this chain.
- **Model:** R0, OPLS&Pol as published (builder source `opls-pol`, Wang & Wu 2026), recipe `r0_1x.toml`:
  the 7036-atom 1 M LiPF₆ EC:EMC 3:7 box of trial T2 / M1 (47 LiPF₆, 168 EC, 332 EMC; Lehnert 2025 SI Table S1),
  3708 Drude particles. K_LJ(PF₆⁻–PF₆⁻) = 1.0 is the author's choice of 2026-12-11 (polarizability.md §8), given in
  the recipe as `unlisted_k_lj` with that reason.
- **Packages** (`make_packages.sh`, data in `packages/`, not in git; made on 2026-12-12 by the former `make_packages.py`, which `ucmd-build positions` replaced on 2026-12-17 with byte-identical output, #74):
  - `r0_m1start`: the R0 package with the positions and cell of `m1_1x_s1` (the NPT-mean-volume packing of V-2 1x,
    `2026-12-08_m1-box-replicate/packages/`, cell 4.2815 nm). **Why:** `ucmd minimize` refuses Drude packages, and
    Drude NPT does not exist yet (POL-D3p). The atoms are matched by element and bond graph (PF₆⁻'s atom order differs
    between the sources); the largest bond deviation from R0's r₀ is 0.014 nm. The same route made the provisional
    package of the POL-D3 GPU timing (ucmd-engine `validation/pol-d3-drude`).
  - `r0_packed`: the R0 box as the builder wrote it (Packmol, closest intermolecular pair 0.220 nm, not minimized).
    It shows whether a polarizable run survives a start without minimization.
  - The Drude particles start relaxed (run-config.md §2; the bridge relaxes them at fixed atoms).
- **Protocol** (`study.toml`): NVT at 293.15 K, 20 ps, 1 fs, velocity Verlet, no constraints; atoms on a Nosé–Hoover
  chain (τ 0.2 ps, length 3), Drude particles at 1 K (τ 0.05 ps): OPLS&Pol's thermostat values (SI Note 11). Nonbonded
  settings of the M1 control (1.4 nm, PME 10⁻⁵, LJ tail). Thermo every 0.1 ps, a frame every 0.5 ps, a checkpoint
  every 2 ps.
- **Engine:** the queue tag `gpu-hip-mixed-pol` (new, 2026-12-12): `ucmd` and the bridge of ucmd-engine `main` with #5
  (`b3ad7b4`), HIP mixed on the MI50, machine profile `machine-gpu-mixed-pol.toml`. The old tag `gpu-hip-mixed` keeps
  the engine of the running studies.
- **Precision (amended 2026-12-12 00:19, after the first attempt, before any step):** the first job (`6d27`, HIP mixed)
  stopped at the conformance check: energy 406265.0258 against the Rust engine's 406265.8033 kJ/mol, relative
  1.9·10⁻⁶ > 10⁻⁶ (forces 1.7·10⁻⁵, within 2·10⁻⁴). The POL-D3 report (§6) expected this: core and Drude charges up to
  2.7 e nearly cancel. The tolerance is not loosened. As for SPC/Fw water (2026-11-21), the runs use HIP **double**
  precision: tag `gpu-hip-double-pol`, profile `machine-gpu-double-pol.toml`, same engine and bridge.
- **Restart check:** the `r0_m1start` job is stopped (`ucmd_queue.py stop`) after its first checkpoint and continued;
  the driver continues it with `ucmd run --restart`.
- **Analysis (fixed before the run):** `ucmd-analyze transport` on the trajectory (MSD and conductivity), to show that
  the analysis reads a Drude run's output. Its numbers are not interpreted.
- **Pass criteria (plumbing, fixed before the run):**
  1. the run log shows the conformance line of bridge against the Rust engine (energy and forces, extended order) and
     the check passes at the bridge's own tolerances (ADR 0010 energy 10⁻⁶; forces 2·10⁻⁴ in mixed precision);
  2. `thermo.tsv` has the columns `drude_temperature_K` and `drude_max_distance_nm`, finite in every row;
  3. the trajectory holds the 7036 cores only (no Drude particles) in canonical order, and passes
     `ucmd-spec validate-trajectory`;
  4. after the stop and continue, the thermo table runs on from the checkpoint's step without a gap or a repeated
     row, and the log shows that the Drude state came from the checkpoint (no second relaxation);
  5. `ucmd-analyze transport` runs on the output without an error.
  - `r0_packed` is informative: if it fails, that is a finding about starts without minimization, not a failure of
    the chain.
- **Cost:** about 2 × 3 min of GPU (POL-D3 timing: 33 ns/day for this box on the MI50).

## Result (2026-12-12)

Jobs `977e` (`r0_m1start`, stopped at step 3820 and continued) and `411a` (`r0_packed`), tag `gpu-hip-double-pol`, engine
and bridge `b3ad7b4`, OpenMM 8.5 HIP double on the MI50, 7.7–8.0 ns/day (POL-D3 timing, mixed: 33 ns/day). The first job
`6d27` (mixed) stopped at the conformance check; see "Precision". **All five criteria pass.**

| criterion | `r0_m1start` | `r0_packed` |
|---|---|---|
| 1. conformance, bridge against Rust engine (energy, forces; relative) | 1.9·10⁻⁷, 9.7·10⁻⁸ (also at the restart) | 1.5·10⁻⁷, 1.2·10⁻⁷ |
| 2. `drude_temperature_K`, `drude_max_distance_nm` in 201 rows, all finite | yes | yes |
| ⟨T_D⟩ over 10–20 ps, largest in the run | 1.06 K, 1.15 K | 1.07 K, 1.54 K |
| ⟨d_max⟩ over 10–20 ps, largest in the run | 0.0093 nm, 0.0114 nm | 0.0123 nm, 0.0190 nm |
| 3. trajectory: 41 frames × 7036 atoms (cores only), `ucmd-spec validate-trajectory` | OK | OK |
| 4. restart: thermo steps 0–20000 every 100, no gap, no repeated row; T_D runs on (1.037 K at step 3800, 1.070 K at 3900; a fresh start has 0 K in its first row) | yes | – |
| 5. `ucmd-analyze transport --skip-ps 5 --blocks 3` exits 0 | yes | yes |

- **Bookkeeping, no physics:** ⟨T⟩ 293.3 and 293.2 K; the conserved energy drifts by 7.2 and 6.3 kJ/mol/ps over 10–20 ps.
  ucmd-analysis gives D and κ (ucmd-analysis `99cc761`; output in `analysis/`, not in git), and 15 ps of data make
  them meaningless.
- **`r0_packed` survives** a start from the Packmol box without minimization. Its largest core–Drude distance (0.019 nm)
  is 1.7× that of the M1 start, and T_D reaches 1.54 K in the first rows.
- **Found:** the run log does not name the Drude relaxation's convergence criterion or the largest core–Drude
  distance it leaves (run-config.md §2 asks for both). The H5MD provenance says "relaxed" also for the continued run,
  which took its Drude state from the checkpoint. These are follow-ups for the bridge (ucmd-engine), not done here.
- The INDEX's Drude table appears only for runs that finish under the new driver (this branch). These two ran under
  the queue's checkout of `tools/study`, which predates it.
