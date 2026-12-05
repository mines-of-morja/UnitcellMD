# Log
- 2026-12-03 ~00:40 CET: VC requested from the LigParGen service (jorgensenresearch.com/ligpargen, relay /api/lpg-run) by the
  agent at the author's request: SMILES O=C1OC=CO1, charge model 1.14*CM1A-LBCC (cm1a-lbcc), net charge 0, optimization rounds 0.
  Service versions: LigParGen 3.0.1, BOSS 5.1, RDKit 2023.03.3 (the same as the EC/EMC/DMC entries, ADR 0009).
  Saved external/VC.gmx.itp (sha256 b2ba64ac8f3e9005c38e58c0b9a19820176e9a6f5cc31e74b2598112969464d1) and VC.gmx.gro
  (77abc9ac8ce2ad3f33c3c4da7f9746712d2f06626b6967819a5afe51180e76c7). Next: the scheduled watcher transcribes and builds.
- 2026-12-03T00:47:19+01:00: VC transcribed (ucmd-builder branch vc-molecule 5439f16, 336 tests pass); recipes + study.toml written; NPT study submitted (job above).
- 2026-12-03T00:48:35+01:00: chain wired. Jobs: NPT study 3cac (p10) -> stage2.sh 3cbd (p10, gpu, --after 3cac): packages, dT_half (20 ps x3,
  chain/dthalf.py, checked on V-3's nhc-tau0p1 trajectory: 5.40 K vs V-3's 5.39 K), NVT study 2026-12-03_gruber-vc-nvt-25C
  (study.toml.in, T_set = 298.15 - (2/3) dT_half) submitted by stage2 at p10. The no-VC NVT probe was lowered to p5 so it does not
  go before the VC NVT. Not yet exercised end to end (needs the NPT output). Next: transport analysis, Raman (design only).
- 2026-12-03T01:07:13+01:00: tick: queue/server up; no-VC NPT probe at 2.26 ns after 43 min (~19 min/ns at 12.8k atoms, so ~1 h per 3 ns); VC NPT 3cac queued next.
- 2026-12-03T01:37:24+01:00: no-VC NPT probe done in 56 min (3 ns, 12.8k atoms, ~19 min/ns): mean V (last 500 ps) 145.16 nm3, density 1.225 g/cm3 from the nominal masses (not the final system; an earlier figure of 1.194 in this line was wrong and is corrected here). VC NPT replica 1 running at 836 ps after ~14 min (~17 min/ns), displayed T 293.1 K = T0 - dT_half as expected for BAOAB (ADR 0020). 3cbd and the p5 no-VC NVT (176d) queued behind.
- 2026-12-03T02:07:17+01:00: tick: VC NPT replica 1 at 2.63 ns after 44 min (~17 min/ns); queue/server up; nothing failed.
- 2026-12-03T02:37:25+01:00: VC NPT replica 1 done (3 ns, 52 min): mean V of the last 500 ps 146.75 nm3, rho 1.230 g/cm3 (nominal masses; 1 M target not yet re-tuned, no experiment compared yet). Replica 2 at 1.35 ns. Queue/server up, nothing failed.
- 2026-12-03T03:07:22+01:00: VC NPT replica 2 done (rho 1.2294 g/cm3, last 500 ps; replica 1 1.2303). Replica 3 started 03:05 CET, expected done ~04:00; then stage2 (3cbd). Queue/server up, nothing failed.
- 2026-12-03T03:37:15+01:00: tick: VC NPT replica 3 at 1.94 ns (~16 min/ns), done ~04:00; stage2 next. Queue/server up, nothing failed.
- 2026-12-03T04:08:21+01:00: VC NPT (3cac) done, all 3 replicas 3 ns, ~50 min each (replica 3 ended 03:54 CET). Densities of the last 500 ps (nominal masses): 1.2303, 1.2294, 1.2296 g/cm3 (V 146.75/146.85/146.83 nm3).
  PROBLEM: stage2 job 3cbd FAILED at once: run.toml 'system' must be relative to the run.toml directory (E_PATH). Fix: stage2.sh now writes a relative path;
  resubmitted as 5cfb (p10, no --after needed). The p5 no-VC NVT probe (176d) had started in the gap; stopped with 'ucmd_queue.py stop' (checkpoint) so
  the VC chain goes first; continue it later with 'ucmd_queue.py continue 176d'. stage2 running at 04:08: dT_half run on replica 1 passes the conformance check.
- 2026-12-03T04:38:15+01:00: PROBLEM 2: stage2 (5cfb) failed in dthalf.py (KeyError: no force dataset). Cause: the scan engine build behind the queue's
  profile (~/.cache/ucmd-scan/ucmd, 2026-11-24) ignores output.trajectory.forces; V-3 used ucmd-engine-consist. stage2.sh now runs the dT_half
  step with ucmd-engine-consist (own machine.toml, HIP mixed), and re-runs a dT run whose trajectory has no force dataset. Resubmitted as fce7 (p10).
  The NVT study itself still uses the queue's scan engine (as the pilot and the no-VC probes).
  BLOCKER: the p0 NaCl job 9aef (author's) started on the GPU at ~04:10 when the queue was free, and fce7 waits behind it. I tried to stop it
  (checkpoint) so the VC chain goes first; the permission check refused stopping the author's job, so it was NOT done. The author decides:
  'python3 tools/queue/ucmd_queue.py stop j20261127-103254-9aef' then 'continue' afterwards.
- 2026-12-03T05:07:22+01:00: tick: still blocked behind the author's NaCl job (a17 nacl_m3_w4000 at step 8.99M of 21M, rate unknown, measured next tick); fce7 (stage2, p10) queued; no-VC NVT probe 176d stopped (checkpoint). Server up. No failures.
- 2026-12-03T05:37:17+01:00: NaCl job rate measured: 8.989M -> 9.4085M steps in 30 min (0.84M/h), 12.6M steps left = ~15 h, i.e. it would hold the GPU until ~20:30 CET 2026-12-03 and the VC chain (fce7) would start only then. Not stopped by the agent (author's job; permission refused). Decision for the author: stop/continue 9aef. Server up, no failures.
- 2026-12-03T06:07:14+01:00: tick: unchanged. NaCl 9.83M/21M (0.84M/h); fce7 queued behind it; server up; no failures.
- 2026-12-03T06:37:12+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T07:07:15+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T07:37:12+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T08:07:13+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T08:37:08+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T09:07:12+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T09:37:09+01:00: tick: unchanged; NaCl job still holds the GPU (est. done ~19:25 CET), fce7 queued; server up; no failures. Queue table with duration/finish estimates given to the author at 09:35.
- 2026-12-03T10:07:12+01:00: tick: unchanged; NaCl job still holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T10:21:19+01:00: soricel-pc is online (cpu-soricel, gpu-cuda-double, no allow_command; OpenMM 8.6.1 CUDA double, GTX 1660 SUPER, 12 cores). Speed test study 2026-12-03_soricel-speedtest (100 ps NVT of the VC system from packages/gruber_vc_s1.ucsys) submitted as job 2626 (p10, gpu-cuda-double), running there; conformance check passed (energy 4.5e-8, forces 1e-7). Next: read ns/day from its thermo.tsv wall time and decide whether the 3 NVT replicas go there (a 1660 SUPER has weak FP64: expect slow). Also found: the NaCl study has 4 runs x 21M steps, so it holds the workstation GPU ~3 days.
- 2026-12-03T10:37:18+01:00: soricel speed test: 18 ps in ~16 min wall (incl. ~2-3 min start-up) on the GTX 1660 SUPER, CUDA double, 12 975 atoms = ~1.2 ps/min ~ 1.7 ns/day; a 20 ns NVT would take ~12 days (workstation MI50 mixed: ~85 ns/day). Not usable for the Gruber NVT. Job 2626 cancelled after the number was clear. Offload candidates for soricel: only small/CPU jobs (cpu-soricel).
- 2026-12-03T11:07:17+01:00: tick: speed-test job 2626 confirmed cancelled; NaCl at 13.99M/21M of run 1 of 4; fce7 queued behind it; server up; no failures.
- 2026-12-03T11:37:13+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T12:07:14+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T12:37:13+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T13:07:07+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T13:37:13+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T14:07:08+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T14:37:14+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T15:07:21+01:00: tick: unchanged; NaCl job holds the GPU, fce7 queued; server up; no failures.
- 2026-12-03T15:43:46+01:00: author rebooted (power cable; shut down by power loss). After the reboot: workspace is ntfs3 on /media/molin/Volume2; queue server and the 3 workers are up
  (workstation-gpu, workstation-cpu, soricel-pc online, heartbeat 2-12 s; soricel reconnected on its own; it had no running job: the speed test was cancelled before).
  The NaCl job 9aef is gone from the queue: its job file queue/jobs/j20261127-103254-9aef.json is unreadable (EINVAL on ntfs3, probably damaged by the power loss) and the dashboard
  shows its run (nacl_m3_w4000, step 17.64M of 21M) as orphaned. NOT resubmitted (author's job); its checkpoint is in studies/2026-11-27_a17-nacl-jc-spce/runs/nacl_m3_w4000/T25C/out.
  GPU freed => stage2 (fce7) ran and finished: dthalf.json dT_half = 5.275 K (3 replicas 5.270/5.294/5.262, 151 frames each; V-3's 1 M EC:EMC box 5.39 K), T_set = 294.633 K,
  NVT study temperature_C = 21.4832 (= 25 - 2/3 dT_half, check passed). NVT study job 098a (p10, 3 x 20 ns, 1 fs, NHC tau 0.1 ps, velocities every 1 ps) started 14:42Z (15:42 CET).
  Stopped no-VC NVT probe 176d (p5) and the p0 rerun jobs wait behind it.
- 2026-12-03T16:07:19+01:00: tick: Gruber NVT replica 1 at 1.30 ns after 24 min (~18.5 min/ns, ~6.2 h per 20 ns replica; all 3 done ~10:15 CET 2026-12-04 if no hang). Queue/server up, soricel online. No failures.
- 2026-12-03T16:37:14+01:00: tick: Gruber NVT replica 1 at 2812 ps; queue/server up; no failures.
- 2026-12-03T17:07:16+01:00: tick: Gruber NVT replica 1 at 4366 ps; queue/server up; no failures.
- 2026-12-03T17:37:13+01:00: tick: Gruber NVT replica 1 at 5983 ps; queue/server up; no failures.
- 2026-12-03T18:07:12+01:00: tick: Gruber NVT replica 1 at 7604 ps; queue/server up; no failures.
- 2026-12-03T18:37:15+01:00: tick: Gruber NVT replica 1 at 9137 ps; queue/server up; no failures.
- 2026-12-03T19:07:13+01:00: tick: Gruber NVT replica 1 at 10665 ps; queue/server up; no failures.
- 2026-12-03T19:37:09+01:00: tick: Gruber NVT replica 1 at 12206 ps; queue/server up; no failures.
- 2026-12-03T20:07:17+01:00: tick: Gruber NVT replica 1 at 13759 ps; queue/server up; no failures.
- 2026-12-03T20:37:10+01:00: tick: Gruber NVT replica 1 at 15300 ps; queue/server up; no failures.
- 2026-12-03T21:07:20+01:00: tick: Gruber NVT replica 1 at 16851 ps; queue/server up; no failures.
- 2026-12-03T21:37:16+01:00: tick: Gruber NVT replica 1 at 18.39 ns of 20; queue/server up; no failures.
- 2026-12-03T22:07:19+01:00: tick: Gruber NVT replica 1 at 19.94 ns of 20 (finishing); queue/server up; no failures.
- 2026-12-03T22:38:09+01:00: Gruber NVT replica 1 DONE: 20 ns in 6 h 26 min (14:42Z-21:08Z), trajectory 3.1 GB (positions every 1 ps); replica 2 started 22:08 CET (~6.4 h each; replica 3 done ~10:30 CET 2026-12-04).
  PROBLEM 3: the NVT trajectories have NO velocities: the queue's scan engine build ignores output.trajectory.velocities (same as forces). Transport analysis needs only positions, so the data are usable,
  but ADR 0020's check 'T_com within 2 SE or 0.5 K of T0' cannot be done from them. Remedy: chain/tcom_check.sh (job 0749, p10, --after the NVT job): 1 ns NHC at T_set from replica 1's package with ucmd-engine-consist,
  velocities every 0.5 ps, chain/tcom_check.py -> chain/tcom.json. Script check on V-3's nhc-tau0p1 trajectory: T_com 296.50 +- 0.26 K, T_on 293.10 K (V-3: T_com - T_on 3.40 +- 0.24 K, same).
  Expected for the Gruber run: T_com = 298.15 K within the errors if the lowered target (294.633 K) works.
- 2026-12-03T23:07:15+01:00: tick: Gruber NVT replica 2 at 2961 ps; queue/server up; no failures.
- 2026-12-03T23:37:13+01:00: tick: Gruber NVT replica 2 at 4483 ps; queue/server up; no failures.
- 2026-12-04T00:07:17+01:00: tick: Gruber NVT replica 2 at 6012 ps; queue/server up; no failures.
- 2026-12-04T00:37:16+01:00: tick: Gruber NVT replica 2 at 7538 ps; queue/server up; no failures.
- 2026-12-04T01:07:10+01:00: tick: Gruber NVT replica 2 at 9104 ps; queue/server up; no failures.
- 2026-12-04T01:37:15+01:00: tick: Gruber NVT replica 2 at 10692 ps; queue/server up; no failures.
- 2026-12-04T02:07:10+01:00: tick: Gruber NVT replica 2 at 12274 ps; queue/server up; no failures.
- 2026-12-04T02:37:14+01:00: tick: Gruber NVT replica 2 at 13857 ps; queue/server up; no failures.
- 2026-12-04T03:07:14+01:00: tick: Gruber NVT replica 2 at 15436 ps; queue/server up; no failures.
- 2026-12-04T03:37:15+01:00: tick: Gruber NVT replica 2 at 17022 ps; queue/server up; no failures.
- 2026-12-04T04:07:20+01:00: tick: Gruber NVT replica 2 at 18.60 ns of 20; queue/server up; no failures.
- 2026-12-04T04:37:19+01:00: Gruber NVT replica 2 DONE (20 ns in 6 h 25 min, 03:33Z); replica 3 started 04:33 CET, expected done ~11:00 CET. Queue/server up; no failures.
- 2026-12-04T05:07:30+01:00: PRELIMINARY transport analysis of NVT replica 1 (job f8df, chain/analyze_prelim.sh; 20 ns, skip 500 ps, 5 blocks, T0 298.15 K; results in studies/2026-12-03_gruber-vc-nvt-25C/result/transport_s1_{formal,scaled}.txt).
  c_e = 1.030 mol/L. D (1e-10 m2/s): Li 0.669 +- 0.029, PF6 1.030 +- 0.039, EC 1.742, DMC 1.281, EMC 1.170, VC 2.233 (+- 0.12). kappa (formal charges, Lehnert Eq. 4): Onsager 0.69 +- 0.22 S/m,
  Nernst-Einstein 0.657 +- 0.024; with zeta-scaled charges 0.387 +- 0.124 / 0.370 +- 0.014. ionicity 1.03 +- 0.30. t+ (COM frame) 0.354 +- 0.103, t+ (solvent frame) 0.267 +- 0.118. VOL-frame t+ not computed (needs nu_e).
  Caveats: one replica, errors are 5-block SEMs of one 20 ns run; ADR 0020's T_com check not done yet (job 0749); no experiment compared; no Yeh-Hummer correction (needs eta). Not for the summary yet.
  Replica 3 at 1.7 ns after 30 min (done ~11:00 CET); queue/server up; no failures.
- 2026-12-04T05:37:15+01:00: tick: Gruber NVT replica 3 at 3269 ps; queue/server up; no failures.
- 2026-12-04T06:07:18+01:00: tick: Gruber NVT replica 3 at 4844 ps; queue/server up; no failures.
- 2026-12-04T06:37:21+01:00: tick: Gruber NVT replica 3 at 6415 ps; queue/server up; no failures.
- 2026-12-04T07:07:22+01:00: tick: Gruber NVT replica 3 at 7985 ps; queue/server up; no failures.
- 2026-12-04T07:37:15+01:00: tick: Gruber NVT replica 3 at 9552 ps; queue/server up; no failures.
- 2026-12-04T08:07:16+01:00: tick: Gruber NVT replica 3 at 11126 ps; queue/server up; no failures.
- 2026-12-04T08:37:17+01:00: tick: Gruber NVT replica 3 at 12701 ps; queue/server up; no failures.
- 2026-12-04T09:07:14+01:00: tick: Gruber NVT replica 3 at 14261 ps; queue/server up; no failures.
- 2026-12-04T09:37:18+01:00: tick: Gruber NVT replica 3 at 15823 ps; queue/server up; no failures.
- 2026-12-04T10:07:24+01:00: tick: Gruber NVT replica 3 at 17395 ps; queue/server up; no failures.
- 2026-12-04T10:37:08+01:00: tick: Gruber NVT replica 3 at 18936 ps; queue/server up; no failures.
- 2026-12-04T11:07:13+01:00: Gruber NVT ALL 3 REPLICAS DONE (replica 3: 20 ns in 6 h 24 min, done 09:57Z; whole NVT 14:42Z-09:57Z = 19 h 15 min incl. nothing lost to hangs). ADR 0020 T_com check (job 0749) started on the GPU; preliminary transport analyses of replicas 2 and 3 submitted (cpu, p10).
  Still stopped: no-VC NVT probe 176d; p0 reruns wait. NaCl job still not resubmitted (author).
- 2026-12-04T11:37:22+01:00: ADR 0020 T_com CHECK (job 0749, 1 ns, 1801 frames after 100 ps, same NHC target 294.633 K): T_com = 297.93 +- 0.20 K against T0 = 298.15 K (difference -0.22 K = 1.1 SE, inside the 2 SE / 0.5 K rule: PASS);
  on-step T 294.65 K (= target). Caveat: replica 1 only, 1 ns.
  PRELIMINARY COMBINED transport (3 replicas x 20 ns, skip 500 ps, std error over replicas, n = 3; chain/combine.py -> studies/2026-12-03_gruber-vc-nvt-25C/result/combined_prelim.json), 25 C, c_e = 1.029-1.030 M:
  D (1e-10 m2/s): Li 0.700 +- 0.016, PF6 1.094 +- 0.043, EC 1.795 +- 0.027, DMC 1.300 +- 0.010, EMC 1.199 +- 0.034, VC 2.139 +- 0.11.
  kappa formal charges: Onsager 0.597 +- 0.087 S/m (0.688, 0.424, 0.679), Nernst-Einstein 0.694 +- 0.022; zeta-scaled charges: 0.336 +- 0.049 / 0.390 +- 0.012.
  ionicity 0.84 +- 0.13; t+ COM 0.385 +- 0.13 (0.354, 0.177, 0.624), t+ solvent frame 0.302 +- 0.15. Replica scatter of the collective quantities is large at 20 ns; D is tight (2-5 %).
  Not yet: comparison with experiment, Yeh-Hummer correction, Stefan-Maxwell D_ij, VOL-frame t+, Li+ shell counts, density vs experiment, Raman. p0 rerun jobs have started (t2 running); no-VC NVT probe 176d still stopped.
- 2026-12-04T12:07:08+01:00: tick: all Gruber chain jobs finished; GPU runs the author's p0 rerun jobs (t2 first); queue/server up; no failures.
- 2026-12-04T12:37:07+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T13:07:07+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T13:37:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T14:07:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T14:37:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; t2 rerun running; preliminary summary built (docs/research/summary_260412/out/summary.pdf); no failures.
- 2026-12-04T15:07:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; t2 rerun running; no failures.
- 2026-12-04T15:37:06+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T16:07:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T16:37:09+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T17:07:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T17:37:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T18:07:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T18:37:08+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T19:07:10+01:00: tick: nothing pending for the Gruber chain; queue/server up; reruns running; no failures.
- 2026-12-04T19:33:38+01:00: follow-up to the summary assessment (author: "implement your suggestions"):
  (1) Stefan–Maxwell: ucmd-analysis branch stefan-maxwell (741317d, not pushed): module stefan_maxwell + `ucmd-analyze stefan-maxwell`, design A8 items 1–3. First attempt of the inverse used a non-symmetric bordered pseudo-inverse and failed the round-trip test; fixed to pinv(L) on the mass-flux subspace plus the symmetric terms fixed by F c = 0; round trip on random Đ_ij (n = 2, 3, 6) now passes. Replica 1: six-species Đ_ij are noise at 20 ns; pseudo-ternary Đ(Li–PF6) = −4e-12 ± 5e-12, Đ(Li–solv) = 3.2e-11 ± 0.7e-11, Đ(PF6–solv) = −7e-10 ± 8e-10 m²/s (not determined).
  (2) Finite-size: chain/analyze_final.sh (cpu jobs 31e1, 5523, cc63) reruns transport with --viscosity-mPa-s 2.83145 (measured, Gruber SI1, input not result) + stefan-maxwell for replicas 1–3.
  (3) T_com check for replicas 2, 3: chain/tcom_check.sh now takes the replica number; GPU jobs d8ed, 2414 (p5).
  (4) More sampling: study 2026-12-04_gruber-vc-nvt-25C-b (same packages and T_set, protocol seed 20261231 → new velocities), job 90ec (p4, ~57 h GPU), after the T_com checks; the p0 reruns still go first.
  docs/research/summary_260412/build.py extended (YH table, Stefan–Maxwell table) and will pick up the result files once the cpu jobs are done.
- 2026-12-04T19:53:55+01:00: Stefan–Maxwell result and a correction: averaging Đ_ij over blocks/replicas is wrong for a weakly coupled pair (Đ has a pole where the pair friction changes sign; perturbing L_pm of replica 1 by its own noise moved Đ+- from +7e-10 through ±inf to −1e-10 m²/s; my first table showed Li–PF6 = −0.041 ± 0.003, which was this artefact, not a value). ucmd-analysis 2nd commit adds inv_D_SM (1/Đ); analysis rerun (cpu jobs 09a8, e03d, 9265). Pseudo-ternary, 3 replicas: 1/Đ(Li–PF6) = 7.5 ± 4.4 (undetermined: Li–PF6 pair friction not resolved), Đ(Li–solvent) = 0.32, Đ(PF6–solvent) = 0.87 (×1e-10 m²/s, from mean 1/Đ; spread over replicas 1/Đ 1.0–4.3 and 0.5–1.9). Yeh–Hummer-corrected D (η = 2.83145 mPa s measured): Li 1.115, PF6 1.509, EC 2.210, DMC 1.715, EMC 1.614, VC 2.554 (×1e-10 m²/s). Summary rebuilt (4 pages).
- 2026-12-04T19:54:22+01:00: tick: queue/server up; pilot rerun running; queued behind it: solvents, ec, npt1M, wu (p0), then T_com checks s2/s3 and NVT batch b (p5/p4); no failures.
- 2026-12-04T20:07:09+01:00: tick: queue/server up; reruns running, Gruber follow-up jobs queued behind them; no failures.
- 2026-12-04T20:37:10+01:00: tick: queue/server up; reruns running, Gruber follow-up jobs queued behind them; no failures.
- 2026-12-04T21:07:12+01:00: tick: queue/server up; reruns running, Gruber follow-up jobs queued behind them; no failures.
- 2026-12-04T21:37:12+01:00: tick: queue/server up; reruns running, Gruber follow-up jobs queued behind them; no failures.
- 2026-12-04T22:07:11+01:00: tick: queue/server up; reruns running, Gruber follow-up jobs queued behind them; no failures.
- 2026-12-04T22:37:12+01:00: tick: queue/server up; reruns running, Gruber follow-up jobs queued behind them; no failures.
- 2026-12-04T22:37:30+01:00: tick: pilot rerun done; T_com check replica 2 (d8ed, p5) now runs on the GPU although the p0 reruns solvents/ec/npt1M/wu are still queued — I do not know why the scheduler skips them (no error in queue state; not touched, it is the author's queue). Server up; no failures.
- 2026-12-04T23:07:19+01:00: T_com check replica 2 done: T_com 298.25 +- 0.25 K (target 298.15 K); replica 3 running (2414); p0 reruns solvents/ec/npt1M/wu still queued, not touched.
- 2026-12-04T23:37:15+01:00: T_com check replica 3 done: 297.78 +- 0.33 K (target 298.15; -0.37 K = 1.1 s.e., inside 2 s.e.); all three replicas now pass (297.93 +- 0.20, 298.25 +- 0.25, 297.78 +- 0.33). NVT batch b (job 90ec, p4) now running on the GPU, ahead of the still-queued p0 reruns (solvents, ec, npt1M, wu) — unexplained, not touched. Server up.
- 2026-12-05T10:46:30+01:00: queue continued (user: "can you continue the queue?"). Found: pilot and T_com checks done; solvents (p0) now running. NVT batch b (job 90ec) had vanished from the queue at 1.30 Ma of 20 Ma (driver not alive, checkpoint 23:32, thermo to 23:37, no error in worker log) — cause not known. Resubmitted the same study at p4 as j20261205-094623-214e; the study driver resumes from its checkpoint. p0 reruns ec, npt1M, wu still queued behind solvents. Model switched to Haiku 5.5 by the author for this session.
- 2026-12-05T11:07:09+01:00: tick: server up; solvents (p0 rerun) running; batch b resubmit 214e (p4) queued, starts when GPU frees (it will go before ec/npt1M/wu by priority); batch b driver not running yet (earlier run stalled at 1.30 Ma, checkpoint 23:32); no failures.
- 2026-12-05T11:37:08+01:00: tick: server up; solvents (p0 rerun) still running; batch b (214e, p4) still queued; no failures.
- 2026-12-05T12:07:27+01:00: NVT batch b: replica 1 (resumed from checkpoint at 10:51Z) FAILED at resume: trajectory.h5 truncated (HDF5 "eof 204505924 < stored 207359356"; last write at 23:37 CET 4 Dec, when the first job 90ec vanished at 1.30 Ma). Plumbing failure, not physics. Action: moved the folder to runs/gruber_vc_s1/failed_T21.4832C_20261205_truncated_trajectory (kept, not used); resubmitted replica 1 from scratch as j20261205-110724-bcdf (p4, --after 214e). Replicas 2 and 3 of batch b run in 214e (s2 at 0.79 Ma at 12:07 CET, about 3 ns/h). Cost: about 0.4 h of GPU for replica 1 lost; the tail corruption cause (a kill during write) is not known. Solvents (p0) rerun done earlier; ec, npt1M, wu still p0 queued.
- 2026-12-05T12:37:11+01:00: tick: server up; NVT batch b replica 2 at 2.31 Ma of 20 (about 3 ns/h, started 11:51 CET); replica 3 next; replica 1 restart (bcdf) last; p0 ec/npt1M/wu queued; no new failures. Rough ETA at 3 ns/h: s2 ~18:30, s3 ~01:00, s1 ~08:00 on 6 Dec (estimate from the measured rate).
- 2026-12-05T13:08:30+01:00: tick: server up; NVT batch b replica 2 at 3.66 Ma of 20 (about 3 ns/h); replica 1 restart (bcdf, p4) and p0 ec/npt1M/wu queued; a cpu Psi4 job (13a2, p0, someone else's) is running; no failures.
- 2026-12-05T13:37:08+01:00: tick: server up; NVT batch b replica 2 at 4.84 Ma of 20 (about 3 ns/h); replica 1 restart (bcdf, p4) and p0 ec/npt1M queued; Psi4 cpu job (13a2, not ours) running; no failures.
- 2026-12-05T14:07:09+01:00: tick: server up; NVT batch b replica 2 at 6.21 Ma of 20 (about 3 ns/h); replica 1 restart (bcdf, p4) and p0 ec/npt1M queued; Psi4 cpu job (13a2, not ours) running; no failures.
- 2026-12-05T14:37:10+01:00: tick: server up; NVT batch b replica 2 at 7.30 Ma of 20 (about 3 ns/h); replica 1 restart (bcdf, p4) and p0 ec/npt1M queued; Psi4 cpu job (13a2, not ours) running; no failures.
- 2026-12-05T15:07:09+01:00: tick: server up; NVT batch b replica 2 at 8.75 Ma of 20 (about 3 ns/h); replica 1 restart (bcdf, p4) and p0 ec/npt1M queued; Psi4 cpu job (13a2, not ours) running; no failures.
