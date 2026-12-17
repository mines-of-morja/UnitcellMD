# 2026-12-08 — Replicate of the V-2 1x box (1 M EC:EMC 3:7, fixed charges, 20 °C)

- **Question:** do the species' self-diffusion coefficients of V-2's 1x box reproduce with new velocity seeds?
- **Why now:** the author asked for a new run on the 1 M EC:EMC 3:7 box; this is the cheapest run that answers a
  question the repo still has open (V-2's per-run drift column ranges −13 to +14 %; see V-2 README).
  It is a replicate, not a new model.
- **Model (stated, not changed):** OPLS-AA with the M1 EC model (T2), LiPF₆ at 1 M, fixed charges. **No polarization:**
  the engine and the OpenMM bridge have no Drude particles or induced dipoles. Explicit polarization (route R1,
  AI-2) needs a spec extension that is not yet written, and it needs an ADR and the author's approval.
- **Packages:** the start packages of V-2 1x (`packages/*.ucsys`, copied unchanged from
  `2026-11-28_box-size-1M-nvt1x`: the NPT-mean-volume packings of the scan's baselines, 7036 atoms).
- **Protocol:** identical to V-2 1x: NVT at 293.15 K, 1 fs, velocity Verlet, Nosé–Hoover chain τ 0.1 ps, 1.4 nm cutoff,
  PME 10⁻⁵, LJ tail, HIP mixed, 10 ns, frame every 4 ps. Only the seed differs (`[protocol] seed = 20261208`).
- **Runs:** three (one per package). Engine: the queue's `gpu-hip-mixed` worker (MI50 only; the RX 580 is not exposed to
  the container).
- **Analysis (fixed before the run):** `../2026-11-28_box-size-1M/analyze.py`, unchanged; the first 0.5 ns skipped;
  D of Li⁺, PF₆⁻, EC, EMC from the barycentric self-MSD over lags 0.5–2.5 ns.
- **Criterion (fixed before the run):** for each species, the mean over the three new runs agrees with V-2 1x's mean over
  its three runs within 2 combined standard errors. Agreement: V-2 reproduced. Disagreement: reported as a finding about
  run-to-run spread; no run is added or dropped to get a better answer.
- **Cost:** about 2.1 h per run on the MI50 (V-2's 1x runs took 2 h 08 min each), about 6.5 GPU-h in total, one run at a
  time on the single GPU.
- **Not decided here:** whether to run longer (the V-2 drifts suggest it may be needed), or the polarization question.

## Result

**Runs: done.** Queue job `j20261208-114657-183d` finished on 2026-12-13 (state `done`). All three runs exit 0 and reach
10 000 ps. Seeds 20525003, 20350389 and 20904400; engine `ucmd 0.0.0 (2ea7e826ccf5)`. Each trajectory has 2501 frames,
one every 4 ps, all finite. The thermo files and checkpoints read in full (the run data is on ext4 under `~/ucmd-runs`,
so the ntfs read errors do not apply). The packages and run data are local (ignored by git).

**Analysis: queued, not yet run** (2026-12-17). CPU job `j20261217-210135-f4ae` runs `analyze.py` in this folder. That
script only calls V-2's `run_metrics` and `per_size` unchanged, then applies the criterion above. Tests:
`test_analyze.py`.

    ucmd-analysis/.venv/bin/python studies/2026-12-08_m1-box-replicate/analyze.py \
        studies/2026-12-08_m1-box-replicate/result-issue83.json --study studies/2026-12-08_m1-box-replicate

Still to write here: D of Li⁺, PF₆⁻, EC and EMC (mean ± SE over the three runs), V-2 1x's values from
`docs/research/finite-size/v2.json`, the difference in combined SEs, and the verdict.
