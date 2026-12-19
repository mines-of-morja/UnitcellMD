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

**Analysis: done** (2026-12-18, CPU job `j20261217-210135-f4ae`). `analyze.py` in this folder calls V-2's `run_metrics`
and `per_size` unchanged, then applies the criterion above (tests: `test_analyze.py`). The output, kept locally and not
in git, is `result-issue83.json`. It records script commit `6d64f34` (clean), the SHA-256 of V-2's `analyze.py`, and
ucmd-analysis `99cc761`.

    ucmd-analysis/.venv/bin/python studies/2026-12-08_m1-box-replicate/analyze.py \
        studies/2026-12-08_m1-box-replicate/result-issue83.json --study studies/2026-12-08_m1-box-replicate

D in 10⁻¹¹ m²/s; mean ± SE (SD/√3) over three runs; first 0.5 ns skipped; fit over lags 0.5–2.5 ns. The V-2 1x values
are from `docs/research/finite-size/v2.json`. z = difference / √(SE_new² + SE_V2²). Criterion: |z| ≤ 2.

| species | replicate (3 runs) | V-2 1x (3 runs) | difference | z | criterion |
|---|---|---|---|---|---|
| Li⁺ | 4.88 ± 0.36 | 4.54 ± 0.13 | +0.34 (+7.4 %) | +0.89 | agrees |
| PF₆⁻ | 8.39 ± 0.46 | 8.52 ± 0.09 | −0.13 (−1.5 %) | −0.27 | agrees |
| EC | 13.47 ± 0.25 | 14.49 ± 0.46 | −1.02 (−7.0 %) | −1.94 | agrees |
| EMC | 9.59 ± 0.13 | 9.05 ± 0.16 | +0.54 (+6.0 %) | +2.69 | **disagrees** |

Per run, replicate (s1, s2, s3): Li⁺ 5.60, 4.48, 4.57; PF₆⁻ 9.24, 8.29, 7.64; EC 12.97, 13.71, 13.73; EMC 9.67, 9.34,
9.76.

**Verdict: V-2 1x is not reproduced by the README's criterion.** Li⁺, PF₆⁻ and EC agree. EMC differs by +6.0 %, which
is 2.69 combined SEs. Following the plan, this is a finding about run-to-run spread: three 10 ns runs per box give an SE
that understates the seed-to-seed scatter of D, at least for EMC. No run was added or dropped.

Notes (observations; they do not change the verdict):

- **EC is at the limit.** Its z is −1.94, just inside the criterion. The replicate's EC range (12.97–13.73) and V-2's
  (13.73–15.32) touch only at 13.73. EMC's ranges do not overlap at all: 9.34–9.76 against 8.77–9.32. The two solvents
  move in opposite directions, EC down and EMC up.
- **The spread within the replicate inflates SE_new.**
  - s1's Li⁺ (5.60, against 4.48 and 4.57) makes the replicate's Li⁺ SE 2.9 times V-2's. PF₆⁻'s SE (7.64–9.24) is 5
    times V-2's. These large SEs are what make Li⁺ and PF₆⁻ agree.
  - s1 is also the run whose first half is fastest for all four species: drift −16, −13, −8 and −5 %. The other runs'
    drifts range from +2 to +23 %, wider than V-2's −13 to +14 %.
  - The check window (1–4 ns) gives similar values per run (s1 Li⁺ 5.40).
- **What this says about SEs from n = 3 seeds.** An SD from three runs has two degrees of freedom. Its relative
  uncertainty is about 50 %, and here the same quantity's SE changed by factors of 2–5 between two sets of three runs.
  For EMC, a Welch t with these SEs has about 4 degrees of freedom, and the two-sided 95 % point there is about 2.8, not
  2. A 2-SE criterion on n = 3 per side is therefore stricter than its nominal 95 %. Plans that rest on an SE from three
  seeds should expect this. Examples are #72 Q7: 3 × 30 ns NVT per point, and the anchor extended to SE(σ) ≤ 7.5 %.
  Longer runs shrink the scatter between runs and so the SE, but the SE's own relative uncertainty is set by n. This is
  an observation, not a decision on run lengths or on the criterion.
