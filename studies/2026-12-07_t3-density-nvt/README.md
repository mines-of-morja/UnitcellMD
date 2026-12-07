# Trial T3, arm (b): the 1 M M1 box at the measured density

- **Label:** trial run (trials rules 1–7). The plan, the test and the decision rule are in
  [T3-density-protocol.md](../../docs/research/trials/T3-density-protocol.md), Amendment 2. They were committed before
  this study's first run.
- **Question:** do D of Li⁺, PF₆⁻, EC and EMC change when the box is held at the measured density (1.1817 g/cm³,
  Landesfeind 2019 fit, 1 M, 20 °C) instead of the model's own (1.1943)?
- **Arm (a)** is [`2026-11-28_box-size-1M-nvt1x`](../2026-11-28_box-size-1M-nvt1x/README.md), V-2's 1x runs.
- **This study** is arm (b): the same three packings, the last frame of each arm (a) run scaled to 1.1817 g/cm³. Then
  arm (a)'s protocol unchanged (10 ns NVT at 1 fs, Nosé–Hoover chain τ 0.1 ps at T₀, 1.4 nm, PME 10⁻⁵, LJ tail).

## Running it (workspace root)

    bash studies/2026-12-07_t3-density-nvt/make_packages.sh       # CPU, seconds
    python3 tools/queue/ucmd_queue.py submit study 2026-12-07_t3-density-nvt --needs gpu-hip-mixed --as <session>
    # when all three runs are done (ucmd-analysis venv)
    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python docs/research/trials/T3/t3_analyze.py \
        docs/research/trials/T3/t3_result.json

## Result (2026-12-07)

All three runs are done: queue job `j20261207-081826-c5a9`, `ucmd` 2ea7e82. Analysis: job `j20261207-124825-f6ac`,
[`t3_result.json`](../../docs/research/trials/T3/t3_result.json).

- **Density and pressure:** 1.1817 g/cm³ in all three runs (L 4.2979 nm). The mean pressure is −227 ± 4 bar, against
  −1 ± 10 bar in arm (a).
- **D against arm (a)**, mean ± SE over three runs, in 10⁻¹¹ m²/s:

| species | arm (b) | change | combined SE |
|---|---|---|---|
| Li⁺ | 5.71 ± 0.26 | +25.6 % | 4.0σ |
| PF₆⁻ | 9.06 ± 0.46 | +6.3 % | 1.1σ |
| EC | 17.87 ± 0.07 | +23.4 % | 7.3σ |
| EMC | 11.31 ± 0.41 | +25.0 % | 5.1σ |

- **Trial verdict:** rule 2. The density error matters for transport and is fixed on the fit side (M2, SC-7).
  Production stays at the model's own density. These numbers are a sensitivity bound.
- The full reading, with what was reported but not used, is in the
  [trial's Result section](../../docs/research/trials/T3-density-protocol.md). The author confirmed it on
  2026-12-07 (#8).
