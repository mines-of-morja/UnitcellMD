# V-2, stage 2: NVT production of the 1x box

Part of the box-size series of the 1 M M1 box. The question, protocol, decisions, cost, analysis and readings are in
[../2026-11-28_box-size-1M/README.md](../2026-11-28_box-size-1M/README.md), committed before the first run.

- **Packages:** the 5 ns NPT ends of the scan's baselines `2026-11-24_parameter-sensitivity-1M/runs/base_s1..3` (made 2026-11-28 with `tools/study/package_from_run.py --average-ps 1000`). Each is scaled to the mean volume of the last 1 ns of its NPT run.
- **Runs:** NVT 10 ns at 1 fs, Nosé–Hoover chain τ 0.1 ps, PME 10⁻⁵, 1.4 nm, LJ tail, HIP mixed (`study.toml`).
  The first 0.5 ns are skipped in the analysis.
- **Analysis:** `../2026-11-28_box-size-1M/analyze.py`, which reads all three NVT studies.
- **Result:** the runs are done and analysed (2026-12-04). The numbers for all three sizes are in [../2026-11-28_box-size-1M/README.md](../2026-11-28_box-size-1M/README.md#result), from `docs/research/finite-size/v2.json`.
