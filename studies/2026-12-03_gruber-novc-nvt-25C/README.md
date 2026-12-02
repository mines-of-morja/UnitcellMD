# NVT probe, no VC (2026-12-03)
Not the final system (VC pending). 10 ns NVT, 25 °C, 1 fs, Nosé–Hoover τ = 0.1 ps (the transport-pilot protocol; the
ADR 0020 lowered target is not applied: no V-3 prediction exists for this system), from the NPT probe
`../2026-12-03_gruber-novc-probe-25C`. `run_after_npt.sh` (a queue command job after the NPT) builds the package and
submits this study. Transport analysis afterwards with `ucmd-analyze transport`.
