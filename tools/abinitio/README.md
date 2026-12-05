# tools/abinitio — the QM-derived force field (route R1)

Validation and research tooling for the ab initio route
([docs/research/ab-initio-direction.md](../../docs/research/ab-initio-direction.md), design
[docs/design/AI-2-qm-derived-force-field.md](../../docs/design/AI-2-qm-derived-force-field.md)). Nothing in the components
imports it. It uses `tools/oracle` (system builder) and the OpenMM images. No model parameter lives here yet.

## `s0_cost.py`: what the pair form and Drude particles cost on the GPU (AI-2 step S0)

Four variants on the same 1 M LiPF₆ EC:EMC box (7036 atoms; cutoff 1.4 nm, PME 1e-5, 1 fs, mixed precision):
- `lj`: the oracle's system, as production;
- `saptff`: the LJ forces replaced by the damped exp-6 form A·exp(−Br) − f₆(Br)·C₆/r⁶;
- `lj+drude`: LJ plus one Drude particle per heavy atom (3661 particles, DrudeLangevinIntegrator);
- `saptff+drude`: both.

**Timing only.** The exp-6 values are the exp-6 equivalent of each atom's own LJ (α = 12, same minimum), and the Drude α
is a placeholder (1 Å³). No number here is a model parameter. Smoke test (CPU platform, 5 steps, 2026-12-05): all four
variants build and stay finite.

```sh
python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed -- bash tools/abinitio/run_gpu.sh \
    tools/abinitio/s0_cost.py studies/2026-11-28_box-size-1M-nvt1x/packages/m1_1x_s1.ucsys \
    --steps 3000 --out tools/abinitio/results/s0_cost_hip.json
```

**Decision rule (AI-2 §6, fixed before the run):**
- The SAPT-FF form is kept if `saptff+drude` costs at most 4× `lj`, which leaves about 14 ns/day, so a 100 ns state point
  takes about a week.
- Otherwise the design falls back to LJ + Drude, if that variant stays at or below 4×.
- If both exceed 4×, the throughput question goes to the author.
