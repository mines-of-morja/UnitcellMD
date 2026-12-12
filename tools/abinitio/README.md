# tools/abinitio — the QM-derived force field (route R1)

Validation and research tooling for the ab initio route
([docs/research/ab-initio-direction.md](../../docs/research/ab-initio-direction.md), design
[docs/design/AI-2-qm-derived-force-field.md](../../docs/design/AI-2-qm-derived-force-field.md)). Nothing in the components
imports it. It uses `tools/oracle` (system builder) and the OpenMM images. No model parameter lives here yet.

## `s0_cost.py`: what the pair form and Drude particles cost on the GPU (AI-2 step S0)

Five variants on the same 1 M LiPF₆ EC:EMC box (7036 atoms; cutoff 1.4 nm, PME 1e-5, 1 fs, mixed precision):
- `lj`: the oracle's system, as in production;
- `lj2`: the LJ kernel split into two half-strength kernels, with the same physics. It measures what one extra custom
  kernel costs.
- `lj+saptff`: plus the pair form of AI-2 §2 (Eq. 19 of Van Vleet, Misquitta, Schmidt 2018: four P·exp terms, C6–C12
  with Tang–Toennies damping) as an extra kernel with all prefactors zero. It costs the full evaluation and exerts no
  force.
- `lj+drude`: one Drude particle per heavy atom (3661 particles; DrudeLangevinIntegrator; placeholder α = 1 Å³).
- `lj+saptff+drude`: both.

`derived` estimates the cost of the real model, in which the SAPT-FF kernel replaces the LJ kernel, as
(t(lj+saptff[+drude]) − [t(lj2) − t(lj)]) / t(lj).

**Timing only:** the dynamics are those of the LJ model, and no number here is a model parameter. A first attempt with
placeholder P·exp values collapsed Li⁺ onto a carbonyl O on the CPU (NaN). That is the short-range catastrophe of a bounded
exponential wall with point charges, and **AI-2 must guard against it with fitted ion terms** (a test on the Li⁺ binding
curves at short range). OpenMM's numerical long-range correction does not converge for the expression; the real model
needs an analytic C_2n tail.

**CPU smoke test** (60 steps, 2026-12-05, a CPU shared with Psi4, so the ratios are only indicative): all finite.
SAPT-FF 2.0×, SAPT-FF + Drude 4.3×, LJ + Drude 1.9× the LJ cost.

```sh
python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed -- bash tools/abinitio/run_gpu.sh \
    tools/abinitio/s0_cost.py studies/2026-11-28_box-size-1M-nvt1x/packages/m1_1x_s1.ucsys \
    --steps 3000 --out tools/abinitio/results/s0_cost_hip.json
```

**Decision rule (AI-2 §6, fixed before the GPU run):**
- The SAPT-FF form is kept if `derived.saptff+drude_cost_vs_lj` is at most 4, which leaves about 14 ns/day, so a 100 ns state point
  takes about a week.
- Otherwise the design falls back to LJ + Drude, if `lj+drude_cost_vs_lj` stays at or below 4. A cheaper evaluation
  (interaction groups that leave Drude particles out of the pair kernel) is tried first.
- If both exceed 4×, the throughput question goes to the author.

**GPU result, 2026-12-06** (`results/s0_cost_hip.json`, job `j20261205-120314-9066`; MI50, OpenMM 8.5 as reported by
the image, 3000 steps per variant):

| variant | ns/day | cost vs `lj` |
|---|---|---|
| `lj` | 201 | 1.00 |
| `lj2` | 207 | 0.97 |
| `lj+saptff` | 112 | 1.79 |
| `lj+drude` | 101 | 2.00 |
| `lj+saptff+drude` | 42 | 4.73 |

- `derived.saptff+drude_cost_vs_lj` = **4.76**, above 4. `lj+drude_cost_vs_lj` = 2.00.
- One extra LJ kernel costs nothing measurable (`lj_kernel_share` −0.03: `lj2` was slightly faster than `lj`). The
  kernel correction in `derived` is therefore within the timing noise.
- In every Drude variant, the custom pair kernels also run over the 3661 Drude particles, which carry only zero
  parameters. That is the case the rule's "cheaper evaluation" addresses.

**Follow-up, written 2026-12-07 before its run:**
- The `-ig` variants restrict all custom pair kernels to the 7036 real atoms (OpenMM interaction groups).
- Measured in the same job as `lj`, `lj2`, `lj+drude` and `lj+saptff+drude`, so the ratios share one set of conditions.
- **Decision:**
  - SAPT-FF + Drude is kept if the smaller of `saptff+drude_cost_vs_lj` and `saptff+drude-ig_cost_vs_lj` is at most 4.
  - Otherwise the design falls back to LJ + Drude, with whichever evaluation is cheaper.
  - If the new run puts the plain `saptff+drude` value at or below 4, it is reported as timing noise against the
    first run. The rule is then applied to the new run, which was made under the same conditions.
- **CPU smoke test (20 steps, 2026-12-07, only indicative):** all finite. On the CPU, interaction groups were slower:
  `lj+drude-ig` 3.5× against `lj+drude` 1.9×.

```sh
python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed -- bash tools/abinitio/run_gpu.sh \
    tools/abinitio/s0_cost.py studies/2026-11-28_box-size-1M-nvt1x/packages/m1_1x_s1.ucsys --steps 3000 \
    --variants lj lj2 lj+drude lj+drude-ig lj+saptff+drude lj+saptff+drude-ig \
    --out tools/abinitio/results/s0_cost_hip_ig.json
```

**GPU result of the follow-up, 2026-12-07** (`results/s0_cost_hip_ig.json`, job `j20261207-142253-e732`; MI50, HIP,
OpenMM 8.5, 3000 steps per variant, all six variants in one job):

| variant | ns/day | cost vs `lj` |
|---|---|---|
| `lj` | 228 | 1.00 |
| `lj2` | 201 | 1.13 |
| `lj+drude` | 99 | 2.31 |
| `lj+drude-ig` | 76 | 2.99 |
| `lj+saptff+drude` | 42 | 5.37 |
| `lj+saptff+drude-ig` | 32 | 7.11 |

- `derived.saptff+drude_cost_vs_lj` = **5.24**, `derived.saptff+drude-ig_cost_vs_lj` = **6.97**. The smaller one is
  above 4.
- Interaction groups are **slower** on the GPU as well, not only on the CPU: restricting the pair kernels to the real
  atoms costs more than running them over the zero-parameter Drude particles.
- The plain `saptff+drude` value went from 4.76 (first run) to 5.24, so the timing-noise clause does not apply.

**Decision, applied 2026-12-08** (the rule above, unchanged; recorded in
[docs/decisions/delegated-2026-12-08-s0.md](../../docs/decisions/delegated-2026-12-08-s0.md)):
- **SAPT-FF + Drude is not kept.** AI-2 falls back to **LJ + Drude with the plain evaluation** (2.31× the LJ model,
  about 99 ns/day for the 7036-atom box, so a 100 ns state point takes about a day).
- What the fallback means for the form, the fit and the spec extension is in
  [docs/design/AI-2-qm-derived-force-field.md](../../docs/design/AI-2-qm-derived-force-field.md) §2 and §7.
- S0 is done. The complete model (with the Li⁺ damping term of AI-2 §2) is timed again before S3, under the same 4×
  limit (`s0_cost.py` gets that variant when the term exists).
