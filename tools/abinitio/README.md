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

## `fit_li_pairs.py`: Li⁺ pair terms fitted to the QM binding curves (POL-R1 §3.4, proposal D)

The fitter of [POL-R1 §3](../../docs/design/POL-R1-qm-inputs.md) for route R1, with a fixed-charge mode for the
force-field iteration (proposal D of 2026-12-22, steps 0 and 1). The module docstring has the full description.
- **Curves:** `tools/qm/results/r1_li_scan_<SP>.json`. The target is mp2cbs-cv plus δCCSD(T)/aDZ, interpolated in r
  over the design δ knots. Held-out δ points are only checked (`--delta-knots all` uses them as knots, as D's preview
  did). Points above +10 kcal/mol are dropped.
- **Models:**
  - `fixed-charge`: charges and LJ of a 0.1 system package (e.g. M1), with Li⁺ at the run charge q.
  - `drude`: R1 at ±1 with Drude particles; the POL-R1 parameter file comes from `tools/qm/pol_r1_params.py`.
- **Forms:** `12-6`, `12-6-4` (C4 on the pair type), `12-6-4alpha` (C4 ∝ atomic α, the form of Li & Merz 2014),
  `12-6-4uniform` (one C4 on every partner atom, D's preview row) and `12-6-bracket` (C4 = ½ k_e q² α, fixed).
  All are linear in their coefficients, so the fit is a weighted non-negative least-squares problem, solved exactly
  (instead of the design's Levenberg–Marquardt, with the same objective Σ[(E_FF − E_QM)/b]²).
- **Targets:** `i` (E_FF at q against E_QM), `ii` (E_FF − E_elec(q) against E_QM − E_elec(1)) and `iii` (q = 1 and a
  C4 form). `--target` has no default: **the choice is the author's** (D, Q2).
- **Bands:** POL-R1 L1–L4 with b = max(0.5 kcal/mol, 0.02 |E_QM|), each overridable (`--band-*`, `--l2-*`,
  `--l3`, `--l4`). The defaults are **proposed, pending the author** (D, Q6).
- **Refusals:** a C4 term on a pair with a Drude particle on either atom (the induction would be counted twice);
  target `iii` without C4 or at q ≠ 1; the Drude model at q ≠ 1.
- **Variants:** `P`, one fit per curve; `S`, one fit shared by `--shared` (default EC EMC DMC), the other curves held
  out.
- **Output:** JSON with provenance (git commit, file hashes, bands, knots). It holds fitted coefficients, so it stays
  in scratch: **no fitted value is committed or written into a template or package.**

`clusters` puts the fitted terms on Li⁺(EC)ₙ(EMC)₄₋ₙ (packages from `tools/ffcheck/build_cluster_packages.sh`) and
compares them with the ωB97M-V cluster job of L7 (`cluster_dft.py` results): relaxed E_bind, ΔE_n = E_bind(n) −
E_bind(0) without counterpoise, Li–O, and the rigid E_int at the QM geometry where the QM side has it (n = 0, 4).

```sh
# step 0: fixed charges of a package at q = 1 and q = 0.75 (packages: tools/ffcheck/build_packages.sh OUT)
tools/oracle/.venv/bin/python tools/abinitio/fit_li_pairs.py fit --package PKG.ucsys \
    --curves tools/qm/results/r1_li_scan_{EC,EMC,DMC,VC}.json \
    --form 12-6 12-6-4 12-6-4alpha 12-6-bracket --target i --q-li 1 0.75 --out SCRATCH/step0_i.json
# R1: Drude model at ±1 (12-6 only; C4 forms are refused)
tools/oracle/.venv/bin/python tools/abinitio/fit_li_pairs.py fit --model drude --r1-params R1_PARAMS.json \
    --package OUT/m0_EC.ucsys OUT/m0_EMC.ucsys OUT/m0_DMC.ucsys \
    --curves tools/qm/results/r1_li_scan_{EC,EMC,DMC}.json --form 12-6 --target i --q-li 1 \
    --out SCRATCH/r1_drude.json
# step 1: the fitted terms on the Li⁺(S)₄ clusters
tools/oracle/.venv/bin/python tools/abinitio/fit_li_pairs.py clusters --fit SCRATCH/step0_i.json \
    --package PKG.ucsys --curves tools/qm/results/r1_li_scan_{EC,EMC}.json --cluster-packages CL \
    --qm CLUSTER_SP.json --q-li 1 0.75 --out SCRATCH/clusters_i.json
```

Tests: `tools/oracle/.venv/bin/python -m pytest tools/abinitio` covers synthetic recovery of every form at q = 1 and
0.75, the shared variant, target ii against i, the band evaluation (L1–L4), the refusals, the OpenMM cross-checks
of E_int and of the fitted term, and the Drude model (long-range induction, separability, refusals). The
reproduction of D's preview table needs the M1 package, which is outside git: set `UCMD_M1_PACKAGE` to its
`.ucsys`, or the test is skipped.

**Status (2026-12-30):** built and tested. Step 0 and step 1 have been run in scratch for the author's review; the
target, the bands and the forms are not chosen yet.

**2026-12-31:** for R1 the design fixes the target (`i` at q = 1) and the bands. The run, S and P both missing, is
[studies/2026-12-31_r1-li-fit](../../studies/2026-12-31_r1-li-fit/README.md). `DrudeModel(self_polarization=False)` is its diagnostic, not R1.
