# 2026-11-25 — SC-3 test 2: does the molecular barostat change the NPT density? (water)

- **Label:** confirmatory. Plan, criteria and `analyze.py` are committed before the first run.
- **Question:** the engine's C-rescale barostat used the atomic pressure for flexible molecules, which at 1 fs reads
  about 129 bar too low in water (`docs/design/SC-3-pressure-estimator.md`). Is the CPU density therefore too
  high, does option B remove that, and do CPU and GPU then agree?
- **Three arms, one folder each** (same recipes, settings and seeds; the trajectories separate
  within picoseconds, so the seeds count as independent):

  | Arm | Folder | Engine | Barostat pressure |
  |---|---|---|---|
  | A | `2026-11-25_water-npt-cpu-atomic` | ucmd 2ea7e82 (its Rust code equals c2cc427, the base of B) | atomic |
  | B | this one | ucmd f291a40, branch `sc3-molecular-pressure` | molecular |
  | G | `2026-11-25_water-npt-gpu` | bridge c2cc427, HIP, double | molecular (Monte Carlo) |

- **Settings:** those of `2026-11-20_water-spcfw-wu`: 512 SPC/Fw, 298.16 K, 1 atm, 1 fs, 9 Å + tail, PME 10⁻⁶. 1 ns per run,
  seeds s1–s3 (packing, velocities); the first 0.2 ns are skipped.
- **Cost:** A and B about 9 h per run on 8 threads (2.7 ns/day, measured earlier), 6 runs, 2.2 days; G about 20 min per run.

## Criteria, fixed before the runs

Seeds are the unit of error. s² is the variance between seeds, pooled over the three arms (6 degrees of freedom);
SE of a difference is √(2 s²/3); "differs" means beyond 2.447 SE (95 %, t with 6 degrees of freedom).

1. **Barostat check (B):** the mean of `pressure_molecular_bar` equals 1.013 bar within 4.303 SE of the three seeds
   (95 %, 2 degrees of freedom), and 4.303 SE is below 65 bar (half the bias; otherwise *unresolved*). If not, nothing else is read.
2. **Effect:** ρ_A − ρ_B. Predicted +0.0058 g/cm³ (129 bar × 4.5·10⁻⁵ per bar); 0.0045–0.0078 for a compressibility
   of 3.5–6·10⁻⁵ per bar. *Confirmed* if it differs from zero and lies in that range; *different size* if it differs from zero
   outside it; *not seen* otherwise.
3. **CPU against GPU:** ρ_B − ρ_G. *Consistent* if it does not differ from zero.
4. **Resolution:** if 2.447 SE exceeds 0.0029 g/cm³ (half the predicted effect), 2 and 3 are *unresolved*, whatever
   the means are. No seed is added after looking.
5. A run whose two halves (0.2–0.6 and 0.6–1.0 ns) differ by more than 7 block errors (the block error of 5 blocks, pooled over the
   nine runs; the difference of two halves has 2 of them, so this is 3.5 σ) is reported as drifting, and 2 and 3 are then not judged.

Not judged: the distance to Wu's 1.012 g/cm³ (design note, "Limits of option B"), and the excess temperature at
1 fs, which A, B and G share (SC-1). Whatever the result, B is not reported as removing the whole pressure excess.

## Running it (after the reboot of 2026-11-25)

As two queue jobs (CLAUDE.md, "Compute jobs"): `submit command --needs cpu … -- bash
studies/2026-11-25_water-npt-cpu-molecular/run_cpu.sh` (B and A in turn, seed by seed) and `--needs gpu-hip-double … run_gpu.sh` (G). Engines: `$SC3_ENGINES/ucmd-atomic`, `ucmd-molecular` (default `~/.cache/ucmd-sc3`). Both scripts may be
started again; finished runs are skipped. Then `python3 analyze.py`.

## Result (2026-11-28)

All nine runs finished (job `j20261125-204032-baf5` for A and B, `…ed84` for G; engines and seeds as planned, 1000 ps each;
B s3 was stopped once with a checkpoint and continued). `python3 analyze.py`, unchanged since the plan (e4d7d77, 9ed60f9):

| Arm | ρ per seed (g/cm³) | pressure column (bar) |
|---|---|---|
| A, CPU atomic | 1.00980, 1.01111, 1.00999 | atomic −9.8, −19.0, −25.1 |
| B, CPU molecular | 1.00597, 1.00461, 1.00479 | atomic −140.4, −118.4, −127.0; molecular −13.4, +1.0, −11.1 |
| G, GPU | 1.00730, 1.00695, 1.00614 | molecular +46.5, +49.9, +12.0 |

1. **Barostat check: pass.** ⟨P_mol⟩ of B = −7.9 ± 4.5 bar (SE, 3 seeds), within 4.303 SE of 1.013 bar; 4.303 SE = 19 bar < 65 bar.
2. **Effect confirmed.** ρ_A − ρ_B = +0.00518 g/cm³ (+0.51 %), 95 % limit 0.00136, inside the predicted 0.0045–0.0078.
   The atomic pressure of B reads 121 bar below its molecular one (mean of the three seeds; predicted 127).
3. **CPU against GPU: different.** ρ_B − ρ_G = −0.00167 g/cm³ (−0.17 %), 95 % limit 0.00136.
4. Resolution: 2.447 SE = 0.00136 < 0.0029 g/cm³, so 2 and 3 are resolved. 5. No run drifts.

**Why 3 differs (a prediction made before this result was read, by another study).** V-3
(`../2026-11-28_v3-thermo-consistency/README.md`, "Prediction for SC-3's three water arms", committed in 9b22a5d) predicted
ρ_G − ρ_B = +0.13 % and ρ_A − ρ_B = +0.57 % from SC-1's half-step temperatures: the Nosé–Hoover chain holds the on-step kinetic
energy, so the molecule centres run at T₀ + 6.1 K at 1 fs, and OpenMM's MonteCarloBarostat accepts with T₀; it therefore holds
the true pressure about 28 bar above P₀. Its `sc3_check.py` (which imports this `analyze.py` unchanged) finds both differences
within one SE of that prediction (−0.9 and +0.7 SE), and the GPU's own molecular pressure reads +36 ± 12 bar (predicted +29).
Criterion 3 stays "different"; the difference is explained by the thermostat–barostat combination on the GPU, not by a fault of
either backend. In the 1 M electrolyte the same term is about +3.8 bar (V-3), far smaller than in water.

**Not judged, recorded:**
- A's atomic pressure averages −18.0 ± 4.5 bar and B's molecular one −7.9 ± 4.5 bar, both below 1.013 bar (0.03–0.08 % in density
  at κ_T = 4.5·10⁻⁵ per bar). Not explained; no criterion covers it.
- Wu 2006 reports 1.012 g/cm³. A (atomic, 1.0103) is nearer to it than B (1.0051) or G (1.0068), as expected if Wu's barostat
  held an atomic on-step pressure; that remains an inference (design note, "Limits of option B").

**Consequences.** The CPU barostat of engine `main` (molecular, since SC-3 option B) is the one that holds the true pressure at
1 fs. Older CPU NPT densities of flexible molecules at 1 fs are high by about κ_T times the bias (water +0.5 %). The GPU's NPT
densities carry the smaller MC-barostat term, which shrinks with the time step as ΔT_half does (V-3 tests it).
