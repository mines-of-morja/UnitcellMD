# M1 control of the Gruber campaign, set A1: 1 M at -20, -5, 10, 25 and 45 °C (planned 2026-12-21)

**Status: planned; written before the first run.** Design: `docs/design/gruber-campaign.md` §5, §6 and §10 (B1, item 4:
"the M1 control on A1 may run before"). Task GRU-4. The author approved it on 2026-12-21, under one condition: it starts
only if the engine check passes (§3).

## 1. Question

What does the frozen fixed-charge model M1 (ζ = 0.75) give for ρ, η, σ and their temperature dependence, on the
campaign's own composition and box? R1 is later run with the same boxes and lengths, so the difference between
the two is the effect of the model and not of the setup.

M1 is known to be too slow (1 M, 25 °C: η 2.5 times (2.7 before #119) and σ 0.49 of the measured value, on an older
composition with 12 975 atoms). This study does not test whether M1 is good. **No parameter is chosen from its results** (ADR 0027).

## 2. System and protocol

1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, 500 carbonates, three packings: the recipes
`../2026-12-12_gruber-campaign/recipes/m1_c100_n500_s{1,2,3}.toml`. Common to all runs: 1 fs, no constraints, PME 10⁻⁵,
cutoff 1.4 nm with LJ tail, HIP mixed. `control.py` writes every input.

| stage | per temperature | protocol | from |
|---|---|---|---|
| `npt` | 3 × 3 ns | Langevin BAOAB γ = 1/ps, 1.01325 bar; ρ from the last 2 ns | design §6.1 |
| (in `npt`) | 1 × 20 ps | ΔT_half from the forces, skip 5 ps; T_set = T₀ − (2/3) ΔT_half | ADR 0020 |
| `nvt` | 3 × 30 ns | Nosé–Hoover τ = 0.1 ps at the replica's mean NPT volume; a frame every 2 ps; skip 0.5 ns | design §6.2 |
| `gk` | 6 × 1 ns (25, 45, 10 °C) or 6 × 2 ns (-5, -20 °C) | Nosé–Hoover τ = 1 ps, pressure tensor every 3 fs; starts at 15 and 30 ns of each `nvt` run | design §6.3 |

- The Green–Kubo length follows the design's rule on the *measured* viscosity (≤ 5 mPa s: 1 ns, else 2 ns).
- 25 °C starts from the minimized packings. The others follow the design's chains, replica by replica: 25 → 45 and
  25 → 10 → -5 → -20 °C, each from the end of the neighbouring NPT run.
- **Not included** from the design: the 1 ns runs at the measured density, and the 10 fs Green–Kubo segment for L_ij at the
  anchor. Both have no band and can be added from the packages of this study.

## 3. Start condition

`control.py gate` runs the analysis of `2026-12-21_emc-openmm-crosscheck` (#105, D1) unchanged and passes only on its
**reading A** (plain OpenMM and our engine agree within 2 SE on neat EMC). On reading B or C, or if a run is not valid, no
job of this study starts, and the author decides.

## 4. Analysis and readings (fixed now)

As design §6: ρ, σ (Onsager, formal charges ±1), D_i, t₊, Đ_ij, ion pairs, and η (Green–Kubo, `ucmd-analysis viscosity`,
segments of 300 ps, 600 ps for the 2 ns runs). Errors over the three replicas.

- **Validity:** T_com of every `nvt` and `gk` run within 2 SE or 0.5 K of T₀ (ADR 0020). Transport is reported only where
  the MSD of every ionic species has a log–log slope ≥ 0.9 over the fit window; η only where τ₂ < t_cut, else a lower bound.
  At -20 and -5 °C this may well fail: M1 is about three to four times too viscous. "Not diffusive" is then the result.
- **Bands** G1, G3 and G4 of design §7 are printed next to M1's values. They judge R1, not M1.
- **Against the older M1 runs** at 25 °C (12 975 atoms, slightly different composition): within 2 SE, or the difference is
  reported as a box or composition effect.

## 5. Running

Data on ext4 (`~/ucmd-runs/2026-12-21_gruber-m1-control-A1`, linked from `studies/`). From the UnitcellMD root:

    python3 studies/2026-12-21_gruber-m1-control-A1/control.py submit --d1 D1_STUDY D1_RUNS --after D1_JOB...

This queues `prep` (build and minimize, CPU), the gate (CPU, after `prep` and the engine check) and the 25 GPU jobs.

Priority -1: these jobs fill the GPU only when nothing else is ready. A stopped job continues from its checkpoint, a
finished run is skipped. **Cost:** 7.5–12.8 GPU days (design §8); disk about 45 GB.
