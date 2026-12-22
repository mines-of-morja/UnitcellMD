# 2026-12-08 — Green–Kubo viscosity of the Gruber electrolyte (1 M, 25 °C, GPU)

Planned 2026-12-08 00:25 by the overnight agent (author, 2026-12-07: "if we still lack something, implement or run
dynamics, afterwards craft the summary"). This README and `run.sh` were committed before the first run.

## 1. Question

What is the shear viscosity η of the model of `2026-12-03_gruber-vc-nvt-25C` (M1 + VC, ζ = 0.75; 1 M LiPF₆ in
EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC; 12 975 atoms) at 25 °C? It decides three readings of the summary
`docs/research/summary_260412`:

1. **Why κ is low** (0.545 ± 0.071 S/m against 1.109 measured, six 20 ns segments). If the model's η is too high by
   about the same factor, the Walden product Λη is right and the low κ is a viscosity (solvent) problem, as V-1 found
   for EC:EMC (η 4.2× too high).
2. **Gruber's Walden picture** (Gruber et al. 2026, Eq. 1 and Eq. 6–7): the model's Λ·η and its ionicity can be set next
   to the measured Λ·η and the dissociation degree of their mass-action fit.
3. **The Yeh–Hummer correction** of D with the model's own η instead of the measured one (summary §3).

η is a test quantity. No parameter is chosen from it.

## 2. Method

V-1's method and analysis (`../2026-11-28_v1-viscosity-gk`, README §2–§4): bridge pressure tensor (spec 0.1.1), the
running Green–Kubo integral of the five traceless components per segment, the time-decomposition plateau rule of Zhang,
Otani & Maginn 2015, bootstrap over segments. The analysis imports V-1's `analyze.py` functions unchanged.

## 3. Protocol

- Packages: the ends of the three 20 ns NVT runs of `2026-12-03_gruber-vc-nvt-25C` (`gruber_vc_s1..3`), at their
  constant NVT volume (146.75, 146.85, 146.83 nm³), made with `tools/study/package_from_run.py`. Those trajectories hold
  no velocities, so velocities are drawn (Maxwell–Boltzmann at the target).
- NVT 1 ns per run, velocity Verlet at 1 fs, Nosé–Hoover chain τ = 1 ps (as V-1), target T_set = 294.633 K of the
  Gruber study (ADR 0020, T₀ − (2/3)ΔT_half measured for this system), analysis at T₀ = 298.15 K. PME 10⁻⁵, cutoff
  1.4 nm, LJ tail. HIP, mixed precision, ucmd-engine `main`.
- **Tensor every 3 fs, not 2 (V-1 used 2).** V-1's sampling check found the running integral subsampled to 3 fs within
  0.68 % of the 1 fs one at every lag ≥ 0.5 ps (its criterion: 1 %; V-1 README §3a). 3 fs saves about a third of the
  GPU time, which decides whether two runs fit into one night.
- Skip 100 ps, segments of 300 ps (3 per run; V-1: 450 ps), integral to 40 % of a segment (120 ps; V-1's t_cut for the
  EC:EMC box was 84 ps and τ₂ 31 ps).
- Order on the queue: s1, s2, s3; each run as chained jobs of 130 min (restart from the checkpoint).

**Validity conditions (fixed now):** V-1's conditions 3 and 4: τ₂ below t_cut, else a lower bound; the molecule-centre
temperature of each run within 2 SE or 0.5 K of T₀. At least 3 segments, else no value.

**Note 2026-12-22 (#119), on how the analysis applies condition 4:** V-1's `analyse_system` now leaves out a run that fails
the check or has none, and lists it in `excluded_runs`; before, it only recorded the check. This study's `thermo.tsv`
files are readable only as the rescued copies (`~/ucmd-runs/rescued/…`, docs/STATUS.md, #79), which hold no
`trajectory.h5`. Pointed at those copies alone, every run is therefore left out as "not checked", and no value results:
a missing check does not count as passed (checked on 2026-12-22; that output was not kept). The trajectories on the data
disk are not in the list of unreadable files, so a full analysis needs both places. §5 stays open.

## 4. Readings (fixed now)

Reference: η = 2.831 mPa s, Gruber 2026 SI1 at 25 °C and 1 M (the value the summary uses).

- ratio r_η = η_model / η_exp, with its bootstrap error.
- Walden test: if r_η is within 2σ of κ_exp/κ_model = 1.109/0.545 = 2.03 (σ from both errors), the low κ is
  **explained by the viscosity** (Λη of the model agrees with experiment); if r_η is clearly smaller, the ions are slow
  for another reason (ion–solvent binding, cause (b) of T4); if clearly larger, the model's ions move too freely for
  its viscosity.
- The Yeh–Hummer ΔD with the model's η replaces the "upper bound" column of the summary.

## 5. Result

(empty until the runs are done)
