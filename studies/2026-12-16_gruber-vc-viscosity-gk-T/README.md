# 2026-12-16 — Viscosity of the Gruber electrolyte at 0, 25 and 45 °C (M1, Green–Kubo, GPU)

Requested by the author, 2026-12-16 (next runs of `docs/research/summary_261215`, item 1). Written before the first run.

## 1. Question

Does the model's viscosity explain its low conductivity, and the too steep temperature dependence of that conductivity?
The 25 °C value of `../2026-12-08_gruber-vc-viscosity-gk` (6.4 ± 1.4 mPa·s) rests on 3 of 9 segments, because parts of
its files cannot be read. There is no value at other temperatures.

## 2. System

1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, M1 (ζ = 0.75), 12 975 atoms. Packages (`make_packages.py`):
- 25 °C: the packages of the 8 December study (ends of three 20 ns NVT runs), with new velocity seeds;
- 0 and 45 °C: frames at 10, 15 and 20 ns of the single 20 ns NVT run per temperature. The three starts therefore share
  one history; the stress relaxes much faster than the 5 ns between them, but the ion structure may stay correlated.

## 3. Protocol

That of the 8 December study, unchanged: NVT, velocity Verlet 1 fs, Nosé–Hoover chain τ = 1 ps, T_set = T₀ − (2/3)ΔT_half
(ADR 0020) from the transport study at the same temperature, pressure tensor every 3 fs, cutoff 1.4 nm, PME 10⁻⁵, LJ tail.

| T | runs | length | skip | segment | segments |
|---|---|---|---|---|---|
| 25, 45 °C | 3 each | 1 ns | 100 ps | 300 ps | 9 each |
| 0 °C | 3 | 2 ns | 100 ps | 450 ps (as V-1) | 12 |

0 °C is longer because the liquid is more viscous and its stress relaxes more slowly. Data on ext4.

## 4. Analysis and readings (fixed now)

`analyze.py` (V-1's `analyse_system`, unchanged). Valid if τ₂ < t_cut (else a lower bound), and T_com of each run is within
2 SE or 0.5 K of T₀. A run that fails T_com is left out; at least 3 segments, else no value.

- Per temperature: r_η = η_model/η_exp against r_σ = σ_exp/κ_model (collective, formal charges). Within 2σ: the low κ is
  explained by the viscosity. Clearly smaller r_η: the ions are slow for another reason. If the 2σ interval is wider than
  ± 40 % of r_σ, report "not decisive" with the numbers.
- Activation energy of 1/η over 0, 25 and 45 °C against that of the model's κ_NE (28.2 ± 1.1 kJ/mol) and of the measured
  1/η (16.2 kJ/mol). Within 2σ of the model's κ_NE: the steep temperature dependence is a viscosity effect.
- η is a test quantity. No parameter is chosen from it.

## 5. Result (2026-12-22, with the T_com rule of §4 applied; #119)

The analysis job `j20261217-193041-2a38` ran on 2026-12-20 and wrote `result/viscosity.json` in the run folder (not in
git). V-1's `analyse_system` recorded each run's T_com check then, but did not apply it. So its 25 °C value averaged all
9 segments, including the 3 of `T25_s2`, which fails the check, against §4. That file is kept as it is.
[`result/viscosity_t_com_gated.json`](result/viscosity_t_com_gated.json) is the same analysis with the rule applied
(`analyze.py --runs <run folder>/runs --out result/viscosity_t_com_gated.json`, 7.8 min CPU). The 0 and 45 °C values
are identical to the last digit.

| T | runs used | segments | η ± bootstrap SD / mPa s | measured | ratio | t_cut, τ₂ / ps | lower bound | model-free η̄(t_cut/2) |
|---|---|---|---|---|---|---|---|---|
| 0 °C | 3 | 12 | 22.1 ± 3.3 | 5.31 | 4.17 | 107.9, 42.2 | no | 15.8 ± 1.3 at 54 ps |
| 25 °C | 2 (`T25_s1`, `T25_s3`) | 6 | **7.2 ± 1.4** | 2.83 | **2.55** | 26.4, 14.7 | no | 4.4 ± 0.6 at 13 ps |
| 45 °C | 3 | 9 | 4.83 ± 0.55 | 1.94 | 2.49 | 120.0, 16.2 | no | 4.80 ± 0.50 at 60 ps |

- **T_com (K), each within 2 SE or 0.5 K of T₀ except one:** 0 °C 272.72 ± 0.19, 273.23 ± 0.30, 272.90 ± 0.24;
  25 °C 297.80 ± 0.36, **297.61 ± 0.23** (`T25_s2`: −0.54 K, 2.4 SE, left out), 297.84 ± 0.43; 45 °C 318.23 ± 0.31,
  318.04 ± 0.37, 317.90 ± 0.56.
- **Superseded 25 °C value** (all 9 segments): 7.61 ± 0.94 mPa s, ratio 2.69. Leaving out `T25_s2` moves it within its
  error bar, and the error grows.
- **The 25 °C fit with 6 segments:** σ(t) exceeds 0.4 η̄(t) already at 26 ps (52 ps with 9 segments). τ₂ = 14.7 ps
  lies below that, so the value is not a lower bound. The window spans less than 2 τ₂, though, and the model-free check
  at 13 ps (4.4 ± 0.6) lies well below the fit.

**Readings of §4** (as computed by `docs/research/summary_261220/build.py` from this file; κ: collective, formal
charges):
- r_η against r_σ: 0 °C 4.17 ± 0.62 against 3.74 ± 0.64, *not decisive*; 25 °C 2.55 ± 0.51 against 2.03 ± 0.27,
  *not decisive* (with 9 segments: 2.69 ± 0.33, the same reading); 45 °C 2.49 ± 0.28 against 1.90 ± 0.15, *explained by
  viscosity*.
- Activation energy of 1/η over 0–45 °C: 24.9 ± 3.1 kJ/mol (24.8 with 9 segments at 25 °C). The model's κ_NE gives
  27.6 ± 0.6 in that summary; §4 quotes 28.2 ± 1.1. Within 2σ of either, so the steep temperature
  dependence reads as a viscosity effect. The measured 1/η gives 16.2 kJ/mol.
