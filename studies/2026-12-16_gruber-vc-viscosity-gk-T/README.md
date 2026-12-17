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
