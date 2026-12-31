# 2026-12-31 — Is there a systematic error between the stored trajectory and D, σ, η?

Written by Claude, for the author to check. Part "transport" of the search for a systematic error (author's question of 2026-12-31).
§1 to §3 were committed before the first comparison was computed. Data: `../2026-12-21_gruber-m1-control-A1` unless named otherwise.

## 1. Question

M1's viscosity is 2.3 to 4.6 times the measured one and its conductivity about half. Is part of that made by our own chain (stored
trajectory, pressure tensor, estimator, units, prefactors) and not by the force field?

## 2. Method: own code, no function of `ucmd-analysis` in the check itself

| script | what |
|---|---|
| `diffusion.py` | D per species from positions (own unwrapping by minimum image between frames, own drift removal, stated window) and, on the dense run (2 fs), from the velocity autocorrelation of the molecule centres |
| `greenkubo.py` | η from the stored tensor: Green–Kubo and Einstein–Helfand, no fit, no centring |
| `synthetic.py` | the project's estimator (`analyze.py` of V-1) on synthetic stress with a known η, same run length and number of runs |
| `transverse.py` | **η without the pressure tensor**, from masses, positions and time only (below) |
| `tensor_frames.py` | the tensor of stored frames again, from forces and an own Ewald sum |

**The tensor-free viscosity.** Momentum conservation gives, for the transverse momentum density j(k, t) of a periodic liquid,
∫₀^∞ ⟨j(0) j*(t)⟩ dt = M k_B T ρ / (η(k) k²), M the mass in the box (Palmer 1994, Phys. Rev. E 49, 359; textbook hydrodynamics). The integral is
taken in Einstein form: U(t) = Σ_frames Σ_i m_i Δr_i⊥ exp(−i k·r_i), and ⟨|U(t)|²⟩ → 2 t × the integral. No velocity, force, virial or
pressure enters. η(k) is taken for the smallest box vectors and extrapolated with η(k) = η₀/(1 + a k²), or η₀(1 − a k²); the two bracket.

## 3. Expected values, and what counts as a finding (fixed before computing)

| # | comparison | expected | finding if |
|---|---|---|---|
| 1 | D, own MSD against `ucmd-analysis`, same frames and window | equal | > 1 % |
| 2 | D from velocities against D from positions, dense run, same time span | equal | > 3 joint SE, or > 10 % if the error allows that statement |
| 3 | largest displacement of a molecule centre between frames | below 0.3 nm at 2 ps, half a box is 2.1 nm | > 1 nm |
| 4 | own Green–Kubo against V-1's `running_eta` at the same lag | equal | > 0.1 % |
| 5 | Einstein–Helfand against Green–Kubo, same data | equal within errors | > 2 joint SE |
| 6 | the project's estimator on synthetic data with known η | bias of the fit unknown; the fit-free value at t_cut/2 is low, because the correlation is still positive there | mean bias beyond 10 % and 3 SE of the mean |
| 7 | η(tensor) / η(transverse), at every temperature | 1 if the tensor is right; a factor f in the shear stress gives f² | outside 1 ± 2 SE |
| 8 | shear components of the tensor on stored frames, own evaluation against the stored row | equal up to the noise of mixed precision, 2 bar at ε = 10⁻³ (V-1 REPORT §2), and float32 positions | > 10 bar, or a slope outside 1 ± 0.01 |
| 9 | SPC/Fw water, η from our CPU run, own code, at Wu 2006's state | 0.75 ± 0.01 mPa s (Wu, Tepper, Voth, J. Chem. Phys. 124, 024503, Table II; ledger of `docs/research/results/wu2006-spcfw-water`) | > 2 joint SE |
| 10 | D·η per species in units of k_B T/(6π R): the hydrodynamic radius R from our D (Yeh–Hummer corrected) and our η | Stokes–Einstein in molecular liquids: R between about 0.5 and 1.2 of the van der Waals radius; no sharp value | outside a factor 2 |

Criterion 7 is the central one. Its error on the tensor side is the project's 7 to 14 %, so the comparison is also made at 45, 25 and 10 °C together.
