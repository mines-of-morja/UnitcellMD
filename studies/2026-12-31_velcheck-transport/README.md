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

### Second part, asked on 2026-12-31 afternoon: how is the viscosity built up? (written before computing it)

η = ∫ G(t) dt with G(t) = V/(k_B T) ⟨P_xy(0) P_xy(t)⟩. Fast part: up to 0.5 ps (vibrations, rattling). Slow part: the rest. The stiffness of the slow part is
G_s, the value of G at 0.5 ps with the bond oscillations averaged out; its mean time is τ_s = η_slow/G_s. G(t) falls over several decades of time,
so G_s and τ_s depend on where the cut is put; the same cut at 1 and 5 ps is reported next to it.

| # | expected | source | finding if |
|---|---|---|---|
| 11 | G_s of 0.5 to 2 GPa | glass-forming molecular liquids have a high-frequency shear modulus of 1 to 3 GPa; a cut at 0.5 ps misses a part of it (general knowledge, no single source) | above 4 GPa: the liquid would be too stiff |
| 12 | from 45 to −20 °C G_s rises by less than 1.5, τ_s by the rest of the factor in η | same | G_s carries more than half of ln η |
| 13 | fast part below 0.5 mPa s, nearly independent of temperature | Enskog-like, collisional | above a quarter of η at 25 °C |
| 14 | neat EMC: G_s like the electrolyte's, τ_s shorter | no salt, no Li⁺ clusters | — |

## 4. Result: is the number right?

**In short.** The chain from the stored files to D, σ and η has no hidden factor. The reported viscosity is nevertheless wrong, and in the other direction than
suspected: the project's fit reads it **too low**, by 10 to 50 %, because the stress relaxes for much longer than the window of the fit. The model is even more viscous than reported.

### 4.1 Diffusion (criteria 1 to 3): no finding

| check | result | limit |
|---|---|---|
| own unwrapping from folded positions against the stored unwrapped ones | equal to 10⁻¹³ nm in all 70 runs read; box constant | none left |
| largest step of a molecule centre | 0.68 nm in 2 ps (45 °C); half a box is 2.1 nm. The expectation "below 0.3 nm" was wrong, the limit of 1 nm holds | – |
| drift of the box's centre in 30 ns | below 10⁻⁴ nm | – |
| D, own code against the project's, 6 species × 5 temperatures (`result/diffusion.json`) | ratio 0.9993 to 1.0007 | 0.1 % |
| velocities against positions | not repeated: `velcheck-velocities` §5, displacement against ∫v dt has slope 1.0000 | 0.01 % |

### 4.2 The pressure tensor and the prefactor (criteria 4, 5, 7, 8): no finding

- **Prefactor, units, components, integration:** own Green–Kubo equals V-1's `running_eta` to 10⁻¹⁵ on the same data (`compare_gk.py`). Off-diagonal and diagonal parts
  agree with each other within two standard errors at all temperatures, Helfand's form with Green–Kubo at long lags within about one.
- **Tensor of single frames:** not repeated: `velcheck-inputs/tensor.json`, own evaluation from printed parameters within 2 bar of the stored rows.
- **The decisive test, `memory.py`:** the stored tensor's G(t) is put into the equation of motion of the transverse momentum, and the motion it predicts is compared with the
  motion seen in the positions of *other* runs. Nothing is fitted. Ratio predicted/measured of the growth between 4 and 40 ps, smallest box vector:

| 45 °C | 25 °C | 10 °C | −5 °C | −20 °C | together |
|---|---|---|---|---|---|
| 0.987(58) | 1.060(88) | 1.009(124) | 0.950(88) | 0.973(96) | **0.994(37)** |

  An error factor f in the shear stress would show as 1/f². So f = 1.00 ± 0.02, and **an error of more than 8 % in the viscosity from tensor, volume, temperature or prefactor is
  excluded (2 SE)**. Water (SPC/Fw, CPU engine) 0.93(6), neat EMC 1.23(16). At larger k the ratio falls slowly, the usual k dependence of η.
