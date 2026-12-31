# 2026-12-31 — Is there a systematic error between the stored trajectory and D, σ, η?

**Result: §4 to §6; the answer in two lines is at the top of §4 and §5.** Written by Claude, for the author to check. Part "transport" of the search for a systematic error (author's question of 2026-12-31).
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
suspected: the project's fit reads it **too low**, by 10 % at 45 °C to 60 % at −20 °C, because the stress relaxes for much longer than the window of the fit. The model is even more viscous than reported.

### 4.1 Diffusion (criteria 1 to 3): no finding

| check | result | limit |
|---|---|---|
| own unwrapping from folded positions against the stored unwrapped ones | equal to 10⁻¹³ nm in all 70 runs read; box constant | none left |
| largest step of a molecule centre | 0.68 nm in 2 ps (45 °C); half a box is 2.1 nm. The expectation "below 0.3 nm" was wrong, the limit of 1 nm holds | – |
| drift of the box's centre in 30 ns | below 10⁻⁴ nm | – |
| D, own code against the project's, 6 species × 5 temperatures (`result/diffusion.json`) | ratio 0.9993 to 1.0007 | 0.1 % |
| σ from the collective charge displacement, own code, 15 runs (`conductivity.py`) | ratio 1.0000 to 1.0002 | 0.1 % |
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

### 4.3 The project's estimator (criterion 6): **finding, it reads too low**

`synthetic.py`: 100 synthetic data sets per temperature, same number and length of runs, given to the unchanged estimator of V-1. The true relaxation is the joint spectrum of
§5 (tensor at short times, motion at long times). "Seen" is what A1 reports, "predicted" what the estimator would report if the true viscosity is that of the spectrum.

| T / °C | true η put in | fit/true, mean (SD of one study) | fit: predicted, **seen** | value at t_cut/2: predicted, **seen** |
|---|---|---|---|---|
| 45 | 5.5 | 0.77 (0.07) | 4.3 ± 0.4, **4.5** | 3.9 ± 0.4, **4.1** |
| 25 | 8.8 | 0.82 (0.11) | 7.2 ± 1.0, **6.9** | 6.0 ± 0.8, **6.2** |
| 10 | 17.3 | 0.69 (0.10) | 11.9 ± 1.8, **10.6** | 8.4 ± 1.8, **7.8** |
| −5 | 33.7 | 0.80 (0.11) | 26.8 ± 3.7, **24.8** | 19.3 ± 4.3, **19.2** |
| −20 | 123 | 0.44 (0.14) | 54 ± 17, **50** | 26 ± 10, **21** |

- **21 against 50 mPa s at −20 °C: both are wrong, both too low.** Ten of ten reported numbers are what this estimator gives for the true values of the second column.
- **Why:** the window ends where the noise passes 40 % of the signal. That lag is about a fifth of the segment, 60 to 150 ps, whatever the liquid does. Half of the slow
  viscosity arises after 13 (45 °C) to 210 ps (−20 °C), and the tail reaches a nanosecond in the cold. Two exponentials inside the window cannot know it.
- **The validity rule τ₂ < t_cut does not protect:** at −20 °C it lets 53 % of the synthetic studies pass, and those read 0.51 of the truth. The reported error is right for the
  scatter at −5 to 45 °C (0.8 to 1.1 of it), but it does not contain the bias.
- The stress is not Gaussian in reality and the synthetic one is; the true tail beyond about 1 ns is not known.

### 4.4 Best estimate of M1's viscosity

From the motion (`transverse.py`, 90 ns per temperature, no pressure tensor): η(k) at the box vectors, extrapolated to k = 0, with the older box of 12 975 atoms as second
sample. "Certain" is the lower of two readings, each minus 2 SE: the smallest box vector alone, and the two smallest together. No extrapolation enters there, and both a finite k
and a finite lag can only make it too low.

| T / °C | reported | η(k_min), this box | k → 0: this box, older box | spectrum (§5) | **best (range)** mPa s | measured | **factor: best, certain** |
|---|---|---|---|---|---|---|---|
| 45 | 4.5(5) | 4.57(9) | 4.8(1), 5.1(2) | 5.5(6) | **4.9** (4.3 to 5.6) | 1.94 | **2.5, ≥ 2.2** |
| 25 | 6.9(6) | 8.15(24) | 8.7(4), 9.1(4) | 8.8(7) | **8.8** (7.7 to 9.6) | 2.83 | **3.1, ≥ 2.7** |
| 10 | 10.6(1.3) | 16.7(6) | 17(1), – | 17.3(1.4) | **17** (14 to 19) | 4.02 | **4.2, ≥ 3.5** |
| −5 | 24.8(3.1) | 33.7(1.7) | 37(3), – | 33.7(2.5) | **35** (30 to 41) | 6.21 | **5.6, ≥ 4.8** |
| −20 | 50(7) | 104(12) | 128(17), 180(15) | 123(26) | **125** (80 to 190) | 10.85 | **11.5, ≥ 7.4** |

- Lags of the slope: 40–200, 100–600, 200–1000, 400–2000, 1000–4000 ps. They were set after looking at the curves, so that the slope is flat; earlier lags give *lower* values.
- The older box at −20 °C is 3 % richer in salt and its molecule centres are 0.8 K too cold; part of the difference to 128 is that.
- **Neat EMC, 25 °C:** the motion gives 2.6(2), alike in our runs and in the plain-OpenMM runs, which never saw our tensor; Green–Kubo without a fit gives 1.9(3) at 30 to 50 ps, V-1 reported
  1.80(13). Best 2.3 (1.8 to 3.0) against 0.65: factor 3.5, ≥ 2.8.
- 1 M EC:EMC 3:7, 20 °C: 11.2(8) in the box of 8.6 nm, V-1's 12.8(1.7) stands.
- **What this changes:** the activation energy of η over 10 to 45 °C is 27 kJ/mol, not 18 (measured 15.6). M1 at 25 °C is as viscous as the measured liquid at −14 °C, about 40 K colder. The Walden
  ratios of A1 §6 rise from 1.09 and 1.36 to about 1.4 and 1.5 (exponent 0.922): conductivity is low, but *less* low than the viscosity would make it.

## 5. Too stiff or too slow? (criteria 11 to 14)

**Answer: too slow. The liquid is not remarkably stiff; the stress it carries takes 3 times (45 °C) to 12 times (−20 °C) too long to relax, if the real liquid is equally stiff.**

`relaxation.py` joins the tensor (0.5 to 20 ps) and the motion (10 ps to 1.5 ns) in one spectrum G(t) = Σ g_i exp(−t/τ_i); both sides are met within their errors at 45 to −20 °C.
η is the best value of §4.4; the errors of G_s and η_fast are 1 to 5 %, that of τ_s is the range of η.

| | η_fast, to 0.5 ps | stiffness G_s at 0.5 ps (at 5 ps) | **mean time τ_s of M1** | half of the slow η comes after | time the measured η would need at M1's stiffness |
|---|---|---|---|---|---|
| 45 °C | 0.59 mPa s | 0.53 GPa (0.19) | **8 ps** | 13(4) ps | 2.6 ps |
| 25 °C | 0.66 | 0.64 (0.28) | **13** | 18(3) | 3.4 |
| 10 °C | 0.68 | 0.68 (0.38) | **24** | 32(6) | 4.9 |
| −5 °C | 0.73 | 0.78 (0.49) | **44** | 51(8) | 7.0 |
| −20 °C | 0.81 | 0.92 (0.65) | **135** (80 to 210) | 210(110) | 11 |
| neat EMC, 25 °C | 0.50 | 0.46 (0.09) | **4** | not resolved | about 0.3 |

- **Temperature:** from 45 to −20 °C the stiffness rises by 1.7 and the time by 16. The stiffness carries 17 % of the change in ln η (32 % if the cut is put at 5 ps). It rises somewhat more than
  expected (1.5), but this is no finding by criterion 12.
- **Can stiffness explain the error instead?** Only if the real liquid's G_s were 0.17 GPa at 45 °C and 0.08 GPa at −20 °C, so softer in the cold. Liquids stiffen on cooling, so I call this implausible;
  it is an inference, because no measured value was found.
- **Neat EMC is different in one point:** M1 has collected the whole measured viscosity (0.65) after 0.9 ps. The real EMC has almost no slow part, or a softer fast one. Here the split does not decide.
- **Where to look:** for a motion of 10 to 100 ps at 25 °C, not for vibrations. The fast part is 8 % of η.
- **Measurements:** I found no shear modulus or relaxation time of these mixtures that I could read. According to PubMed, Yamaguchi et al. 2009 measured the shear relaxation of LiClO₄ in propylene carbonate
  with DMC at 15 to 95 MHz ([10.1021/jp903871f](https://doi.org/10.1021/jp903871f); abstract only). That is too slow for this liquid: M1 predicts the drop at 1/(2πτ_s) = 13 GHz (25 °C) and 1.2 GHz (−20 °C), the
  measured viscosity at M1's stiffness 47 and 15 GHz. Brillouin scattering, or dielectric and Kerr-effect spectra to 50 GHz, at 25 and −20 °C would tell the two apart.

## 6. Other checks, and the known-answer test (criteria 9 and 10)

- **Water (criterion 9), no finding:** SPC/Fw, CPU engine, own code: 0.774(22) at 5 ps, 0.743(31) mPa s at 8 ps against Wu 2006's 0.75(1). The motion gives 0.67 to 0.69(3) at k = 2.5 to 5 nm⁻¹, a little lower.
- **Stokes–Einstein (criterion 10), no finding.** Radius from D (box-corrected) and the best η at 45, 25, 10, −5, −20 °C, nm: PF₆⁻ 0.197, 0.202, 0.194, 0.195, 0.162; EMC 0.181, 0.183,
  0.172, 0.180, 0.144. EC, 0.131 to 0.092, is half its van der Waals radius or less (0.26 nm, own estimate from atom and bond volumes), the low edge of what was expected. With the *reported* viscosities PF₆⁻ would read 0.211, 0.249, 0.288, 0.261, 0.346. A radius that stays the same from 45 to −5 °C is an independent sign that the new values are right;
  at −20 °C it favours 100 rather than 125 mPa s.
- **Viscosity against a published simulation of the same model:** only water (Wu 2006), whose stress relaxes within 1 ps. It could not show the window error. For the carbonates there was none.
- **Cheapest such test (plan, not submitted):** neat LigParGen DMC, 500 molecules, 25 °C, against 1.37(30) mPa s and D = 0.75(3)·10⁻⁹ m²/s of Wei et al. 2026
  ([10.1021/acs.jctc.6c00942](https://doi.org/10.1021/acs.jctc.6c00942), read by `velcheck-causes`). Three NVT runs of 20 ns, frames every 1 ps, **no pressure tensor**, η by `transverse.py`: about 12 GPU hours at A1's
  124 ns/day; expected error about 4 %. Readings: η within 2 joint SE of 1.37 and D within 10 % → agrees; otherwise → report. The published error of 22 % limits the test, D is the sharper half.

## 7. Which error would change what? (task 5)

| error in | D | σ | η | D·η | excluded by |
|---|---|---|---|---|---|
| time axis, factor a | ×1/a | ×1/a | ×a | – | not by any product; by velocity against displacement (0.01 %) |
| stress, factor f | – | – | ×f² | ×f² | `memory.py`: f = 1.00(2) |
| volume or k_BT in the prefactor | – | ×1/x | ×x | ×x | own prefactor (10⁻¹⁵), `memory.py` 8 % |
| real temperature too low | down | down | up | about constant | molecule speeds (`velcheck-velocities`, 0.02 %) |
| window of the estimator | – | – | too low, more in the cold | falls on cooling | **this is what was found** |

## 8. Limits

- The motion and the tensor share the trajectories' forces, masses and thermostat. A wrong force field, wrong forces or wrong masses would pass every test here.
- −20 °C rests on lags of 1 to 4 ns in 30 ns runs; its value is good to a factor of 1.5. −5 °C and warmer: 10 to 20 %.
- The k → 0 step adds 3 to 25 %. The "certain" factors do not use it.
- **For the author:** should the viscosity of A1 (§6 there) be replaced by the values of §4.4, and should R1 be judged with this estimator? It needs no extra run: the NVT runs suffice, and the 42 ns of `gk` runs
  (about 2 of A1's 6 GPU days) could be dropped. I changed nothing in A1, V-1 or `ucmd-analysis`.
