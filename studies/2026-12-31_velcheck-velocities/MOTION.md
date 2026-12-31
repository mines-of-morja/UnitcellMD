# Which motion is too slow? (second part of the velocity check)

Written by Claude, for the author to check. Section 1 was committed before any of these times was computed. Known before: the viscosities and
diffusion coefficients of the M1 control, and the verdicts of the sister study `velcheck-causes` (M1 behaves like the measured liquid about 31 K
colder; D(EC)/D(DMC) reversed).

**Answer (added last).** No single motion is stuck: all solvent motions of M1 are slow together, with the same activation energy. The one whose time fits the relaxation of the stress is the
solvent molecule leaving the cage of its neighbours and turning in it (10 to 100 ps at 25 °C); Li⁺ shells (0.4 to 2.2 ns) and neighbour pairs (0.4 to 0.8 ns) live too long to carry most of
it. At 20 to 25 °C the solvent causes the excess, not the salt. In the cold, where the excess grows, there is no salt-free run and the question is open.

## 1. Definitions and expectations (fixed first)

**Data.** The 15 NVT runs of `2026-12-21_gruber-m1-control-A1` (30 ns, frames of 2 ps, first 0.5 ns left out; 3 replicas at each of −20, −5, 10, 25 and
45 °C), the 60 ps dense run (2 fs, 25 °C, box twice as large) for times below 2 ps, neat EMC (`2026-11-28_v1-viscosity-gk`, 3 × 0.6 ns, 25 °C), and the
salt-free M1 solvent EC:EMC against the same solvent with 1 M salt at 20 °C (`2026-11-28_solvent-density-M1`, `2026-12-08_m1-box-replicate`).
Error = standard error over the replicas.

| quantity | definition |
|---|---|
| rotation | u = unit vector C→O of the carbonyl; for EC this is the dipole axis (symmetry). C₁ = ⟨u(0)·u(t)⟩, C₂ = ⟨(3(u·u)² − 1)/2⟩. τ₁, τ₂ = integral of C from 0, tail from a stretched-exponential fit of the range 0.8 > C > 0.05 |
| cage | MSD(t) of the molecule centres; the cage time is where the local slope d ln MSD/d ln t is smallest, the cage size is √MSD there |
| heterogeneity | α₂(t) = 3⟨r⁴⟩/(5⟨r²⟩²) − 1, peak height and time t*; at t*: part of the total squared displacement made by the fastest tenth of the molecules (Gaussian: 28 %) |
| Li⁺ shell life | contact: carbonyl O within 0.3425 (EC), 0.3525 (DMC, EMC) nm of Li⁺, PF₆⁻ with P within 0.4675 nm. These are the first minima of g(r) in the project's structure analysis (`2026-12-04_gruber-vc-nvt-25C-b/result/structure_s1_b.json`) |
| solvent neighbours | centres closer than the first minimum of their g(r). The project has no such cut-off; it is computed here at 25 °C by the same rule and used at all temperatures |
| life time | intermittent correlation c(t) = (⟨h(0)h(t)⟩/⟨h⟩ − p)/(1 − p), p = the chance value for unrelated pairs; time = integral as for the rotation |
| bound / free | a solvent molecule with / without such a contact to a Li⁺ at the start **and** at the end of the interval |
| activation energy | slope of ln(time) against 1/T over the five temperatures; the same for 1/D and for η of the M1 control |

**What I expect, and what each outcome would mean**
1. *Which motion carries the viscosity.* A motion that controls it follows it: d ln τ/d ln η = 1 ± 0.15 and an activation energy within 2 SE of 25.1 ± 1.6 kJ/mol.
   Expected: solvent neighbours and rotation follow; the Li⁺ shell lives much longer than the stress (relaxation time 14 to 16 ps at 25 °C) and so cannot
   carry most of it.
2. *Salt or solvent.* If the salt were the cause, free solvent molecules would move about as in the salt-free solvent and bound ones much more slowly, and the
   slow-down by 1 M salt would be larger than measured. If the solvent is the cause, free molecules are slow too. Neat EMC is already 2.8 times too viscous, so
   I expect the second.
3. *Cage.* If "too attractive" is right, the short-time motion in the cage (below 1 ps) is nearly normal and the escape from it is slow. A slow-down that is
   already there below 1 ps would point to a wrong clock or mass instead.
4. *Which species.* DMC and EMC rotate too slowly relative to EC (D has this pattern).
5. *Heterogeneity.* α₂ peak below 0.3 at 25 °C, growing on cooling: a normal viscous liquid. A peak above 1 at 25 °C or a slow subset that keeps its
   identity over ns would mean clusters or partial freezing.

Measured rotation or residence times are quoted only from sources that I could read; they change no parameter.

## 2. Result: all times per temperature (ps)

Mean of three replicas; standard error 0.5 to 5 %, at −20 °C 2 to 12 % (C₁ of DMC and EMC there: 28 %). All values with errors: `motion.json`. "0.3 nm" = time in which
√MSD reaches 0.3 nm, about half a molecule. E = activation energy in kJ/mol (errors 1 to 3). s = d ln(time)/d ln η, once against the **reported** η of the M1 control and once against
the **best** η of the sister study `velcheck-transport` (its README §4.4: 4.9, 8.8, 17, 35, 125 mPa s; the reported fit reads too low, most in the cold). Errors of s: about 0.07 and 0.09 (C₁ 0.10 to 0.13).
**The best η came out after section 1 was fixed; everything that uses it is a later reading, marked "post hoc".**

| ps | 45 °C | 25 °C | 10 °C | −5 °C | −20 °C | E | s, reported | s, best (post hoc) |
|---|---|---|---|---|---|---|---|---|
| *stress: mean time; half of the slow η comes after (sister study §5)* | *8; 13* | *13; 18* | *24; 32* | *44; 51* | *135; 210* | | | |
| rotation C₂, **free**: EC / DMC / EMC | 15.0 / 12.5 / 17.3 | 28.4 / 24.9 / 34.0 | 55.8 / 50.1 / 67.8 | 136 / 129 / 169 | 486 / 450 / 589 | 32 / 33 / 33 | 1.38 / 1.43 / 1.40 | 1.10 / 1.15 / 1.13 |
| rotation C₂, **bound**: EC / DMC / EMC | 86.8 / 83.5 / 103 | 175 / 172 / 207 | 340 / 334 / 416 | 869 / 853 / 1050 | 3059 / 3212 / 3724 | 33 / 33 / 33 | 1.42 / 1.46 / 1.44 | 1.14 / 1.15 / 1.15 |
| rotation C₂, all: EC / DMC / EMC | 22.4 / 48.7 / 54.8 | 43.3 / 101 / 114 | 84.4 / 202 / 223 | 202 / 502 / 593 | 714 / 1841 / 2015 | 31 / 33 / 37 | 1.37 / 1.44 / 1.45 | 1.09 / 1.15 / 1.16 |
| rotation C₁, all: EC / DMC / EMC | 85.1 / 231 / 181 | 162 / 559 / 406 | 300 / 1269 / 805 | 689 / 3803 / 2216 | 2243 / 24729 / 9488 | 31 / 38 / 32 | 1.30 / 1.77 / 1.55 | 1.04 / 1.41 / 1.23 |
| 0.3 nm, **free**: EC / DMC / EMC | 31.5 / 34.5 / 40.5 | 57.9 / 64.5 / 75.7 | 107 / 120 / 141 | 242 / 273 / 330 | 735 / 818 / 1005 | 29 / 30 / 30 | 1.25 / 1.26 / 1.28 | 1.01 / 1.02 / 1.03 |
| 0.3 nm, **bound**: EC / DMC / EMC | 61.5 / 64.0 / 73.7 | 118 / 126 / 145 | 233 / 246 / 281 | 577 / 603 / 710 | 1912 / 2146 / 2426 | 32 / 32 / 33 | 1.38 / 1.40 / 1.40 | 1.11 / 1.11 / 1.12 |
| time of the α₂ peak: EC / DMC / EMC | 12.7 / 18.0 / 20.0 | 20.0 / 28.0 / 32.0 | 40.0 / 45.3 / 50.7 | 64.0 / 103 / 103 | 207 / 262 / 294 | – | – | – |
| 0.3 nm: Li⁺ / PF₆⁻ | 78.1 / 51.0 | 154 / 97.7 | 302 / 190 | 752 / 461 | 2550 / 1544 | 33 / 31 | 1.39 / 1.36 | 1.12 / 1.09 |
| neighbours: EC–EC / DMC–DMC / EMC–EMC | 200 / 383 / 387 | 375 / 734 / 759 | 690 / 1480 / 1448 | 1489 / 3270 / 3466 | 4659 / 10458 / 11201 | 29 / 32 / 33 | 1.25 / 1.32 / 1.35 | 1.00 / 1.07 / 1.08 |
| neighbours: EC–DMC / EC–EMC / DMC–EMC | 247 / 276 / 386 | 462 / 511 / 749 | 864 / 961 / 1410 | 1940 / 2131 / 3401 | 5962 / 6819 / 10615 | 30 / 33 / 32 | 1.27 / 1.28 / 1.33 | 1.02 / 1.02 / 1.07 |
| Li⁺ shell: EC / DMC / EMC | 229 / 1171 / 1092 | 425 / 2167 / 2163 | 768 / 4134 / 3630 | 1705 / 9791 / 8244 | 5397 / – / – | 29 / – / – | 1.25 / – / – | 1.00 / – / – |
| Li⁺–PF₆⁻ contact | 158 | 236 | 384 | 701 | 1893 | 23 | 1.00 | 0.76 |
| 1/D: EC / DMC / EMC / Li⁺ / PF₆⁻ | | | | | | 29 / 31 / 31 / 34 / 31 | 1.24 / 1.28 / 1.29 / 1.32 / 1.30 | 1.00 / 1.05 / 1.05 / 1.09 / 1.05 |
| η: reported / best | | | | | | 25.0(1.9) / 29.3(2.6) | 1 | 1 |

Not in the table: Li⁺–DMC and Li⁺–EMC at −20 °C (too few exchanges in 30 ns) and an extrapolation at −5 °C (the contact has fallen only to 0.3). The neighbour cut-offs
(`cuts.json`) lie in shallow minima for EC–EMC and EMC–EMC (g = 0.90, 0.80), so those two life times depend on the cut more than the others.

## 3. The expectations of section 1, by the letter

| | outcome |
|---|---|
| 1 which motion | **Only the Li⁺–PF₆⁻ contact follows the reported η** (s = 1.00(7), E = 23(3) against 25.1(1.6)). All solvent motions fail: s = 1.22 to 1.77. Against the best η (post hoc) it is the reverse: Li⁺–PF₆⁻ fails (0.76), and all displacements, D, neighbours, Li⁺–EC and the C₂ of EC and of free molecules pass (1.00 to 1.15). C₂ of bound and of all DMC and EMC sit at the limit (1.15 to 1.16), C₁ of DMC and EMC fail |
| 2 salt or solvent | **solvent**, at 20 to 25 °C (section 5). Free molecules are slow too, and 1 M salt slows M1 by no more than measured |
| 3 cage | escape is slow, rattling is not: from 45 to −20 °C √MSD at 2 ps falls only from 0.126 to 0.086 nm (EC), the time for 0.3 nm rises 23 times. The ballistic start has the right speed (README). At 25 °C the slope d ln MSD/d ln t has its minimum, 0.40, at 2 to 5 ps and 0.12 to 0.14 nm (dense run) |
| 4 which species | total C₂ time at 25 °C: EC 43, DMC 101, EMC 114 ps, as expected. **But free molecules hardly differ (28, 25, 34) and bound ones neither (175, 172, 207).** The order comes from who sits at a Li⁺: 24 % of the EC, 50 % of the DMC, 45 % of the EMC |
| 5 heterogeneity | expected below 0.3 at 25 °C: missed narrowly (EC 0.32, DMC 0.33, EMC 0.30). −20 °C 0.65 to 0.73, neat EMC 0.18, salt-free solvent 0.19 to 0.21. No peak above 1. The fastest tenth makes 35 % of the squared displacement (Gaussian 28 %). A subset that stays slow over ns exists: DMC and EMC at a Li⁺ (2.2 ns at 25 °C). No sign of freezing |

## 4. Which motion controls the viscosity?

**The solvent molecule leaving the cage of its neighbours and turning in it.** The Li⁺ shells and the break-up of neighbour pairs are too slow to carry the bulk of η. Reasons:

- **Temperature alone does not decide.** Translation, rotation and neighbour exchange of the solvent all slow down together (E = 29 to 34 kJ/mol; exceptions with 37 to 38: C₁ of DMC, C₂ of all EMC).
- **The reported η is the odd one out, not the motions** (E = 25, s = 1.3 for everything). The sister study found by other means that its fit reads too low. With the best η, D·η/T stays constant
  within 8 % from 45 to −5 °C for EC, DMC and EMC, and τ₂(free)·T/η within 14 %. At −20 °C D·η/T is 23 to 30 % higher, which favours about 100 instead of 125 mPa s there. *Not fully independent:* the
  best η comes from the collective motion in the same trajectories.
- **The time scale decides (post hoc).** State of the molecules when half of the slow viscosity has built up (13, 18, 32, 51, 210 ps):

| at that time | 45 °C | 25 °C | 10 °C | −5 °C | −20 °C |
|---|---|---|---|---|---|
| √MSD, EC / EMC (nm) | 0.21 / 0.18 | 0.19 / 0.17 | 0.19 / 0.16 | 0.17 / 0.15 | 0.19 / 0.16 |
| C₂ left, free: EC / DMC | 0.30 / 0.20 | 0.35 / 0.24 | 0.36 / 0.26 | 0.42 / 0.31 | 0.39 / 0.29 |
| C₂ left, bound DMC | 0.56 | 0.60 | 0.61 | 0.65 | 0.65 |
| neighbours still together: EC–EC / DMC–DMC | 0.79 / 0.82 | 0.81 / 0.84 | 0.81 / 0.85 | 0.83 / 0.87 | 0.82 / 0.86 |
| Li⁺ shell still intact: EC / DMC | 0.84 / 0.97 | 0.86 / 0.98 | 0.86 / 0.98 | 0.88 / 0.98 | 0.87 / 0.98 |

  The time changes 16-fold, the state hardly: the stress is half gone once a molecule has moved 0.15 to 0.21 nm, just out of its cage (0.12 to 0.14 nm), and a free one has lost 60 to 80 % of its
  orientation. This is a correlation of times, not a decomposition of the stress; the tail beyond it may still belong to Li⁺ shells.

## 5. Does the salt or the solvent make it slow?

**At 20 to 25 °C the solvent.** M1's solvent is too slow without any salt; the salt adds about the measured factor. **For the cold, where the error grows from 3 to 11 times, there is no
salt-free run, so the question is open there.**

| | M1 | measured |
|---|---|---|
| neat EMC, 25 °C: η too high by (sister study §4.4) | **3.5, at least 2.8** | 1 |
| electrolyte, 25 °C: η too high by (same) | **3.1, at least 2.7** | 1 |
| solvent without salt: D(EC) / D(EMC or DMC), 10⁻⁹ m²/s | 0.33 / 0.27 (EC:EMC 3:7, 20 °C) | 0.89 / 0.90 (EC:EMC 1:1, T not stated, [b]); 1.38 / 1.54 (EC:DMC, 25 °C, [a]) |
| about 1 M salt divides D(EC) / D(EMC or DMC) by | 2.4 / 2.8 (2.7 / 3.1 with the 2.7 K below removed) | 3.3 / 2.7 (1 mol/kg, [a]); 4.5 / 3.8 (LiPF₆:EC:EMC 1:4:4, [b]) |
| with salt, 25 °C: D(EC) / D(DMC) | 0.18 / 0.13 | 0.42 / 0.57 [a] |

- Mixtures and temperatures are not the same, and M1's D has no box-size correction. Without salt "2 to 3 times too slow" is my estimate after allowing for both.
- The two M1 runs at 20 °C differ in the time step (0.5 and 1 fs) and so by 2.7 K in the real temperature; the bracket removes this with E = 30 kJ/mol.
- **What the salt does in M1 (20 °C):** a free molecule in 1 M salt rotates 2.4 to 2.6 times and moves 2.0 times slower than in the salt-free solvent; one at a Li⁺ rotates 16 times and moves 4 times slower.
  At all temperatures bound molecules rotate 6 to 7 times slower than free ones; they need 1.8 (45 °C) to 2.6 times (−20 °C) longer for 0.3 nm.
- Hence the shares: the *general* slowness is a solvent error. The *order of the species* (EC too fast against DMC) comes from the Li⁺ shells, as `velcheck-causes` found from the bound shares.

**What would settle the cold:** the salt-free solvent at −20 and 45 °C, 3 replicas each, D and the η of `velcheck-transport`. If its E is near 30 kJ/mol, the solvent also makes the growing error.
A plan only; nothing was submitted.

## 6. Against measured times

| | measured | M1 |
|---|---|---|
| rotation, free linear carbonate | 1.5(1) ps, DEC in 1 M LiPF₆ [c] | free EMC, 25 °C: C₂ falls to 1/e after about 10 ps, DMC 5 ps |
| rotation, free EC | 1.8 to 1.9(1) ps, 40 °C, LiPF₆/EC [d] | free EC, 25 °C: about 16 ps |
| bound / free | 5.5 [c]; 2.3 [d] | 6 to 7 (integral times) |
| life of a Li⁺–solvent contact | 400 to 1000 ps, a probe molecule or PC with LiTFSI [e] | 25 °C: EC 430, DMC and EMC 2200 ps |

The direction agrees (M1 rotates too slowly), **but this is no number for the error:** the pump-probe signals live only a few ps, energy transfer between equal C=O groups can shorten them (inference), the solvents and
temperatures differ, and in M1 C₂ is far from one exponential (exponent 0.46 to 0.57). I found no measured rotation time of EC, DMC or EMC in this electrolyte, e.g. from NMR relaxation. That would be the best test.

[a] Uchida 2021, Phys. Chem. Chem. Phys. 23, 10875. [b] Su 2019, Energy Environ. Sci. 12, 1249, Table S7, toluene added. [c] Lee 2017, Nat. Commun. 8, 14658, temperature not stated.
[d] Jiang, arXiv:1608.08003. [e] Charnay 2025, ACS Energy Lett. 10, 5885.

## 7. Limits

- One force field, one box size for the temperature series. Times below 2 ps come from one 60 ps run at 25 °C; integral times are not taken from it.
- Bound/free is judged at both ends of an interval only; at long times molecules have exchanged in between, so D of "free" and "bound" molecules is not given.
- The analysis of the times has no independent second code. Speeds, clock and pressure were cross-checked (README), the times only by D, which agrees with the M1 control's own analysis within 5 %.
- Everything marked post hoc rests on the best η of `velcheck-transport`, whose −20 °C value is good to a factor of 1.5.

Scripts: `cuts.py` (cut-offs), `reduce.py` (trajectory → centres and C=O vectors), `motion.py` (correlation functions, one run), `motion_table.py` (this table → `motion.json`).
