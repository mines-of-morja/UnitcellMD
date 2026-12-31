# Which motion is too slow? (second part of the velocity check)

Written by Claude, for the author to check. Section 1 was committed before any of these times was computed. Known before: the viscosities and
diffusion coefficients of the M1 control, and the verdicts of the sister study `velcheck-causes` (M1 behaves like the measured liquid about 31 K
colder; D(EC)/D(DMC) reversed).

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
