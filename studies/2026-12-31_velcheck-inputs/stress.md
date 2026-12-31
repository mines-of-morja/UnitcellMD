# Part 3 in detail: the shear stress split by force and by pair

Written by Claude, for the author to check. Question and conditions: README.md, section 2, fixed before the first number.

**The parts add up** (E12, E13): on 5 frames at three temperatures the split stress equals the logged tensor within 1.7 bar (0.8 % of the shear rms of about 210 bar); the sum of the parts equals the
total to rounding. **E14:** slow η from the frames 4.1(5), 4.3(1.4), 35.9(2.8) mPa s at 45, 25, −20 °C; from the log 4.18(27), 5.19(61), 33.1(2.8). It passes at 45 and 25 °C and for EMC, and **fails by
the letter at −20 °C** (+2.8(9), 8 %). The same quantity taken from all points of the log is −0.07, so I read this as noise of the 1 ps frames; that is inference.
With the 0 to 1 ps part the totals are 5.0, 6.1 and 1.8 (EMC) mPa s against the project's 4.5(5), 6.9(6) and 1.80(13). At −20 °C the cut at 81 ps keeps 34 of 50 mPa s; twice the cut gives the same shares.

The frames alone were too noisy (seen on the first runs), so the table uses the logged stress as the second factor. **This estimator was chosen after the first look**; the frames-only shares are in `shares.json` and differ by at most 1.7 errors for LJ.

| share of the slow η, (error over runs in the last digits) | 45 °C, 6 runs | 25 °C, 5 runs | −20 °C, 6 runs | neat EMC 25 °C, 3 runs |
|---|---|---|---|---|
| **Lennard-Jones between molecules** | 0.13(10) | 0.14(8) | 0.70(15) | 0.33(18) |
| of it r⁻¹² (repulsion) / r⁻⁶ (attraction) | 1.30(12) / −1.18(7) | 1.13(37) / −0.98(30) | 1.28(14) / −0.58(7) | 2.07(65) / −1.74(48) |
| **electrostatics between molecules** | 0.86(10) | 0.86(8) | 0.30(15) | 0.68(17) |
| kinetic | 0.01 | 0.00 | 0.00 | −0.01(1) |
| intramolecular | 0 by construction | 0 | 0 | 0 |
| pairs linear-linear: LJ / electrostatics | 0.36(8) / −0.21(7) | 0.39(12) / −0.10(11) | 0.36(7) / 0.04(6) | as above |
| pairs EC-linear, all | 0.26(19) | 0.03(21) | 0.12(7) | - |
| pairs EC-EC, all | 0.04(7) | 0.05(10) | 0.02(7) | - |
| pairs ion-linear, all | 0.43(21) | 0.28(43) | 0.11(15) | - |
| pairs ion-EC, all | −0.17(22) | 0.16(21) | 0.20(8) | - |
| pairs ion-ion, all | 0.29(25) | 0.19(31) | 0.14(8) | - |
| (a) LJ, pairs with a linear molecule | 0.09(30) | 0.25(30) | 0.71(19) | - |
| (b) electrostatics, and LJ with an ion | 0.54(11) | 0.47(12) | 0.44(10) | - |
| (c) everything with an ion | 0.54(18) | 0.63(8) | 0.46(12) | - |

**The four conditions of section 2, by the letter.** (a) is met at 45 and 25 °C by the central value only (1.4 and 0.8 errors), not at −20 °C. (b) is met at 45 °C by the central value only.
(c) is not met: that LJ share rises on cooling (+0.62(36)) and the ions' does not grow (−0.09(22)). (d) is met at 45 °C (linear-linear 0.15(10) against 0.49), not at 25 and −20 °C.
E16: electrostatics carries 0.68(17) in neat EMC, above half by 1.1 errors; the three runs scatter from 0.29 to 0.92.

**Do the shares change with temperature?** LJ against electrostatics does: LJ + 0.57(18) from 45 to −20 °C, 3.1 errors. One −20 °C run (`s1a`, the most viscous) gives 1.54 and the other five 0.49 to 0.60;
without it the share is 0.55 and the trend stays. The shares of the species pairs do not change within their errors.
