# M1's neat DMC: diffusion and viscosity through our whole chain (test 1)

Written by Claude on 2026-12-31, for the author to check. **Prepared, not submitted.** It is test 1 of `../2026-12-31_velcheck-causes/decisive-tests.md`.

## 1. Question
Is M1's high viscosity made by our program or by M1's parameters? Neat DMC is the one liquid where another group published density, heat of vaporization, D *and* viscosity for the same
parameters, from another program (GROMACS). According to PubMed: Wei, Weldon & Wang 2026, [10.1021/acs.jctc.6c00942](https://doi.org/10.1021/acs.jctc.6c00942), Tables 1 and 2.
No new parameter, no fit.

## 2. Expectation, written before the run
| | Wei et al. (OPLS-AA, CM1A) | measured | what I expect here |
|---|---|---|---|
| D with finite-size correction, 10⁻⁹ m²/s | 0.75(3) | 2.48 (Uchida & Kiyobayashi 2021) | 0.65 to 0.75 |
| viscosity, mPa s | 1.37(30) | 0.57 (same) | 1.3 to 2.3 (see the change below) |
| ΔH_vap, kJ/mol | 51.61(4) | 38.02 (Kozlova 2008) | 51.4, already there from cohesion step 2 (preliminary) |
| density, g/cm³ | 1.0780(3) | 1.0633 (Pereiro 2004) | 1.0926, already there from step 2 (preliminary) |

**Known before the run:** our DMC is 1.35 % denser than theirs. Wang & Wu's LAMMPS value, 1.087, is close to ours. The reason is not known; Wei's main text was not checked for the
cut-off and the tail correction. A denser liquid is slower, so D may come out low for that reason alone. Section 4 says how this is read.

**Change on 2026-12-31, 23:50, before any run: another viscosity estimator.** The plan used V-1's Green-Kubo analysis. `velcheck-transport` showed that it reads 10 to 60 % too low, and a second code agrees.
The viscosity now comes from the motion of the molecule centres in the same NVT runs that give D; the Green-Kubo runs are gone and the NVT runs are 5 instead of 3 ns long. The outside value stays
1.37(30). The upper end of my expectation rises from 1.8 to 2.3, because the same change raised neat EMC from 1.8 to 2.3. How Wei et al. evaluated their stress was not checked for the same weakness.

## 3. Set-up
The protocol is that of the M1 control (`../2026-12-21_gruber-m1-control-A1`, whose code is imported), with neat DMC in the box.

| stage | what |
|---|---|
| start | 500 molecules from the finished density run of cohesion step 2 (`dmc_m1`, 25 °C), scaled to its mean volume of 0.5 to 2 ns; 20 ps for the thermostat target of ADR 0020 |
| nvt | 3 × 5 ns, NVT, Nosé-Hoover 0.1 ps, 1 fs, a frame with velocities every 1 ps; first 0.5 ns left out |

PME 10⁻⁵, cut-off 1.4 nm, tail correction, all bonds flexible. D: `ucmd_analysis.transport.diffusion`, plus Yeh-Hummer with this run's viscosity. One box size.

**Viscosity:** `from_transport/centres.py` and `transverse.py`, unchanged copies from commit 8457f82 of `claude/velcheck-transport`: the growth of the transverse displacement of the molecule centres at the
smallest box vectors, extrapolated to k = 0 (mean of its two forms, half their distance added to the error). No pressure tensor enters. Window 20 to 100 ps, check window 40 to 200 ps, fixed now from six
neat-EMC runs (3.3 ns in all): 2.35 at 5 to 30 ps, 2.6 at 10 to 60, 2.9 at 20 to 100, 3.2(5) at 40 to 200. Early windows read low, late ones are noisy.

## 4. Readings, fixed before the run
A run whose molecule centres miss 298.15 K by more than ADR 0020 allows does not enter. All three runs of D must enter. "Agrees" = within 3 combined standard errors.

| | D | viscosity | meaning |
|---|---|---|---|
| **A** | agrees | agrees | our program gives the outside dynamics of a liquid that carries the main error; the error is the model's |
| **B** | differs | any | our program or package is suspect until explained |
| **C** | agrees | differs | one of the two ways to the viscosity is suspect: ours (motion of the centres) or theirs |
| none | | only a lower bound: the check window is higher by more than 2 of its standard errors | no reading |

- **Density:** if B comes out, D is first compared at the outside density, 1.078. The exponent d ln D / d ln ρ comes from arm `rho098` of `../2026-12-31_m1-dmc-sensitivity`, not from a guess. B stands
  only if D misses there too. Both numbers are reported.
- ΔH_vap (step 2's official result): outside ± 1 kJ/mol (band T7) with D inside means that the ΔH_vap protocol is suspect, not the dynamics.
- **Expected errors**, scaled from the EMC runs with the length: viscosity 5 % (7 % in the check window), D about 1 to 2 %.
- **What it can see:** about 13 % in D. In the viscosity only about 70 %, because the outside value has an error of 22 %. So C is a weak test.

## 5. Commands
About **2.7 GPU h**, estimated from the logs of the M1 control (0.18 GPU h per ns at 6000 atoms), and about 2 GB of disk. A run of 3 × 3 ns would cost 1.6 GPU h and give 7 to 9 % in the viscosity. From the UnitcellMD root; the queue tag is `gpu-hip-mixed`.
```
python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed --as SESSION \
    --title "M1 neat DMC, D and viscosity (about 2.7 GPU h)" -- bash CHECKOUT/studies/2026-12-31_m1-neat-dmc/run.sh 1 m1 all
```
`CHECKOUT` is this branch's folder. `start` or `nvt` in place of `all` runs one stage. Stopped runs continue from their checkpoint. Data go to
`~/ucmd-runs/2026-12-31_m1-neat-dmc/m1` (`NEAT_DMC_DATA` changes the folder above). Then:
```
HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python CHECKOUT/studies/2026-12-31_m1-neat-dmc/analyze.py --step2 RESULT_OF_STEP_2.json
```

## 6. Checked before submission
- `pipeline.py plan.toml m1 dry` prints all four inputs with their seeds. `test_neat_dmc.py`: a known viscosity and a known D come back from synthetic data, a run 5 K too warm is refused, every
  reading comes out as in section 4, the inputs have the control's settings.
- `diffusion_run` on V-1's three neat-EMC runs gives 3.978, 3.907 and 3.972·10⁻¹⁰ m²/s, the published values, and all three pass the temperature check. The whole analysis on the same runs gives 2.8(4) mPa s;
  `velcheck-transport` has 2.6(2) from them with an earlier window.
- The package was built from the real step 2 run: 500 molecules, neutral, 1.0926 g/cm³.
- The whole chain ran for 6 steps per run on the CPU. **This shows that the stages fit together, nothing about physics or the GPU container.**

## 7. Not covered
Ions, mixtures, other temperatures. An error inside LigParGen, which both groups used. The outside program's settings beyond what section 2 says.
