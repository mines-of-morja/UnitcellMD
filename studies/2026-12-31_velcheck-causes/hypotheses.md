# Step 2: possible causes and what each one predicts (written and committed before the tests of step 3)

Written by Claude, for the author to check. **Not blind:** the table of step 1 was known, I had estimated by eye that M1's viscosity looks like the
measured curve at about 30 K lower temperature, and I had read the literature values of step 5. No fit and no script of step 3 had run.

**The error to be explained** ("the main error"): η × 2.42(23) at 25 °C, growing to × 4.0 to 4.6 in the cold; σ × 0.48(9); neat EMC η × 2.8(2);
ΔH_vap of EMC and DMC + 12 to 14 kJ/mol; at the same time density within 0.4 % at 1 M, and EC nearly right.

**Verdicts, fixed now.** Each cause is given the size it needs for × 2.42 at 25 °C, and then all its other predictions are read.
*Excluded:* one of them misses a measured row by more than 3 combined standard errors. *Unlikely:* it misses by 2 to 3, or its largest allowed size
explains less than a third of ln 2.42. *Possible:* no conflict, no support of its own. *Supported:* a prediction that the program errors cannot share is met.

Relations used: D ∝ (time)⁻¹, η ∝ time, so D·η is free of any time-scale or common mass error; at fixed volume and temperature
D ∝ m^(−1/2), η ∝ m^(1/2), ν ∝ m^(−1/2); v_rms = (3RT/M)^(1/2).

| # | cause | what moves, by how much | with temperature | what must stay right |
|---|---|---|---|---|
| **Program** | | | | |
| H1 | velocities too low by f, felt by the liquid | the liquid is at f²T: everything reads as at a lower temperature. Density up by α·ΔT (0.09 %/K), ΔH_vap up by only about 0.05 kJ/mol per K | ratio grows on cooling | **nothing** stays right: density and dynamics must give the same ΔT |
| H1b | only the *stored* velocities are too low | T_com wrong by f², every other row unchanged (D uses positions) | none | all of rows 1 to 26, so it cannot be the cause |
| H2 | time axis or step wrong by a = 0.41 | D and σ × 0.41, η × 2.42, **every frequency × 0.41** | **constant factor** | all statics, D·η |
| H2b | 1 fs too long for the bonds | slow modes 3.4 K too warm: D too **high** by 8 to 13 % (ADR 0020), corrected by the lowered target | weak | wrong sign |
| H3 | masses too large by m | m = 5.9 for η × 2.42: v_rms and ν × 0.41 | constant factor | statics (number density) |
| H4 | the slow modes are colder than believed, by any mechanism | as H1 | as H1 | as H1 |
| H5 | thermostat friction on slow modes | adds a constant friction to every molecule; plain OpenMM and NVE arms faster | ratio **shrinks** on cooling, because the liquid's own friction grows | statics |
| H6 | pressure or virial error δP | density by κ_T·δP (about 6·10⁻⁵/bar); transport only through it (D + 25 % for −1.3 % density, T3) | weak | ΔH_vap; NVT runs at the right density stay right |
| H7 | viscosity prefactor or integral wrong by c = 2.42 | η of **every** liquid, water included; D and σ right | constant factor | D, σ; D·η off by c |
| H8 | cut-off, PME, LJ tail | tail on or off: density 1 %, ΔH_vap 0.8 kJ/mol (from −158 bar), D about 20 % | constant | rest |
| H9 | wrong combination rule or 1-4 scaling | rule: unlike pairs, EC as well as EMC; 1-4: conformers only, no pair energy | weak | published EC liquid; energies against other codes |
| H10 | unit or constant error in the parameters | far larger than seen (kcal/kJ = 4.18, radius/diameter = 1.12), all molecules | — | — |
| H11 | analysis of D or σ wrong (unwrapping, fit window, box units) | D and σ off, η right, or the reverse: D·η off against other codes for the same model | constant | statics |
| **Set-up** | | | | |
| H12 | box too small | D −20 to −32 % at 6500 atoms, η and statics unchanged | relative size nearly constant | η: cannot be the cause |
| H13 | runs too short, bad equilibration | 25 and 45 °C right (relaxation 14 to 16 ps in 1 ns runs), cold points wrong; a truncated integral makes η too **low** | only in the cold | warm points |
| H14 | reference or composition wrong (M against mol/kg, vol %, VC) | c would have to be far above 1 M: density then + 0.09 g/cm³ per M; **neat solvents right** | weak | neat EMC, DMC |
| **Physics of the model** | | | | |
| H15 | ion charge scale 0.75 | σ and η with salt; **neat solvents right** | weak | neat rows |
| H16 | torsion barriers, conformers | EMC's flexible ethyl: η(EMC) wrong, **DMC right** (only methyl rotors and a barrier no molecule crosses in ns); ΔH_vap little | grows on cooling | DMC, pair energies |
| H17 | 1.14 charge factor | u_Coul × 1.30: + 3.4 (EMC), + 3.9 (DMC) kJ/mol of the 14 | grows on cooling | pairs too strong in the Coulomb part |
| H18 | missing polarization as such | Li⁺ shell wrong (too little EC), ε too low; no fixed-charge model can then be right for neat DMC or EMC | — | — |
| H19 | LJ terms of the linear carbonates too attractive | DMC and EMC wrong, **EC (other LJ types) nearly right**; DMC and EMC too slow *relative to EC in the same box*; ΔH_vap high | like a colder liquid: energy scale λ, T_eff = T/λ, so the ratio grows on cooling | everything without a linear carbonate |
| H20 | all interactions too strong by one λ | η as at T/λ, ΔH_vap × λ, pairs × λ, with **one** λ for all three | as H19 | EC wrong too |
| H21 | classical nuclei | density ± 1 to 2 %, D and η by about 10 %, for all liquids alike | — | — |

**Tests planned:** (a) temperature shift ΔT(T) that maps M1's η(T) onto the measured curve, and the energy scale λ(T) = T/(T − ΔT), with a check
which of the two is constant; the same from σ; the ΔT that density and ΔH_vap would allow; (b) constant factor against growing factor (χ²);
(c) Arrhenius and VFT; (d) D·η/T per species against measured liquids and against other groups' runs of the same model; (e) D(EC)/D(DMC) in one box.
