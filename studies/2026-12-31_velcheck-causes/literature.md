# Step 5: do other groups see the same error? (2026-12-31)

Written by Claude, for the author to check. All values were read in the paper or its SI by me; "in part" = only the named sections or tables.
× = model / experiment for η. Our numbers: rows 14 to 20 of `pattern.md`. References at the end.

## A. The same parameters (LigParGen, 1.14·CM1A), other codes

| source | code, set-up | quantity | theirs | ours |
|---|---|---|---|---|
| Wang & Wu 2026, SI Tables 12, 13 | LAMMPS, own packages and analysis, 1 fs, 1.2 nm | neat **EMC**, D (10⁻⁹ m²/s) | **0.414** | **0.395(2)**; plain OpenMM 0.402 |
| | | neat EMC, DMC, density | 1.0358, 1.0870 | + 2.8, + 2.3 % → 1.035, 1.088 |
| | | neat DMC, D | 0.602 (experiment 2.60) | not run |
| Wei, Weldon & Wang 2026 ᵖ [1] | GROMACS, 0.5 fs, 500 molecules | neat **DMC**, ΔH_vap (kJ/mol) | **51.61** (37.75) | **50.23**, a lower bound (38.02) |
| | | neat DMC, η (mPa s) | 1.37(30) against 0.55: **× 2.5** | not run; EMC × 2.8(2) |
| | | neat DMC, D | 0.75(3) against 2.6 | — |
| arXiv 2609.02824 | LAMMPS, EC and EMC, ζ = 0.8, 1 M, single 10 ns runs | σ of EC:EMC 3:7 (mS/cm) | 3.22(24) against 9 to 9.5: **÷ 3** | 2.6 to 4.4 at 20 °C, ζ = 0.75, against 8.4 |
| | | order of EC and EMC | EC electrolyte conducts too well relative to EC:EMC | EC too fast relative to DMC, EMC |

**The same three signs in three independent codes:** cohesion, diffusion, conductivity. For D(EMC) the agreement is 5 %, with nothing shared but the
parameters: not the builder, not the engine, not the analysis. A finite-size correction is not mentioned there, and I did not compare the box sizes.

## B. The same kind of model (fixed charges, OPLS form), other or unclear parameters

| source | parameters | finding |
|---|---|---|
| ByteFF-Pol, arXiv 2508.08575 (main text) | "OPLS-AA", charge source not stated | electrolytes: density error 1.8 %, viscosity **163 % too high** on average (91 points), conductivity 86 % off, too low; ΔH_vap 15 % over 96 liquids |
| Dajnowicz 2022 | OPLS4 | viscosity of all neat carbonates too high, diffusion too low (273 to 353 K) |
| Smith & Sega 2025 | published OPLS topologies, M1's EC among them | η: DEC **× 1.9**, EC (39 °C) × 1.8, ethyl acetate × 1.5, methyl acetate × 1.1 |
| Maiti 2023 (in part) | OPLS-AA, EC:EMC | σ almost ten times too low with full ion charges, still too low with ζ = 0.8; a polarizable model agrees |
| Ringsby 2021 | OPLS from Maestro, ζ = 0.8, 1 M EC:EMC, −20 to 25 °C | σ low but "within acceptable margins"; **EMC faster than EC**, the right order |
| Hou 2021 | ester LJ types with RESP charges, 1.2 M EC:EMC | D too low, "fair agreement" with the trends; they state that ζ = 0.8 brings D and σ to experiment |
| Wang & Wu 2026 | OPLS LJ terms, RESP charges | neat DMC D 1.03, EMC 0.55: better than CM1A, still × 2.5 too slow for DMC; EC far too slow (0.06 against 0.80) |

## C. Models that get the neat linear carbonates right

| source | model | neat DMC |
|---|---|---|
| Luo 2023 ᵖ [2] | TraPPE-UA, **fixed charges**, 303 K | D 2.59 (2.60), η 0.603 (0.59) |
| [1] ᵖ | AFM, **fixed charges** | ΔH_vap 36.5 (37.75), η 0.59(6) (0.55), D 2.31(5) (2.6) |
| [1] ᵖ | GAFF2; GROMOS 54A7 | ΔH_vap 44.7; 53.4; η × 1.7; × 2.2 |
| Borodin 2009 | polarizable APPLE&P, 298 K | η 0.47 (0.59), D 2.54 (2.6 at 303 K) |

ᵖ According to PubMed. [1] [10.1021/acs.jctc.6c00942](https://doi.org/10.1021/acs.jctc.6c00942); [2] [10.1021/acs.jpcb.2c06993](https://doi.org/10.1021/acs.jpcb.2c06993).

## Reading
1. **Same parameters, same error; other parameters, smaller or no error.** This speaks for the parameters and against our program, and it is the
   strongest evidence of this study, because it needs none of our software.
2. The factor of 2 to 3 is typical of LigParGen linear carbonates. It is not a law for fixed charges: two such models get DMC right (table C).
3. Not everybody agrees by the same amount. Ringsby and Hou get closer to experiment with OPLS-type models, but with other solvent parameters. **Nobody I
   found gets the right viscosity or conductivity with the parameters we use.** I may have missed a paper; this was not a systematic review.

**What this cannot show**
- An error inside LigParGen itself, or in our choice of it, would be shared by all of table A.
- Nobody published M1 as a whole (EC from Caleman, DMC, EMC and VC from LigParGen, ζ = 0.75, four solvents). η of the *electrolyte* has no direct outside twin.
- Errors below about 5 to 10 % in D, the spread of the comparison.

**References not linked above.** Wang & Wu, npj Comput. Mater. 12, 248 (2026). Dajnowicz et al., J. Phys. Chem. B 126, 6271 (2022). Smith & Sega (2025),
10.1063/5.0251585. Maiti et al., Phys. Chem. Chem. Phys. 25, 20350 (2023). Ringsby et al., J. Electrochem. Soc. 168, 080501 (2021). Hou et al.,
Chem. Sci. 12, 14740 (2021). Borodin & Smith, J. Phys. Chem. B 113, 1763 (2009). Uchida et al., Phys. Chem. Chem. Phys. 23, 10875 (2021).
Su et al., Energy Environ. Sci. 12, 1249 (2019).
