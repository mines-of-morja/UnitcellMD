# Second look at the claims that carry the answer (2026-12-31, evening)

Written by Claude, for the author to check. Scripts: `claims.py`, `li_shell.py`, `dmc_models.py`, each with its JSON. It **corrects two readings** of
`verdicts.md`: the reversed order is mostly a Li⁺-shell error, and the charges matter as much as the Lennard-Jones terms.

## (a) The outside values, read again at the source

| | Wang & Wu 2026 | Wei, Weldon & Wang 2026 ᵖ [1] | M1 |
|---|---|---|---|
| charges | 1.14·CM1A "from LigParGen server"; LJ and bonded terms OPLS-AA | "LigParGen server using the 1.14CM1A-LBCC method", LJ OPLS-AA | LigParGen, 1.14·CM1A-LBCC, same LJ values (their Fig. 2 against our package) |
| temperature | not printed next to the tables; 25 °C assumed for EMC and DMC | 298.15 K, printed | 298.15 K |
| program, step | LAMMPS, 1 fs, C-H bonds fixed (SHAKE), cut-off 1.2 nm, 10 ns analysed | GROMACS, 0.5 fs, 500 molecules, η from at least 5 runs of 20 ns | our engine, 1 fs, all bonds flexible, 1.4 nm |
| finite-size correction of D | none mentioned; box size not given | included | V-1, neat EMC: not included in 3.95 |
| values | D(EMC) 0.4137, D(DMC) 0.6016·10⁻⁹ m²/s | DMC: η 1.37(30), D 0.75(3), ΔH_vap 51.61(4), density 1078 | D(EMC) 0.395(2), ΔH_vap(DMC) ≥ 50.23, density + 2.3 % |

**Confirmed**, with two limits: the 5 % agreement for EMC assumes 25 °C and a similar box, and the outside η has an error of 22 %.
The same paper [1] has a check on the kind of error: with the same recipe THF comes out right (ΔH_vap 32.9 against about 33, η 0.55 against 0.46), while dimethylamine is 49 % too
cohesive and diffuses five times too slowly. So LigParGen is not wrong for every molecule, and where it is too cohesive it is too slow.

ᵖ According to PubMed, [10.1021/acs.jctc.6c00942](https://doi.org/10.1021/acs.jctc.6c00942).

## (b) The order EC / DMC: real, but mostly made by the Li⁺ shell

- **Not explained by composition.** M1's box has x_EC 0.367 and 11.6 solvent molecules per Li⁺, the measured liquid 0.355 and 11.2. At all six measured x_EC with
  salt the ratio is 0.74 to 0.86, without salt 0.89 to 0.90, and EC / EMC is 0.83 and 0.99 (Su 2019). None is above 1; M1 has 1.36. EMC and VC in M1's box
  remain a difference nobody measured.
- **The Li⁺ shell explains more than half.** In M1 22 % of the EC and 49 % of the DMC sit at a Li⁺ (EC 0.94, DMC 1.93, EMC 1.43 per Li⁺). Measured by Raman: 43 % and
  25 %. Molecules at Li⁺ move slowly, so M1 slows the wrong solvent. A two-state estimate gives 1.09 for M1's *free* molecules, and 0.91 with the measured shares:
  about 55 to 65 % of the reversal (on a log scale) is the shell, the rest the free molecules. The estimate is crude; on the measured liquid it misses the
  salt-free ratio by up to 13 %.
- **What stays:** no global program error can do this. **What I withdraw:** the order is not good evidence that DMC attracts DMC too strongly. M1's free DMC is only about
  1.2 to 1.3 times slower relative to EC than measured.
- **New:** compared with the measured EC:DMC electrolyte, M1 is slow by × 2.1 (EC), 2.5 (Li⁺, PF₆⁻) and 3.7 (DMC).

## (c) The slope of viscosity against cohesion

ln(η/η_exp) = 0.061(10) per kJ/mol. Each model left out once: 0.057 (OPLS-AA), 0.057 (GAFF2), 0.065 (GROMOS), 0.063 (AFM). So it does not hang on GROMOS or OPLS-AA. Single
models: 0.066, 0.072, 0.050; our EMC 0.072. **Limits:** all points except AFM lie 7 to 16 kJ/mol too high, so it says how bad models behave, not what happens near the right
value; AFM's density is 4 % too low, which makes a liquid faster by itself; four models of one molecule from one group.

## (d) What the fixed-charge models that get DMC right do differently

All energies per DMC molecule, on the *same* stored frames of M1's neat DMC (1.087 g/cm³), in kJ/mol. M1 reproduces cohesion step 0 (−32.34, −16.71).

| model | σ (nm) / ε (kJ/mol): C, O=, O, CH₃ (H) | charges: C, O=, O, CH₃ carbon, each H | LJ | Coulomb | −u + RT | D, 10⁻⁹ m²/s | η, mPa s |
|---|---|---|---|---|---|---|---|
| **M1** | 0.355/0.293, 0.296/0.879, 0.290/0.586, 0.350/0.276 (0.250/0.126) | +0.59, −0.53, −0.33, −0.02, **+0.106** | −32.4 | −16.6 | **51.5** | 0.60 to 0.75 | 1.37(30) |
| M1's LJ, RESP charges (Wang & Wu) | as M1 | +1.07, −0.66, −0.47, +0.06, +0.066 | −32.4 | −10.9 | 45.7 | 1.03 | — |
| GAFF2 (LJ only) | 0.332/0.413, 0.305/0.612, 0.316/0.304, 0.340/0.451 (0.242/0.087) | not printed | −30.0 | — | 44.7 (own liquid) | 1.34 | 0.91(13) |
| **TraPPE-UA** (Luo 2023) | 0.382/0.333, 0.305/0.657, 0.280/0.457, 0.375/0.815 (none) | +0.93, −0.61, −0.45, +0.29, **no H** | −27.2 | −9.4 | **39.0** | 2.59 (303 K) | 0.60 (303 K) |
| measured | | | | | 38.0 | 2.48 | 0.55 to 0.57 |

1. **The faster a model is, the less cohesive it is on the same structure**, and the one that is right in D and η also has about the right cohesion.
2. **Both terms are too strong in M1, compared with TraPPE-UA: Coulomb by 7.3, LJ by 5.1 kJ/mol.** This corrects "the energy sits in the LJ terms": 66 % does, but not 66 % of the *excess*.
3. **The charge on the methyl hydrogens is the largest single item.** M1 puts +0.106 on each of six exposed H atoms. With each methyl's charge moved to its
   carbon (a diagnostic) the Coulomb part falls from −16.6 to −10.8, although the molecule's dipole gets *larger* (1.22 against 0.88 D). RESP charges, with
   +0.066 per H, do nearly the same. The factor 1.14 alone gives 3.9.
4. **The sum of C₆ alone misleads:** TraPPE's is 23 % larger than M1's (0.133 against 0.108 kJ/mol nm⁶), but its repulsion C₁₂ is 2.6 times as large.
5. **Conformers:** the cis-trans gap is 28.6 kJ/mol in M1, 11.8 by Luo's DFT, 12.9 by our QM. TraPPE's torsion terms are in an SI I could not get.
6. **AFM** (Wei et al.): charges and repulsion fitted to QM forces in the liquid, damped C₆ and C₈ only between heavy atoms, exponential repulsion. Its
   numbers are in an SI that could not be downloaded, so it is not in the table.

**Limits:** the frames are M1's own, so every other model looks a little less cohesive than in a liquid of its own (cohesion step 2 measures this for two charge sets).
TraPPE's 39.0 is my estimate, not a published ΔH_vap. Nothing here is a proposal to take TraPPE's or RESP values: it tells which terms to test.

## What this changes in the answer
M1 is too viscous because its solvent molecules hold together too strongly; the program is not the cause. The excess of about 12 to 14 kJ/mol has **two parts of similar size**: charges
that sit too far out, on the hydrogens, and Lennard-Jones terms that are too attractive. A separate third error, too little EC at Li⁺, slows DMC and EMC in the electrolyte.
How much each part does to the viscosity is not known. That is what `studies/2026-12-31_m1-neat-dmc` (test 1) and `studies/2026-12-31_m1-dmc-sensitivity` (test 2) are for.
