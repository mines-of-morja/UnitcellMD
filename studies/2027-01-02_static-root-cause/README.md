# 2027-01-02 — What fails first? A chain of tests without new dynamics

Asked by the author on 2027-01-02: not run, see it is wrong, run again, but a logical chain of what fails, and ways to fix it; bugs included.
Written by Claude (`claude-opus-5-6`), for the author to check. The tests here were **not** pre-registered: they are an analysis of stored data.

## 1. Answer

1. **M1 fails on a single molecule, before any dynamics.** The LigParGen charges of EMC and DMC miss the quantum-chemical potential by 45 %, and the field is
   20 to 24 % too strong. M1's EC has published OPLS charges and hits it (factor 0.98). ADR 0014 replaced LigParGen for EC in November, never for EMC and DMC.
2. **That is about half of the excess cohesion.** The other half stays with every charge set tried, in R0 too. Its place is not located yet.
3. **Cohesion sets the viscosity.** Every kJ/mol too much makes EMC about 10 % slower. This one number covers M1, R0 and R1's charges on M1's LJ.
4. **A program error is not needed and was not found as the cause.** Points 1 and 2 use numpy and stored QM, not our engine.

## 2. The chain

Each link needs the one above it. The first "no" is where to repair.

| link | test | M1 | R0 | R1 | source |
|---|---|---|---|---|---|
| 0 program | velocities, clock, forces, other codes with the same parameters | **yes**: speeds 0.9999, LAMMPS D(EMC) 0.414 against 0.395 | thermostat was wrong, prototype passes | as R0 | #203, #202 |
| 1a one molecule: charges | potential against QM | **no** for EMC, DMC; yes for EC | charges alone yes; with its own Drude particles weakened to 0.80–0.86 | the same, 0.69–0.74 | here, #197, #199 |
| 1b one molecule: shape | conformer gaps, limit 4.2 kJ/mol | **no**, 15.7 | **no**, 12.9 | **no**, 11.6 | #197 |
| 2 two molecules | 12 contact pairs against SAPT2+ | EMC **no** (1.15), DMC 1.19 | yes, 0.94 | EMC yes, DMC **no**, 0.87 | D3, set B, #197 |
| 3 many molecules, no motion | ΔH_vap, limit ±1 kJ/mol | **no**, +14.3 / +13.4 | **no**, +6.9 (EMC) | no liquid run yet | #198, §4 |
| 4 motion | neat EMC η against 0.65 mPa·s | × 3.5 | × 1.8 to 2.1 | – | #203, #202 |
| 5 electrolyte | 1 M, 25 °C, η | × 3.1 | – | – | #203 |

M1's liquids and electrolyte could not come out right, and more of them cannot tell why.

## 3. Method

`static_chain.py` (numpy; 20 s) on stored data: QM potentials (`tools/qm/results`), the SAPT2+ pairs of D3 and set B, and M1's stored liquid frames of cohesion step 0.
`d3_c6.py` takes C₆ and C₈ from D3. Three parameter sets for EMC and DMC:
- **M1**;
- **QM charges on M1's LJ** (R1's q′ without Drude particles; "B2" of cohesion step 2);
- **typed like EC**: the published OPLS-AA charges and LJ types that M1 already uses for EC. Nothing is fitted.

Checks: M1's 24 stored pair energies are repeated within 10⁻⁶ kJ/mol, R1's potentials as in #197, and ΔH_vap at fixed structure within 0.15 kJ/mol of step 0.

    docker run --rm -v ~/ucmd-runs:/r:ro -v $PWD:/s --user $(id -u):$(id -g) -e HOME=/tmp --entrypoint python ucmd-psi4:1.9.1-d3 -I /s/d3_c6.py /r /s/d3.json
    python static_chain.py --packages <#197's study>/local/packages --root <UnitcellMD> --frames <cohesion step 0>/local/frames --runs ~/ucmd-runs --d3 d3.json --out result.json

## 4. Results

**One and two molecules.** Potential: RMS error in 10⁻³ a.u. and factor to QM. Pairs: model minus SAPT2+ in kJ/mol, and the ratio.

| | EMC potential | DMC potential | EMC pairs | DMC pairs |
|---|---|---|---|---|
| M1 | 5.69, 1.24 | 5.87, 1.20 | −1.40 ± 0.47, 1.15 | −1.55 ± 0.82, 1.19 |
| QM charges on M1's LJ | 2.18, 0.97 | 2.59, 0.92 | +0.27 ± 0.46, 0.97 | +0.40 ± 0.36, 0.95 |
| typed like EC | 3.97, 0.93 | 4.61, 0.90 | +0.41 ± 0.47, 0.96 | +0.43 ± 0.47, 0.95 |

M1's EC: 2.99, 0.98.

**The liquid at M1's structure**, ΔH_vap minus target in kJ/mol (EMC 40.35 derived, DMC 38.02 measured). "Own liquid" is #198.

| | EMC fixed | EMC own liquid | DMC fixed | DMC own liquid |
|---|---|---|---|---|
| M1 | +14.5 | +14.25 | +13.4 | +13.35 |
| QM charges on M1's LJ | +7.5 | **+5.69** | +5.1 | **+3.50** |
| typed like EC | +6.5 | not run | +5.9 | not run |

**The second half.** What is known about the 5.7 (EMC) and 3.5 kJ/mol (DMC) that remain with QM charges:

| candidate | EMC | DMC | source |
|---|---|---|---|
| repulsive three-body dispersion, missing in every model here | 1.3 ± 0.2 | 0.9 ± 0.2 | ATM model, BW-3 plan |
| LJ attraction beyond contact, against D3 dispersion | 0.6 | 1.3 | here |
| contact pairs | not resolved, ± 2 | not resolved, ± 2 | 12 pairs are too few |

- **My first guess was wrong.** M1's LJ has 1.56 (EMC) and 1.62 (DMC) times the C₆ of D3, and I expected this to be the cause. D3's C₈ term makes up most of it, and beyond
  contact only 0.6 to 1.3 kJ/mol are left. D3 gives 0.94 and 0.91 of SAPT2+'s dispersion on the contact pairs, and exchange beyond contact is neglected.
- All sets with the OPLS LJ have this remainder. TraPPE-UA and AFM, with other repulsion, get neat DMC right with fixed charges (#203, `literature.md`).

**Cohesion against speed, neat EMC.**

| change | cohesion, kJ/mol | speed | per kJ/mol |
|---|---|---|---|
| M1 → QM charges | −8.6 | D × 2.81 | 12 % |
| M1 → R0 | −7.3 | D × 2.26 | 11 % |
| R0 → measured | −6.9 | η ÷ 1.8 to 2.1 | 9 to 11 % |
| M1 → measured | −14.3 | η ÷ 3.5 to 4.1 | 9 to 10 % |

R0's ΔH_vap, 47.3, is new: gas −86.09 (ADR 0032) and liquid −130.89 kJ/mol (#202) + RT. The two runs differ in protocol, so BW-1's own value may move it by about 1 kJ/mol (estimate).
**So a viscosity within 20 % needs a cohesion within about 2 kJ/mol.** This is a correlation over few models, not a law.

**The ladder's finished part** (#202; `m1_lj` has 2 of 5 ns): of the step from M1 to R0 in ln D the LJ factor makes 0.00 ± 0.04, the charges 0.58 ± 0.03 and the Drude particles 0.42 ± 0.02.
The Drude particles *weaken* R0's molecules (link 1a), so their share is probably not the physics of polarization but again less attraction (inference).

**Torsions.** EMC's C–O–C–O term has V₁ = 4.669 kcal/mol, which to my knowledge is OPLS's value for alkyl esters, used here for a carbonate. It is wrong against QM, but it cannot make DMC slow:
the barrier is about 40 kJ/mol in QM and 54 in M1, and neither is crossed in nanoseconds.

## 5. Bugs: what was found

| found | effect | state |
|---|---|---|
| viscosity estimator of V-1 | reads 10 % (45 °C) to 60 % (−20 °C) too low: it *hid* part of M1's error | other method in #203 |
| thermostat of the Drude runs | R0's molecule centres 5 to 6 K too warm | prototype passes, #202 |
| R1's charge recipe counts a molecule's own polarization twice | 69 to 87 % of the QM potential left | open decision, #199 |
| mixed typing in M1 | see §1 | new here |

A constant error of 5 to 10 % could still hide in the program. An error in the ion terms would show only in an electrolyte, which no other code has checked.

## 6. Ways to fix it, in the order of the chain

| step | what | cost | decides |
|---|---|---|---|
| 1 | **R1's charges**: option C of #199 (a molecule's charges do not act on its own Drude particles). Recommended there on QM grounds only | spec change + study | link 1a |
| 2 | **BW-3**: 48 DMC and 24 EMC pairs, then trimers | about 62 h CPU, in the queue | where the second half sits; gives the data for step 3 |
| 3 | **LJ of the linear carbonates from these pairs**, three-body term counted | CPU; needs a plan | links 2 and 3 |
| 4 | QM torsions (R1-t) | CPU | link 1b |
| 5 | this script and cohesion step 0 on the new set | minutes | stop or go |
| 6 | short NPT for density and ΔH_vap; viscosity only if the excess is below 2 kJ/mol | 0.5 GPU h (fixed charge) per solvent | links 3, 4 |
| 7 | Li⁺ terms, then one electrolyte point | days | link 5 |

**Not a full fix:** typing EMC and DMC like EC. It repairs links 1a and 2 without any fit, but leaves about 6 kJ/mol.
**The ions are a second chain.** In the gas phase Li⁺ prefers EC over EMC by 1.24 in M1 and 6.24 kcal/mol in QM. It starts at link 2 with ion pairs, and needs steps 1 to 3 first.

**Proposed rule** (the author decides): no model enters a liquid run for evaluation before links 1 and 2 pass, and no electrolyte before link 3. The gates of
`forcefield-iteration.md` §4 say almost this, but M1 and R0 went on as controls without having passed them.

## 7. Limits

- 12 pairs per solvent. The pair errors are about 5 % of the energy, which is 2 kJ/mol in ΔH_vap. SAPT2+/aug-cc-pVDZ may itself bind up to 8 % too weakly.
- The frames are M1's. Another model looks less cohesive there than in its own liquid (#198: by 1.7 to 2.1 kJ/mol).
- EMC's target is derived from vapour pressures, not measured by calorimetry.
- D, not η, was measured for R1's charges on M1's LJ.
