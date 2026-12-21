# 2026-12-21 — D2: which energy term carries M1's EMC over-cohesion?

Diagnostic D2 of [forcefield-diagnosis-2026-12-21.md](../../docs/research/forcefield-diagnosis-2026-12-21.md) (#105).
The author gave the go-ahead on 2026-12-21: "go ahead … rather make more first principle computations". This README,
the script and its test were written before the computation. CPU only, about half an hour; no queue job (the queue
is down that day).

## Question

M1's pure EMC has ΔH_vap = 53.17 ± 0.04 kJ/mol, against SC-7's target of 40.5 ± 1.0, about 12.7 kJ/mol too
cohesive (SC-7 step 0). Two questions:
- How do the Coulomb and the LJ parts share the intermolecular energy?
- How much of the excess does LigParGen's charge factor 1.14 carry?

Nothing is fitted. The numbers feed D3, the comparison with QM pair energies.

## Method (`cohesion_terms.py`, test `test_cohesion_terms.py`)

**Frames:** from V-1's three EMC runs (`emc_s{1,2,3}a`, NVT at the SC-1 volume, T_com = 298 K): 11 frames each, at
100, 150, …, 600 ps.

**Energy split:** per frame, E_inter,term = E_liquid,term − Σ_molecules E_molecule-alone,term.
- **Liquid:** oracle `molecular_system` with PME 10⁻⁵ and LJ truncated at 1.4 nm, as in the runs. The analytic LJ tail
  is added to the LJ part.
- **Molecule alone:** the same parameters in its own liquid conformation, with no box.
- **Bonded terms** must cancel; they are reported as a check.

**Reported**
- **Per molecule:** u_Coul and u_LJ (frame means), with the SE over the three runs.
- **ΔH_vap at fixed conformation:** −u_inter + RT. It lies close to SC-7's 53.17, but not exactly on it: SC-7's gas
  phase relaxes its conformations, and that relaxation is the expected difference.
- **The share of the 1.14 factor:**
  - Intermolecular Coulomb energy scales with q², so the factor adds u_Coul·(1 − 1/1.14²) = 0.23·u_Coul.
  - This holds at fixed structure; a run with unscaled charges would relax and differ.
  - The script states it as a share of the 12.7 kJ/mol excess.

**Checks:** the decomposition is tested on an EMC dimer. It must equal the same dimer without a box and without cutoffs
to within 0.1 kJ/mol. The bonded terms must cancel to 10⁻⁶.

    ucmd-analysis/.venv/bin/python studies/2026-12-21_m1-emc-cohesion-terms/cohesion_terms.py extract --root . --out OUT/frames
    tools/oracle/.venv/bin/python studies/2026-12-21_m1-emc-cohesion-terms/cohesion_terms.py compute --root . --frames OUT/frames --out OUT/terms.json
    ucmd-analysis/.venv/bin/python studies/2026-12-21_m1-emc-cohesion-terms/cohesion_terms.py report --terms OUT/terms.json --out OUT/result.json

## Caveats

- The target 40.5 ± 1.0 kJ/mol is SC-7's, with "sources unchecked" (STATUS, 2026-11-28).
- The split into Coulomb and LJ is a property of the force field. Comparing it with QM needs the SAPT components
  (D3), and they do not map one to one: electrostatics and induction against Coulomb; exchange and dispersion
  against LJ.

## Result (2026-12-21)

Computed the same day, about 4 min (plan committed 10:25, energies written 10:29; `result.json` under
`~/ucmd-runs/2026-12-21_m1-emc-cohesion-terms/`).

**Intermolecular energy per EMC molecule** (33 frames; SE over the three runs):

| term | kJ/mol | share |
|---|---|---|
| Coulomb (PME) | −14.64 ± 0.04 | 28 % |
| LJ (truncated at 1.4 nm, plus tail) | −37.89 ± 0.04 | 72 % |
| total | −52.53 ± 0.01 | |

- **Checks:**
  - The bonded terms cancel to 1·10⁻¹⁰ kJ/mol in every frame.
  - The three runs agree within 0.15 kJ/mol in each term.
- **ΔH_vap at fixed conformation:** −u_inter + RT = 55.0 kJ/mol, against SC-7's 53.17.
  - SC-7's gas phase lets the conformations relax, which lowers its gas energy; this method keeps the liquid
    conformations. The sign of the difference is the expected one.
  - **Corrected 2026-12-21:** most of the 1.8 kJ/mol is not relaxation. 53.17 is 1.39 kJ/mol low, because SC-7's liquid ran
    about 4 K warmer than its gas phase (ADR 0020). The frames used here are at the right temperature (T_com = 298 K).
    Against the corrected 54.56 ± 0.05, about 0.4 kJ/mol is left for the relaxation.
- **The 1.14 charge factor carries 3.4 kJ/mol** (0.23 × 14.64) at fixed structure. That is 27 % of the 12.7 kJ/mol
  excess over SC-7's target, or 24 % of the 14.1 kJ/mol that the corrected ΔH_vap gives.

**Reading.** Even with unscaled CM1A-LBCC charges, M1's EMC would stay 9 to 11 kJ/mol too cohesive at this
structure. So the charge factor alone cannot explain the excess, and the LJ part, which holds 72 % of the energy, is
the main suspect. This split shows where the energy sits, not which term is wrong: that needs a reference for each part
(D3, SAPT pair energies).
