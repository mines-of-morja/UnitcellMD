# AI-0: parameter origin of the M1 baseline (generated, do not edit)

Command: `python3 tools/ffcheck/param_origin.py studies/2026-11-28_box-size-1M-nvt1x/packages/m1_1x_s1.ucsys` (2026-12-05; the package is local study data, its provenance embeds the builder's record).

| component | term | class | checked | basis | citation |
|---|---|---|---|---|---|
| Li | charges | transport-fitted | yes | zeta fitted to the experimental conductivity at 1.0 M (Lehnert 2025 SI, S1.4, Table S3) | Lehnert et al., J. Electrochem. Soc. 172, 050523 (2025), SI; transcribed in docs/lehnert2025-si-notes.md |
| Li | lj | experiment | no | fitted with TIP4P water to aqueous ion data (package source note: 'fitted with TIP4P water'); targets assumed hydration data, not yet read | K. P. Jensen, W. L. Jorgensen, J. Chem. Theory Comput. 2, 1499 (2006) |
| PF6 | charges | transport-fitted | yes | zeta fitted to the experimental conductivity at 1.0 M (Lehnert 2025 SI, S1.4, Table S3) | Lehnert et al., J. Electrochem. Soc. 172, 050523 (2025), SI; transcribed in docs/lehnert2025-si-notes.md |
| PF6 | lj | experiment | no | OPLS-AA-type P and F Lennard-Jones values; OPLS-AA non-bonded values are fitted to liquid properties (assumed to hold for these types, not read) | CL&P il.ff; W. L. Jorgensen, D. S. Maxwell, J. Tirado-Rives, J. Am. Chem. Soc. 118, 11225 (1996) |
| PF6 | bonded | open | no | P-F bond and F-P-F angle constants of il.ff; origin not yet read | CL&P il.ff |
| EC | charges | experiment | no | OPLS-AA charges, parameterized together with the LJ against liquid properties; the primary citation of these EC types is still open (ADR 0014) | C. Caleman et al., J. Chem. Theory Comput. 8, 61 (2012); OPLS-AA: Jorgensen, Maxwell, Tirado-Rives 1996 |
| EC | lj | experiment | no | OPLS-AA non-bonded values are fitted to liquid densities and heats of vaporization | W. L. Jorgensen, D. S. Maxwell, J. Tirado-Rives, J. Am. Chem. Soc. 118, 11225 (1996) |
| EC | bonded | mixed | no | OPLS-AA bonded types (largely from AMBER, torsions fitted to QM scans) | Jorgensen, Maxwell, Tirado-Rives 1996 |
| EMC | charges | mixed | no | CM1A semi-empirical charges with bond-charge corrections (LBCC) and a 1.14 scale fitted against condensed-phase data | L. S. Dodda et al., J. Phys. Chem. B 121, 3864 (2017) |
| EMC | lj | experiment | no | OPLS-AA atom types via BOSS; OPLS-AA non-bonded values are fitted to liquid properties | Jorgensen, Maxwell, Tirado-Rives 1996; L. S. Dodda et al., Nucleic Acids Res. 45, W331 (2017) |
| EMC | bonded | mixed | no | OPLS-AA bonded types assigned by BOSS | Dodda et al. 2017 |

QM share: 0% of 11 component terms; by class {'experiment': 5, 'mixed': 3, 'open': 1, 'transport-fitted': 2}; claims not yet checked: 9.

Provenance chain: m1_1x_s1.ucsys → (embedded provenance) → (embedded provenance)
