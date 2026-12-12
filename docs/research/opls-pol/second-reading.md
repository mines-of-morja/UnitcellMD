# OPLS&Pol: second reading of the numbers taken from SI figures (issue #23)

- **What:** an independent second reading of the values that the first reading (2026-12-04, M4-0) took by eye from images in
  the Supplementary Information of C. Wang, Q. Wu, npj Comput. Mater. 12, 248 (2026), doi 10.1038/s41524-026-02118-6. The
  procedure is the one SC-8 used for the Landesfeind SI.
- **File:** the SI PDF in `../Lit` (not in git), SHA-256 `76fa1912…4f78`, the same file as `lj.json` records.
- **Method:**
  - The pages were rendered with `pdftoppm` 25.03.0 (poppler), whole pages at 300 dpi, then cropped at 600 dpi around
    every number.
  - Each value was read from the crop and only then compared with `lj.json`, the ledger and `label_atoms`.
  - The figures are images: the text layer of SI pages 15, 16, 19 and 20 contains none of the numbers or atom labels
    (checked with `pdftotext`), so there is no machine check.
- **Read by:** Claude (Opus 5.5), 2026-12-06, in a session of the author.

## 1. LJ table, SI Fig. 2 (SI page 16, the table on the left)

| type | σ (Å) | ε (kcal/mol) | `lj.json` |
|---|---|---|---|
| Li | 1.506 | 0.165 | confirmed |
| O | 2.96 | 0.21 | confirmed |
| O1 | 2.9 | 0.140 | confirmed |
| C | 3.5 | 0.066 | confirmed |
| C2 | 3.55 | 0.07 | confirmed |
| H | 2.5 | 0.03 | confirmed |
| F0 | 3.118 | 0.061 | confirmed |
| P | 3.74 | 0.2 | confirmed |

**Assignment of types to sites** (the schematic on the right of the same figure; each site sits on the row of its type):

| species | O | O1 | C | C2 | H | `lj.json` |
|---|---|---|---|---|---|---|
| EC | O22 | O21 | C21 | C22 | H21 | confirmed |
| EMC | O41 | O42, O43 | C42, C43, C44 | C41 | H41, H42, H43 | confirmed |
| DMC | O52 | O51 | C51 | C52 | H51 | confirmed |

PF₆⁻: FP is on the F0 row and P on the P row (confirmed). Li⁺: Li (confirmed).

## 2. Gas-phase numbers, SI Figs. 5 and 6b (SI pages 19 and 20)

**SI Fig. 5:** E_bind at M06-2X/def2-TZVP with D3zero, and the Li⁺–O distance. The caption defines
E_bind = E_Li⁺ + E_mol − E_bound, so binding is positive.

| | EC | EMC | DMC | FEC | DME | PF₆⁻ | ledger `wang2026_gas_phase_li_binding` |
|---|---|---|---|---|---|---|---|
| E_bind (kcal/mol) | 50.85 | 45.42 | 44.75 | 46.16 | 64.29 | 138.34 | confirmed |
| Li–O (Å) | 1.72 | 1.72 | 1.72 | | | | confirmed |

**SI Fig. 6b, row "RESP":** ΔE_bind = E_bind-MD − E_bind-DFT (kcal/mol).

| | EC | EMC | DMC | FEC | DME | ledger |
|---|---|---|---|---|---|---|
| ΔE_bind, RESP | +2.32 | −3.68 | −5.54 | +0.08 | −10.42 | confirmed |

Every value in items 1 and 2 agrees with the first reading. `lj.json` and the ledger entry are unchanged.

## 3. EMC atom assignment (SI Fig. 1, SI page 15) — settled, and it differs

SI Fig. 1 draws EMC with every atom labelled (600 dpi crop):

    H42₃C44 – C42H41₂ – O42 – C41(=O41) – O43 – C43H43₃

- **Heavy atoms:** the CH₂ carbon is C42, and the ether O next to it is O42. The methoxy O is O43, its CH₃ carbon is C43,
  and the ethyl CH₃ carbon is C44. `label_atoms` in `tools/ffcheck/li_binding_drude.py` agrees.
- **Hydrogens:** the figure puts **H43 on the methoxy CH₃ (C43)** and **H42 on the ethyl CH₃ (C44)**. `label_atoms` had
  them the other way round (H42 on C43, H43 on C44): its inference used the polarizabilities, which are equal for H42 and
  H43, and the neutrality of the CH₃ groups, which does not decide it (below). The correction is made in this pull request.
- **What the swap changes:** H42 and H43 have equal α (0.134 Å³) and equal LJ type (H). Only the charge differs: q'
  0.0711 against 0.0772 e (SI Table 7), so 0.018 e moved between the two methyl groups. The CH₃ group charges are
  - with the figure: C43 + 3 H43 = +0.249 and C44 + 3 H42 = −0.031;
  - with the old labels: +0.230 and −0.013.

  Neither set is neutral, so neutrality was no argument for either.

**Effect on the Drude diagnostic** (`tools/ffcheck`, every configuration of `results/li_binding_drude_2026-12-04.json`
rerun into `results/li_binding_drude_2026-12-06.json`):

| EMC, kcal/mol | old labels | SI Fig. 1 labels |
|---|---|---|
| (3) paper q', paper LJ, no Drude | −40.56 | −40.36 |
| (4) + Drude, literal (`exclude`) | −44.40 | −44.23 |
| (5) + Drude, `screened` | −46.62 | −46.46 |
| (6) (4) without Tang–Toennies | −6.3 × 10⁶ | −1.1 × 10⁵ (collapse in both) |
| fixed-charge dipole of the relaxed molecule, line (3) (D) | 0.92 | 0.63 |

- **What changes and what does not:** EC, DMC, the package-charge rows and all Li–O distances are identical to the
  printed digit. In the ffcheck README:
  - the reproduction of the paper's RESP number for EMC (−41.74) moves from 1.2 to 1.4 kcal/mol;
  - EC − EMC of line (4) moves from −12.27 to −12.44;
  - the M4-0 outcome (partial, not a pass) does not change.
- **A tension, stated and not resolved.** SI Table 9 gives EMC μ = 0.9776 ± 0.2908 D (mean ± SD over the paper's
  structures). With the figure's labels, our single relaxed conformer has 0.63 D (1.2 SD below the mean); with the old
  labels it had 0.92 D (0.2 SD). The reproduction of the RESP number is also slightly better with the old labels (1.2
  against 1.4 kcal/mol).
  - Neither comparison is decisive. The dipole of one conformer is not the mean over structures. The 0.2 kcal/mol is
    smaller than the differences from our bonded terms.
  - The figure is the paper's own statement of its labels, so it is followed here.
  - If the author prefers to treat Table 7 and Fig. 1 as possibly inconsistent, the open question is: which labels did
    the paper's LAMMPS input use? The SI prints a representative input script (Supplementary Note 11, SI pages 68–69),
    but it reads `data-p.lmp`, which is not printed, so the published material does not settle it.

## 4. Commands

    pdftoppm -r 300 -f 15 -l 20 -png ../Lit/Wang_2026_npj_Comput._Mater._12_248_SI.pdf p     # whole pages
    pdftoppm -r 600 -f 15 -l 20 -png ../Lit/Wang_2026_npj_Comput._Mater._12_248_SI.pdf h     # crops for reading
    tools/ffcheck/build_packages.sh OUT
    FFCHECK_PACKAGES=OUT tools/oracle/.venv/bin/python -m pytest tools/ffcheck              # 33 passed
    tools/oracle/.venv/bin/python tools/ffcheck/li_binding_drude.py OUT/m1_EC.ucsys OUT/m0_EMC.ucsys OUT/m0_DMC.ucsys [ARGS]

The ARGS of each run are those recorded in `results/li_binding_drude_2026-12-06.json` (OpenMM 8.6.1, Reference platform).
