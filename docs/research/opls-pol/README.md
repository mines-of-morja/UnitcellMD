# OPLS&Pol: transcribed parameters (Li⁺, PF₆⁻, EC, EMC, DMC)

- **Source:** C. Wang, Q. Wu, "A systematic drude-based parameterization workflow and polarizable force field for battery electrolytes", npj Comput. Mater. 12, 248 (2026),
  doi 10.1038/s41524-026-02118-6. Article CC BY 4.0. The files are in `../Lit` (not committed): `Wang_2026_npj_Comput._Mater._12_248.pdf` and `…_SI.pdf`.
- **What is here:** `parameters.json` (Supplementary Tables 7–10: charges q', atomic and total polarizabilities, dipole moments, r_CoM and K_LJ for the species of the Gruber electrolyte
  except VC), `transcribe.py` (reads the SI PDF with `pdftotext -layout`, records its SHA-256), `check.py` and its generated `REPORT.md`.
- **Reproduce:** `python3 docs/research/opls-pol/transcribe.py ../Lit/Wang_2026_npj_Comput._Mater._12_248_SI.pdf && python3 docs/research/opls-pol/check.py`
- **Checks (all pass):** every species is neutral or ±1 to 5e-4 e; Σ n·α equals the printed A to 0.002 Å³; the printed K_LJ of eight pairs is reproduced by Eq. 14 of the SI from the printed A, μ, Q and r_CoM to better than 0.3 %.
- **Licence:** the article is CC BY 4.0. The SI file states no licence of its own; the paper says the parameters are "provided as open-source resources in the Supplementary Material". Open point; no contact with the authors (author's decision, 2026-12-04).
- **Also:** `lj.json`, the LJ table of SI Fig. 2 (an image), read by eye on 2026-12-04 (Li⁺ σ 1.506 Å, ε 0.165 kcal/mol; OPLS-AA types for the rest); no machine check.
- **Not here:** the bonded values (SI Fig. 1 is an image) and the OPLS-AA LJ of other species, EMC–DMC and PF₆⁻–PF₆⁻ K_LJ (not in Table 10), VC (not in the paper). No parameter from here is used in a package, a study or `main`; the only use is the diagnostic of `docs/design/M4-drude-diagnostic.md` (`tools/ffcheck/li_binding_drude.py`, result in its README).
- **Note on the model:** ions are at the full ±1 (no charge scaling); the Li⁺ K_LJ is the merged table cell "1".
