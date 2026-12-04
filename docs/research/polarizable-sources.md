# Polarizable force fields: sources and licences (check of 2026-12-04)

- **Purpose:** what a Drude route (strategy M4, route-plan §3C) could start from, and under which terms. No parameter is chosen.
- **Rule:** every statement says what was read. "Not read" means exactly that; it is not a negative finding.
- **Ledger:** numbers read in the papers in `../Lit` are entered in `summary/literature.json` (`borodin2009_*`,
  `maiti2023_methods_*`). Web pages are not ledger sources.

## 1. Candidate parameter sets

| Set | What was read | Covers | Open? | Status |
|---|---|---|---|---|
| **APPLE&P** (Borodin & Smith 2006, 2009) | Borodin 2009 full text (`../Lit`), Maiti 2023 full text and ESI | EC and DMC (2009, Table 6); Maiti ran EC/EMC/LiPF₆, so EMC exists; **VC not known** | **No.** "Parameters (version f1e) available upon request from Wasatch Molecular Inc."; code Lucretius (Univ. of Utah, in-house); SI of 2009 has only geometries | usable only by agreement with the owner; terms unknown |
| **CL&Pol** (Goloviznina 2019 and the electrolyte extension, 2021) | search results only; no paper and no repository page | ionic liquids; extension to electrolytes (journal version not verified) | **Not verified**: no repository or licence page found | open item |
| **OPLS&Pol** (npj Comput. Mater. 2026, `s41524-026-02118-6`, Research Square preprint rs-8788588) | **abstract only** (via Sciety). The Nature page needs a login and the preprint PDF is over the fetch limit | abstract: "an open-source polarizable force field for battery electrolytes", classes: cyclic and linear carbonates, ethers, fluorosulfonyl electrolytes. A search summary lists Li⁺, PF₆⁻, EC, EMC, DMC, and says it runs in LAMMPS, GROMACS and OpenMM — **that list is not verified from the paper**; VC unknown | claimed open; **repository, licence and parameter files not found** | **the most promising, and the least verified**. Needs the paper (see §4) |

Reading of the evidence that a polarizable model helps (Maiti 2023, full text read):
- APPLE&P in Lucretius gives conductivity "in excellent agreement" with experiment, and OPLS-AA "nearly one order of magnitude lower" at high
  salt concentration; ion charges scaled by 0.8 raise it but it "remains still lower".
- **Caveats:** 333 K, EC:EMC 24:76 (weight), scaling factor 0.8 (ours 0.75). No gap sizes were read from figures.
- Borodin 2009: EC/LiPF₆ and DMC/LiPF₆ conductivity overestimated by up to 37 %, mixed solvent better. It uses NE-type diffusion with
  a correlation factor R_d, not an Onsager κ, so the numbers are not comparable with ours without that caveat.

**Citation of OPLS&Pol, verified in Crossref on 2026-12-04** (record read; the paper itself not yet): C. Wang, Q. Wu, "A systematic drude-based
parameterization workflow and polarizable force field for battery electrolytes", npj Comput. Mater. 12, 248 (2026), published online
2026-05-14, DOI 10.1038/s41524-026-02118-6, article licence CC BY 4.0 (version of record from 2026-07-27); preprint "Transferable Drude-Based
Polarizable Force Field Framework for Predictive Modeling of Battery Electrolytes", Research Square, 2026-02-06, DOI 10.21203/rs.3.rs-8788588/v1
(Suzhou Laboratory). The article licence says nothing about the licence of the parameter files. The search name "OPLS&Pol" is poorly indexed:
search by title or DOI.

## 2. The engine side: OpenMM Drude

Read: OpenMM User Guide "Drude Plugin" and the API pages; directory listings of `openmm/openmm` and `amd/openmm-hip`. Local check.

- **Present in our builds:** `DrudeForce`, `DrudeLangevinIntegrator`, `DrudeNoseHooverIntegrator`, `DrudeSCFIntegrator` exist in
  OpenMM 8.3.1 (image `ucmd-openmm:gfx906`) and 8.6.1 (bridge venv). The image lists the platforms Reference, CPU, OpenCL here.
- **Dual thermostat and hard wall:** `DrudeLangevinIntegrator(T, γ, T_drude, γ_drude, dt)`: the second thermostat acts on the relative core–Drude
  motion; `setMaxDrudeDistance` limits the separation with a hard wall, default 0.02 nm; 0 turns it off.
- **Thole:** `DrudeForce.addScreenedPair(i, j, thole)`. A Tang–Toennies damping for Li⁺ is **not** in what was read; it would need a custom force.
- **GPU:** directory listings show `plugins/drude/platforms/{common,cuda,hip,metal,opencl,reference}` in `openmm/openmm` and
  `plugins/drude/platforms/hip` in `amd/openmm-hip`. **No kernel source was read and nothing was run**, so HIP and OpenCL Drude on the
  gfx906 are **untested**. There is no CPU Drude folder in the listing.
- **Licence:** OpenMM: the API and the Reference and CPU platforms are MIT; CUDA and OpenCL platforms are LGPL; `amd/openmm-hip`
  states that the HIP platform is MIT (API) and LGPL (based on the CUDA platform). No licence statement specific to the Drude plugin was
  found. For a dependency that stays an external provider (ADR 0008 §7) LGPL is a note for the dependency list, not a blocker.

## 3. What this means for the plan

- **There is no polarizable parameter set that we are allowed to use today.** APPLE&P is by agreement only; CL&Pol and OPLS&Pol are unverified.
- **OPLS&Pol would fit our base:** OPLS-compatible, carbonates and PF₆⁻ named in a search summary. If it is open and covers VC, it is the
  natural diagnostic candidate. VC and the Gruber DMC are exactly the molecules a published set might lack, which would mean our own
  fit (with its own cost).
- **Q7** is decided in `../decisions/delegated-2026-12-04.md`: no case for a build yet.

## 4. What is needed from the author, and next checks

1. **The paper:** `Wang, Wu et al., npj Comput. Mater. 2026` (DOI 10.1038/s41524-026-02118-6) is behind a login for this machine. Put the PDF
   (and SI) in `../Lit`. Then: the data and code availability statements, the licence of the files, the molecules, the Drude/Thole/LJ-scaling
   scheme, the validation numbers, the software.
2. **Licence question to the owners:** Wasatch Molecular for APPLE&P (terms for academic use, VC and EMC coverage, whether OpenMM use is allowed).
   The author decides whether to ask.
3. **GPU check (needs the queue, GPU, small):** a two-molecule Drude system (e.g. a charged core with one Drude, one Thole pair) in the
   `ucmd-openmm:gfx906-hip` image, DrudeLangevinIntegrator on HIP and OpenCL: does it run, and are forces equal to the Reference platform to the
   usual tolerance? A few minutes. I would submit it only after the author agrees to the check.
4. **CL&Pol:** find the repository and the licence, and whether a published carbonate set exists (journal version of the 2021 extension).
