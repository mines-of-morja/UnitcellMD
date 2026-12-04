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
| **OPLS&Pol** (Wang & Wu, npj Comput. Mater. 2026) | **full paper and SI read** (`../Lit/Wang_2026_npj_Comput._Mater._12_248{,_SI}.pdf`) | Li⁺, PF₆⁻, EC, EMC, DMC (also LiFSI, LiTFSI, DME, DOL, PSF, TPSF, FEC, TFEO). **VC is not covered** | **Yes, in the sense of the paper:** article CC BY 4.0; "the complete set of parameters … and a representative LAMMPS input script are provided as open-source resources in the Supplementary Material" — as tables in the SI PDF (Tables 7–11), no machine-readable files seen; the SI file has no licence statement of its own | **the only open candidate for our solvents**, see §1a |

### 1a. OPLS&Pol, read in full (2026-12-04)

**What it is.** OPLS-AA topology, bonded and LJ terms kept, RESP charges, plus Drude oscillators on non-hydrogen atoms (K_D = 500 kcal mol⁻¹ Å⁻²,
Thole a = 2.6 on **all** Drude pairs, truncated at 1.2 nm), a Tang–Toennies damping for the Li⁺ core only (b = 4.5, c = 1.0) and **pair-specific LJ scaling
factors K_LJ** that remove the polarization already folded into OPLS-AA's LJ. Li⁺ from Dang, PF₆⁻ from Lopes (CL&P). Descriptors (polarizabilities, dipoles)
from M06-2X/aug-cc-pVTZ with ORCA 6.0 and Multiwfn. Run in LAMMPS: 1 fs, SHAKE on C–H, dual Nosé–Hoover with the Drude particles at 1 K.

**What it does well (their claims, numbers in the ledger `wang2026_*`).** Neat densities R² 0.998, MAE 0.007 g/cm³ (EC, FEC, EMC, DMC); self-diffusion of neat
solvents; Li⁺ solvation and PF₆⁻ speciation in EC:EMC and EC:DMC, with an EC-rich shell; throughput 1.65 Matom·step/s on 128 CPU cores.

**What it did not test, which our Q7 trigger needs:**
- no density of a LiPF₆ carbonate electrolyte at about 1 M (densities of electrolytes are shown only for LiFSI:PSF and LiFSI:TPSF);
- conductivity **only as Nernst–Einstein**, no Onsager κ, no t₊, no viscosity of the carbonate electrolytes; agreement is claimed for low-concentration
  electrolytes and systematic deviations for high-concentration ones;
- small boxes (32–39 LiPF₆, about 200–400 solvent molecules); our Gruber box has 91 LiPF₆ and about 1000 solvent molecules;
- the 333.15 K LiPF₆ systems are compared with experiment as structure only.

**What it means for us.**
- **Coverage:** EC, DMC, EMC, PF₆⁻, Li⁺ for the Gruber electrolyte, but **not VC** (1.5 wt %). VC would be a parameterization of our own with their workflow, which needs
  the DFT descriptors; ORCA is not installed here (and `/usr/bin/orca` is the screen reader), Psi4 in Docker could supply α and μ, but that is a method change to be validated.
- **Engine:** the paper uses LAMMPS only. It says the workflow "can be deployed" in GROMACS and OpenMM. In OpenMM, `DrudeForce` has Thole only for an explicit list of
  screened pairs, whereas OPLS&Pol damps **all** Drude pairs and needs the Li⁺ TT term and the K_LJ matrix: that means custom nonbonded forces, which is my reading and untested.
- **Our own validation comes first** (publication.md rule 4): reproduce their neat densities (SI Table 12) and a neat self-diffusion (Table 13) at their level before any
  electrolyte result is used.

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

- **One open polarizable set covers our main solvents: OPLS&Pol.** APPLE&P is by agreement only; CL&Pol (the base of OPLS&Pol's Li⁺ treatment) has no verified
  carbonate set. The paper's licence is CC BY 4.0; the parameters are in its SI.
- **Gaps to a Gruber run:** VC, and a validated electrolyte density, viscosity and Onsager κ. All three would be our own work.
- **Q7** is decided in `../decisions/delegated-2026-12-04.md`: no case for a build yet. This finding changes the cost of C, not the trigger.

## 4. What is needed from the author, and next checks

1. ~~The paper.~~ **Done:** in `../Lit` as `Wang_2026_npj_Comput._Mater._12_248.pdf` and `…_SI.pdf`.
2. **Whether the SI has more than one file** (Nature lists the ESM files; I have `41524_2026_2118_MOESM1_ESM.pdf` only, 74 pages). If a second file
   holds LAMMPS data or force-field files, send it. Otherwise the parameters must be transcribed from the PDF tables, which needs a check against the figures.
3. **Licence question to the owners:** Wasatch Molecular for APPLE&P is now secondary. The author decides whether to ask. A short note to the OPLS&Pol authors
   (corresponding author in the paper) about the SI licence and a machine-readable parameter file would settle the last licence point; the author decides.
4. **GPU check (needs the queue, small):** Drude on HIP and OpenCL in `ucmd-openmm:gfx906-hip`, now with the OPLS&Pol needs in mind: DrudeLangevinIntegrator plus a Thole-like
   custom pair force over all Drude pairs and a Li⁺ TT custom force. I would submit it only after the author agrees.
5. **CL&Pol:** only needed if we want its Li⁺ treatment independently; the repository and licence are still unverified.
