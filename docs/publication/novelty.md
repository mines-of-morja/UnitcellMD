# PUB-0.2 — Novelty check, first pass (2026-12-07)

Step PUB-0.2 of [roadmap.md](roadmap.md). The full-text reading is step PUB-0.2b.

> **Correction, 2026-12-30: row 1 is known for DMC, and the working title below no longer carries a paper.**
> - [Wei, Weldon and Wang, J. Chem. Theory Comput. 2026](https://doi.org/10.1021/acs.jctc.6c00942) (full text read through PubMed Central, not the
>   supplement), Tables 1 and 2, OPLS-AA/CM1A from LigParGen: DMC ρ 1078 against 1060 kg/m³, ΔH_vap 51.61 against 37.75 kJ/mol, η 1.37 ± 0.30
>   against 0.55 mPa s. Our DMC gives 50.23 kJ/mol at 1 fs.
> - [ByteFF-Pol, arXiv 2508.08575](https://arxiv.org/abs/2508.08575), Table 2: OPLS-AA electrolytes, mean errors 1.8 % (density), 163 % (viscosity),
>   86 % (conductivity). It also reports a scaled-charge OPLS-AA beside it, so the 86 % seem to be for full ion charges, unlike M1 (inferred;
>   the main text does not say so). Its own model, polarizable and trained on QM only: 20 % in viscosity, 17 % in conductivity above 2 mS/cm.
> - **Still not found:** the same for EMC, and *which* link between the QM and the liquid fails. That is the question of
>   [forcefield-iteration.md](../design/forcefield-iteration.md) §8. [roadmap.md](roadmap.md) option A needs a new claim: open.

Web search only (abstracts and snippets, not full texts). **Every "not found" is provisional** until the full texts marked
"read" below are checked. No entry here is in the ledger yet.

| # | question | verdict | what was found |
|---|---|---|---|
| 1 | ~30 % over-cohesion (ΔH_vap) of LigParGen/OPLS-AA linear carbonates, and its link to η | **not found → probably new** | LigParGen paper: 1.14*CM1A-LBCC ΔH_vap error 0.89 kcal/mol on average over many liquids, no carbonate breakdown. Caleman 2012: OPLS-AA ΔH_vap slightly *under*-estimated on average (slope 0.96), so our +31 % for carbonates is against the general trend. A DMC/EC study replaced LigParGen's H LJ with GAFF values to fix diffusion (hint of the same problem, not quantified). **Read:** Luo et al. 2023 (TraPPE extension, JPCB, tables comparing OPLS-AA for DMC, DEC, EC, PC: may contain OPLS-AA η/ΔH_vap) |
| 2 | non-polarizable carbonate models too slow; κ too low | **known qualitatively** | "Mechanistic understanding … impact of polarization" (2023): non-polarizable variants largely underestimate the dynamics of LiPF₆ in EC/EMC; polarizable much better. An EC/EMC/FEC study: OPLS-AA κ a factor 2–3 below experiment. Charge scaling (0.75–0.8) is the common patch; Lehnert 2025 fits ζ and matches κ below 2 M |
| 3 | Li⁺ shell set by carbonyl charges | **partly known** | Chaudhari et al. (charge scaling of EC/PC changes coordination); the polarization paper compares coordination with FTIR. A head-to-head of EC charge sets at fixed everything else was not found |
| 4 | open chain: full Onsager matrix, t₊ in two frames, finite-size study, provenance | **not found → new as a method contribution** | — |
| 5 | Lehnert 2025 | benchmark | arXiv 2512.13225 / JES 172 050523: MD captures EC:EMC below 2 M, overestimates κ at 3 M; constant (non-polarizable) charges named as the likely cause |

## What this means for the claim

- The headline "non-polarizable models are too slow" is **known**. A paper that only says that will not get far.
- What is not found and is specific to our data:
  1. **The cause is located:** the open carbonate types are ~30 % over-cohesive (ΔH_vap, DMC and EMC alike), which makes the solvent
     3–4× too viscous. The density check passes by a cancellation (solvent +3 %, salt volume too large), so the usual validation misses it.
  2. **Parameter source, not method:** our chain uses Lehnert's protocol, ions and ζ; only the solvent parameters differ (open
     LigParGen vs commercial OPLS). κ comes out at about half instead of matching. That makes "which OPLS" a first-order choice for
     transport, which matters for every group using LigParGen.
  3. **An open, reproducible chain** (point 4).
- Revised working title: *"Density is not enough: cohesion and viscosity errors of open OPLS-AA carbonate models halve the
  conductivity of LiPF₆ electrolytes"* (to be fixed at G0).

## Still to read before G0 (step PUB-0.2b; agent, no compute)

1. Luo et al. 2023 TraPPE extension (PMC10026065), its OPLS-AA comparison tables.
2. The 2023 polarization paper (PubMed 37465859): which non-polarizable model, how much too slow, η reported?
3. Lehnert 2025 (in `../Lit`): their solvent parameter source and whether they report η or ΔH_vap.
4. The EC/EMC/FEC low-temperature study (arXiv 2609.02824): its OPLS-AA variant and κ factor.

## Sources

- https://pmc.ncbi.nlm.nih.gov/articles/PMC5793816/ (LigParGen)
- https://pubs.acs.org/doi/10.1021/ct200731v (Caleman 2012)
- https://www.researchgate.net/publication/388785138 (LiPF₆ in DMC/EC, LigParGen with GAFF H)
- https://pubmed.ncbi.nlm.nih.gov/37465859/ (impact of polarization)
- https://arxiv.org/html/2609.02824v1 (EC/EMC/FEC low temperature)
- https://www.osti.gov/pages/servlets/purl/1339276 (Chaudhari, charge scaling)
- https://arxiv.org/pdf/2512.13225 , https://iopscience.iop.org/article/10.1149/1945-7111/add381 (Lehnert 2025)
- https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10026065/ (TraPPE extension)
- https://arxiv.org/pdf/2607.04633 (differentiable OPLS, density-fitted LJ)
