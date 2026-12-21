# Roadmap to the first paper

Started 2026-12-05, public since 2026-12-08. One step at a time: each step has an owner, an input, an output and a "done
when". **G** steps are gates where the author looks at the evidence and decides; nothing after a gate starts before it.
Agents take the steps marked *agent* as tasks `PUB-*` in [docs/tasks.toml](../tasks.toml), and claim them there first.

**Rules that hold throughout:** [docs/research/publication.md](../research/publication.md).
- Production sets are pre-registered (question, analysis and pass/fail in the study README before the first run).
- At least 4 independent replicas.
- Every literature number has a ledger entry.
- New methods reproduce a published value first.
- Errors stay on record.
- Figures and tables come from scripts, never typed numbers.
- **No new force-field parameter enters the paper without the author.**

## Goal and frame

- **Goal:** a first peer-reviewed paper (with a ChemRxiv preprint) from what the project can already do, without waiting for
  the software paper (earliest about 2027-05-11, six months of public development) or the ab initio route (months).
- **Scope that stays** (author, 2026-11-12, reconfirmed 2026-12-08; PLAN.md §10.12 and A2): the T and c dependence of κ and
  t₊ as in Landesfeind 2019, with ρ, D±, the thermodynamic factor and η. LiPF₆ in EC:EMC 3:7 first. Staged: one state point,
  then a subset (0.5, 1, 2 M × −10, 20, 50 °C), then the full grid.
- **Frame:** paper 1 measures the error of the empirical baseline model. That is the reference the ab initio route must
  beat, so it serves the overall goal instead of competing with it.

## What the data say today

Exploration only, none of it production. Details and sources are in [inventory.md](inventory.md), the literature check is in
[novelty.md](novelty.md).

- The open OPLS-AA carbonate model (LigParGen types) is **about 30 % too cohesive**: ΔH_vap of EMC +31 %, DMC +32 %.
- The solvent is **3–4× too viscous**: η of EMC ×2.8, of the 1 M electrolyte ×4.2.
- **κ is about half** the measured value in two electrolytes: EC:EMC at 20 °C, and EC:DMC:EMC + VC at 25 °C.
- **The density passes anyway, by cancellation:** the solvent is ~3 % too dense, and the salt adds too little density per
  mole.
- **Novelty, first pass:** "non-polarizable models are too slow" is known. The located cause (over-cohesive open carbonate
  types, hidden by a passing density) was not found in the literature. Neither was an open, reproducible chain with the full
  Onsager matrix.

## The steps

| ID | step | owner | done when | state |
|---|---|---|---|---|
| **PUB-0.1** | Inventory: observable × model × state point → value, error, study, status | agent | [inventory.md](inventory.md) exists | ✅ 2026-12-07 |
| **PUB-0.2** | Novelty check, first pass (web, abstracts) | agent | [novelty.md](novelty.md) has one verdict per question | ✅ 2026-12-07 |
| **PUB-0.2b** | Novelty check, full texts: the four papers listed at the end of novelty.md | agent, no compute | each verdict confirmed or changed, with ledger-style citations | open |
| **PUB-0.3** | Coordination with a collaborator whose work shares the Landesfeind scope, **before anything is published** | **author** (details are private) | the author reports the outcome | open |
| **G0** | Choose paper 1: option A, B or C (below), the claim in two sentences, title, journal, ≤ 6 figures | **author** | approved in this file | after PUB-0.2b, PUB-0.3 |
| **PUB-1.1** | Production study READMEs, labelled `production`: question, observables, analysis commands, comparison data with ledger keys, pass/fail statements | agent drafts, author approves | READMEs merged, no run started | after G0 |
| **PUB-1.2** | Software freeze: tagged releases of engine, bridge, builder and analysis; container images pinned by digest; argon and water validation rerun on the tags | agent (tags and pushes only with the author's yes) | tags exist, REPORT.md on the tags | after G0 |
| **PUB-1.3** | Queue workers on the tagged build (`gpu-hip-mixed` profile), and the broken `gpu-hip-double` profile fixed | agent proposes, author applies (machine config) | a test job runs on the tagged build | after PUB-1.2 |
| **PUB-1.4** | Ledger complete: every experimental number the paper compares with is in `docs/research/summary/literature.json`, with version read and a checked flag | agent, no compute | the gap list of inventory.md §6 point 5 is empty | **open now** |
| **G1** | Production plan, tags and compute plan approved | **author** | jobs submitted to the queue | |
| **PUB-2** | Production runs through the queue (`--after` chains); a failed run is rerun from its checkpoint and recorded, never dropped | agent | every planned run done or its failure recorded | after G1 |
| **G2** | Runs complete | author | | |
| **PUB-3** | Analysis with the frozen commands; figures from scripts; comparison with the measured points and their uncertainties; pass/fail as pre-registered | agent | numbers, figures, verdicts complete | after G2 |
| **G3** | First publishable results: does the G0 claim hold? If not, write what the data support | **author** | | |
| **PUB-4** | Manuscript and SI (protocols, every parameter with its source, convergence, negative results, ledger); Zenodo DOI for code and data; AI disclosure (publication.md decision 5) | agent drafts, author decides | the author approves the full text (**G4**) | after G3 |
| **PUB-5** | ChemRxiv preprint, then submission | **author** | submitted | after G4 |

## G0: the options for paper 1 (draft 2026-12-08)

| option | claim | covers the Landesfeind scope? | new GPU | earliest submission |
|---|---|---|---|---|
| **A, diagnosis** | "Density agreement is not validation": the open OPLS-AA carbonate model is ~30 % over-cohesive and 3–4× too viscous, and κ is half the measured value, while the density passes by cancellation | no: one state point, the baseline's error | ~22 h (39 h with a Gruber packing) | Feb–Mar 2027 |
| **B, error map** | the baseline over the Landesfeind subset (0.5, 1, 2 M × −10, 20, 50 °C): ρ, η, D, κ, t₊ against experiment | partly (no thermodynamic factor) | ~200 h, padded: 2–3 weeks | ~Apr 2027 |
| **C, fixed model** | the SC-7 refit solvent (with V-1 rerun), then the Landesfeind set including the thermodynamic factor | yes | SC-7 ~4 h, then like B, plus the TDF method (days) | summer 2027 |

**Draft recommendation:** A as paper 1, since it is short and gives the reason the open baseline fails. C as the larger
follow-up, possibly joint. B alone mostly repeats A's message on more points. The choice waits for PUB-0.3.

**Option A in detail** (if chosen):
- **Working title:** *Density is not enough: cohesion and viscosity errors of open OPLS-AA carbonate models halve the
  conductivity of LiPF₆ electrolytes.*
- **Figures:**
  1. ΔH_vap of EMC and DMC against experiment;
  2. η of pure EMC and of the 1 M electrolyte against experiment;
  3. ρ(c) at 20 °C against Landesfeind: the cancellation;
  4. κ and κ_NE in both electrolytes, finite-size corrected;
  5. D± and the Li⁺ shell (M0 against M1 against the DRS bound);
  6. optional: the gas-phase Li⁺ selectivity, CCSD(T) against the force fields
     ([summary of 2026-12-07](../research/summary_2026-12-07_CCSDT/), once merged).
- **Journal candidates:** J. Phys. Chem. B, J. Chem. Phys., PCCP, and Digital Discovery (RSC, open access). Check fees,
  open-access terms and AI policy before choosing.

**Compute plan for A** (reuse first; the claim is a factor-2 discrepancy, so runs must *exclude agreement*, not reach
percent precision):

| item | proposal | new GPU |
|---|---|---|
| η, 1 M EC:EMC, 20 °C | reuse V-1 (6 runs, protocol written before the runs) if the author accepts it as production and its engine commit is tagged | 0 (else ~16 h) |
| κ, D, t₊, Li⁺ shell, 1 M, 20 °C | 4 packings × (NPT 3 ns + NVT 20 ns), ADR 0020 transport protocol, one tagged engine | ~22 h |
| ΔH_vap EMC, DMC | reuse the gas runs and the ADR 0020-corrected liquid energies (CPU) | 0 |
| Gruber mix, 25 °C | reuse 6 × 20 ns; add a 4th packing for rule 2 | ~17 h, optional |

## Runs in parallel, outside this roadmap

- **SC-7** (EMC refit to ρ and ΔH_vap; studies `2026-12-07_sc7-*`) continues as M2. It does not change option A's baseline,
  and it is the first step of option C.
  *(2026-12-21: stopped since 2026-12-19, [ADR 0027](../decisions/0027-ab-initio-first.md) Q27.5. Option C as written needs
  the author to resume it.)*
- The ab initio route (AI-1, AI-2) continues on the CPU and takes no GPU time from PUB-2 without the author.
- **Keep the software paper possible for May 2027:** public releases from PUB-1.2, issues and pull requests, documentation,
  users other than the author.

## Log

| date | step | done / decided | next |
|---|---|---|---|
| 2026-12-05 | — | roadmap written (local) | PUB-0.1 |
| 2026-12-07 | housekeeping | A1.7 NaCl on hold (crash, 281 K instead of 298 K, pre-ADR 0020) | PUB-0.1 |
| 2026-12-07 | PUB-0.1 | inventory; claim revised to "density agreement is not validation" | PUB-0.2 |
| 2026-12-07 | PUB-0.2 | novelty first pass; compute plan (~22 GPU h, reuse V-1, ΔH_vap, Gruber) | G0 |
| 2026-12-08 | G0 draft | options A/B/C; PUB-0.3 added before anything is published; scope reconfirmed; roadmap made public | PUB-0.2b, PUB-1.4, PUB-0.3 |
