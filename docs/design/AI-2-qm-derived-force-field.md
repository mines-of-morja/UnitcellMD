# AI-2 — A force field from quantum chemistry (route R1): design draft

- **Status:** draft, 2026-12-05.
  - Decisions marked *(delegated)* were taken under the author's delegation of 2026-12-05
    ([delegated-2026-12-05.md](../decisions/delegated-2026-12-05.md)) and are open to overrule.
  - §7 lists what stays with the author: the spec extension and the CPU budget.
  - Nothing is implemented. No parameter exists yet.
- **Context:** [ab-initio-direction.md](../research/ab-initio-direction.md) (goal, route R1), AI-1 in
  [tools/qm/README.md](../../tools/qm/README.md) (which QM level supplies the data), M4-0
  ([M4-drude-diagnostic.md](M4-drude-diagnostic.md): Drude, Thole and Tang–Toennies on our packages, checked against a
  published result).
- **Task:** `docs/tasks.toml` AI-2. Acceptance there: every term maps to a QM quantity; no experimental number enters a
  parameter (Q-AI.1).

## 1. Requirements

1. **Every parameter of the predictive model comes from QM** on monomers and dimers (clusters only as tests), at the level
   AI-1 fixes. No liquid property enters a fit.
2. **One term per physical effect** (electrostatics, induction, exchange, dispersion), so a counterfactual run can switch
   or change one term ([predictions.md](../research/predictions.md) §2, "the why").
3. **Transferable atom types across the carbonates.** EC, PC, DMC, EMC (and VC later) share types. Some dimers are held
   out of the fit as a QM test of transferability.
4. **Affordable MD:** about 100 ns per state point for transport. That means classical, polarizable and pairwise beyond
   Drude induction, on the GPU through the bridge.

## 2. Functional form *(delegated)*

For atoms i, j in different molecules (intramolecular pairs beyond the exclusions get the same form):

    E_ij = q_i q_j / (4π ε0 r)                                   electrostatics (point charges)
         + A_ij exp(−B_ij r)                                       exchange + short-range penetration
         − Σ_{n=6,8} f_n(B_ij r) C_n,ij / r^n                      dispersion, Tang–Toennies damped
    plus Drude oscillators (α_i = q_D,i² / k_D) with Thole screening   induction

- **This is the form of McDaniel & Schmidt**, J. Phys. Chem. A 117, 2053 (2013): physically motivated force fields from
  SAPT. Its terms map one to one onto SAPT's electrostatics, exchange, induction and dispersion. The paper's details (its
  combination rules, whether δHF goes into the exponential term, how B is obtained) are **to be read** before any of them
  is adopted. The sketch above is the generic form.
- **Why not 12-6 LJ with Drude** (the CL&Pol and OPLS&Pol form):
  - r⁻¹² mixes exchange with dispersion, so the "why" is lost;
  - it is too steep for the Li⁺–carbonyl contact, which M4-0 showed is what decides the binding.
  - LJ + Drude stays the **fallback** if the custom pair form costs too much on the GPU (measured in step S0 below).
- **Combination rules:** geometric for A and C_n, an arithmetic-type rule for B; the paper's rules are to be read.
  Pair-specific overrides (ADR 0015) are allowed only for ion–solvent pairs, and only fitted to QM.
- **Li⁺:** no Drude particle (its polarizability is tiny). The Li⁺–Drude interaction is damped by Tang–Toennies, which
  M4-0 showed is essential: without it the model collapses.

## 3. QM data per term *(delegated; level from AI-1)*

| term | QM quantity | how |
|---|---|---|
| monomer geometry and conformers | minima, MP2/aug-cc-pVTZ (as in `li_binding_qm.py`) | conformers of DMC and EMC (cis-cis, cis-trans) kept separately |
| charges q_i | electrostatic potential on a grid around the monomer, at the density matching the fitting level (HF for SAPT0 or sSAPT0, MP2 for the SAPT2+ family) | restrained ESP fit (RESP-type hyperbolic restraint; Bayly et al. 1993, to be read); gas-phase charges, because polarization is explicit |
| polarizabilities α_i, Thole a | change of the ESP under external point-charge probes (Psi4 external potentials), same level | fit α_i to the induced potential. **Rule 4:** the molecular total is checked against the polarizabilities printed by Wang & Wu 2026 (SI Tables 7–10, transcribed in `docs/research/opls-pol/`; their QM level is to be read first); experiment is a test only |
| exchange A_i, B_i (+ short-range electrostatics and δHF) | SAPT exchange, plus (SAPT electrostatics − point charges) and δHF, on dimer scans | nonlinear least squares (Levenberg–Marquardt in NumPy; no SciPy, so no new dependency) |
| dispersion C6,i, C8,i | SAPT dispersion (+ exchange-dispersion) on the same scans | linear in C_n once B is fixed |
| bonded terms | stage a: the OPLS-AA bonded terms, labelled `mixed` in AI-0; stage b: bonds and angles from the QM Hessian, torsions from QM scans | stage a isolates the non-bonded model; stage b removes the last empirical input |

**Dimer sets:**
- quasi-random orientations × centre-of-mass distances from 0.8 to 2.0 times the contact distance;
- points above +10 kcal/mol (repulsive) are dropped;
- the fit is weighted toward the attractive region.

**Pair classes:**
- the pilot: DMC–DMC;
- then EC–EC, EC–DMC (fit) and EMC–EMC, EC–EMC (held out, the transferability test);
- the ions: Li⁺–solvent, PF₆⁻–solvent and Li⁺–PF₆⁻.

**Size:** about 500 points per pair class, which is to be confirmed against the fit residuals.

**Cost:** this depends on AI-1's level (wall times recorded there).
- At SAPT0/jun-cc-pVDZ, a 24-atom dimer takes about 1–5 min on 16 threads.
- 500 points per class therefore take about 10–40 CPU hours.
- The full set (about 10 classes) takes about 1–2 weeks of the workstation's CPU, through the queue (§7).

## 4. Tests (the QM side, before any liquid)

- **Held-out dimers:** per-term and total RMS errors on dimer classes not in the fit, in the attractive region. The bands
  are fixed in the AI-2 implementation design, before fitting.
- **Li⁺ binding curves:** against the `cbs` references of AI-1 and our MP2 minima (Li–O 1.75–1.76 Å).
- **Many-body effects:** Li⁺(S)₄ clusters against the T6 DFT cluster energies (`tools/qm/results/t6_*`). This is a test
  only: it shows what Drude induction captures beyond pairs.
- **Code checks:**
  - finite-difference forces;
  - a NumPy reference implementation against the OpenMM one, to 10⁻⁶ relative (as M4-0 did);
  - an analytic two-particle case of the damped dispersion.

## 5. Where it lives *(delegated)*

| piece | where | why |
|---|---|---|
| QM data generation (dimer sets, ESP, probe ESP) | `tools/qm/` (Psi4 image, queue CPU jobs) | the existing QM image and conventions |
| fitting | `tools/abinitio/` (new; NumPy, standard library) | validation-tool status, like `tools/ffcheck`, until the parameter file format is part of the spec |
| parameter file | `tools/abinitio/sets/<name>/params.json` with full provenance (QM level, data hashes, fit residuals) | the input of a future builder parameter source |
| pilot MD (AI-3) | a standalone OpenMM script in `tools/abinitio/`, run through the queue on the GPU | the bridge and the spec cannot carry the form yet; pilot results are *exploration* (publication rule 1) |
| production | builder parameter source `qm-derived` (ADR 0008 plug-in), the bridge's OpenMM backend, the Rust reference backend later | only after the spec extension (§7) |

## 6. Steps

| step | content | compute | output |
|---|---|---|---|
| S0 | GPU cost of the custom pair form plus Drude against plain LJ on the 1 M box size (OpenMM, a few ps each) | GPU, < 1 h | decides form or fallback (rule fixed in `tools/abinitio/README.md`: SAPT-FF + Drude at most 4× LJ) |
| S1 | DMC monomer: conformers, ESP charges, probe polarizabilities, rule-4 check against Wang & Wu | CPU, hours | `tools/abinitio/sets/dmc-pilot/` |
| S2 | DMC–DMC dimer set at the AI-1 level; fit; held-out test | CPU, about a day | fit report |
| S3 | AI-3: neat DMC liquid, predicted ρ, ΔH_vap, ε, η; criteria fixed in the study README first | GPU, hours | first method error |
| S4 | EC, then EMC (held out), then ions; spec extension and parameter source | weeks | the 1 M electrolyte, a retrospective prediction |

## 7. For the author

1. **Spec extension (needed before production, not before the pilot).**
   - Drude particles in the system package: auxiliary sites per atom, their charge, k_D or α, mass and Thole a; how they
     relate to canonical atom order (invariant 4); excluded from trajectories or written separately.
   - A pair form beside LJ: per-type A, B, C6, C8, with combination rules.
   - **Proposal:** spec v0.2 with an ADR, written after S2, when the form has been tested. Nothing under `spec/` changes
     before the author's approval.
2. **CPU budget:** about 1–2 weeks of the workstation's CPU for the full dimer sets, spread over the queue at low priority
   behind GPU-feeding jobs. The second computer (soricel-pc) can take `cpu-light` pieces.
3. **Thermostat:** Drude needs a dual thermostat (cold Drude particles). In the bridge this is OpenMM's Drude integrator,
   which ADR 0010's reference-backend rule does not cover yet. The Rust engine follows later, as an engine task with its
   own design.
