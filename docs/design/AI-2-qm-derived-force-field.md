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

**The isotropic model of Van Vleet, Misquitta & Schmidt** ("Iso-Iso FF"; J. Chem. Theory Comput. 14, 739 (2018),
doi 10.1021/acs.jctc.7b00851; arXiv:1807.07096 v1, Eqs. 18, 19, 21–23 read 2026-12-05). It is the descendant of McDaniel &
Schmidt, J. Phys. Chem. A 117, 2053 (2013). For atoms i, j of different molecules:

    V = V_exch + V_elst + V_ind + V_δHF + V_disp                                   (their Eq. 18)
    V_exch = A_exch,ij P(B_ij r) exp(−B_ij r),   P(x) = x²/3 + x + 1             (Slater-ISA overlap form)
    V_elst = −A_elst,ij P exp(−B_ij r) + q_i q_j / (4π ε0 r)                       (penetration + point charges)
    V_ind  = −A_ind,ij  P exp(−B_ij r) + V_pol^(2)                                 (Drude, second order)
    V_δHF  = −A_δHF,ij  P exp(−B_ij r) + V_pol^(3−∞)                               (Drude, higher order)
    V_disp = −Σ_{n=3..6} f_2n(x) C_2n,ij / r^(2n)                                  (Tang–Toennies, modified x)
    A_ij = A_i A_j,   B_ij = √(B_i B_j),   C_2n,ij = √(C_2n,i C_2n,j)
    f_2n(x) = 1 − e^(−x) Σ_{k=0..2n} x^k / k!,   x = B r − (2B²r + 3B) r / (B²r² + 3Br + 3)
    Drude polarization with Thole damping ρ = (3a/4π) exp(−a u³), a = 0.39, u = r / (α_i α_j)^(1/6)

**How they fit it** (their §4.2.2–4.2.4):
- Each term is fitted separately to the matching DFT-SAPT component: exchange E⁽¹⁾_exch; electrostatics E⁽¹⁾_pol;
  induction E⁽²⁾_ind + E⁽²⁾_ind-exch; δHF; dispersion E⁽²⁾_disp + E⁽²⁾_disp-exch. "No parameters are fit to reproduce the
  total energy."
- Q, α_i, C_2n and B are computed from monomer densities (ISA). B is then relaxed under a harmonic penalty and stays
  within 5–10 % of B^ISA.
- Only the A_i are fitted, to 1000 quasi-random DFT-SAPT (PBE0/AC) configurations per dimer, with Fermi–Dirac weights
  w = 1/(exp(−E/(5|E_min|)) + 1).

**Our adaptation:**
- **Monomer quantities without CamCASP.** Their ISA monomer properties come from CamCASP, which is not open source.
  - B_i: from Psi4's MBIS partitioning (a Slater width per atom), relaxed like theirs.
  - α_i: from the point-charge probe response (§3).
  - C_2n: fitted to SAPT dispersion with B fixed, where they compute them. That is a deviation, stated as one.
- **The SAPT flavour** comes from AI-1 (SAPT0 to SAPT2+(3)δMP2 against CCSD(T)/CBS). Their choice, SAPT(DFT) with PBE0
  and asymptotic correction, is added as **AI-1b**.
  - SAPT(DFT) needs a GRAC shift per monomer from the ionization potential. The IP is computed (ΔCCSD(T)), not taken
    from experiment (Q-AI.1).
  - It is judged with the same gate-2 bands. It replaces AI-1's level if it passes and is cheaper in measured wall time.
- **Polarization in MD:** OpenMM's DrudeForce with their Thole form (they chose it "for later compatibility with the
  OpenMM software package").
- **Li⁺:** no Drude particle (tiny polarizability). Its short-range terms are the same P·exp form. M4-0 showed that
  Li⁺–Drude damping is essential; here it is the Thole form above, which is to be checked on the Li⁺ binding curves
  (§4).
- **Their own caveat:** the authors found errors in the induction model limiting accuracy for "extremely polar
  molecules (notably water)". Carbonates are strongly polar, so induction is the term to watch.

**Why not 12-6 LJ with Drude** (the CL&Pol and OPLS&Pol form):
- r⁻¹² mixes exchange with dispersion, so the "why" is lost;
- it is too steep for the Li⁺–carbonyl contact, which M4-0 showed decides the binding.

LJ + Drude stays the **fallback** if the pair form is too costly on the GPU (step S0, rule in `tools/abinitio/README.md`).

**Pair overrides** (ADR 0015) are allowed only for ion–solvent pairs, and only fitted to QM.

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
- The first estimate assumed SAPT0/jun-cc-pVDZ, where a 24-atom dimer takes about 1–5 min on 16 threads. 500 points per
  class would then take about 10–40 CPU hours, and the full set (about 10 classes) about 1–2 weeks (§7).
- **Measured 2026-12-06 (AI-1, S66 part):** SAPT0 and SAPT2+ fail gate 2; only SAPT2+(3)δMP2/aug-cc-pVTZ passes. It
  took 6201 s for ethene–pentane (23 atoms) on 16 threads.
  - A DMC dimer (24 atoms, 12 of them heavy) has about 20 % more basis functions than ethene–pentane, so it would take
    hours per point at this level.
  - 500 points × 10 classes would take on the order of a year of the workstation's CPU. That is not feasible.
- **Hence AI-1b** (SAPT(DFT), protocol in [tools/qm/README.md](../../tools/qm/README.md), queued 2026-12-06).
  - If no affordable level passes, the fallback is the rule AI-1 fixed in advance: fit the totals to `cbs`-level
    energies, with SAPT only splitting them into terms.
  - That would need a cheaper `cbs`-like level for the bulk points and is a decision for this design once AI-1b is
    known.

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
