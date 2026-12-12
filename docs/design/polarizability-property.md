# α as a property (Raman): plan (design; nothing implemented)

> **2026-12-09:** the author answered this plan's Q1 the other way: explicit polarization in the force field comes now,
> as iteration 2 ([polarizability.md](polarizability.md)). This file is kept as written on 2026-12-08 (only renamed from
> `polarizability.md`); it is Part B of the new plan and is decided at its step D8.


- **Status:** proposal, 2026-12-08. Drafted by an agent at the author's request ("add it … get this from first principle
  methods … create a plan and post it on GitHub"). Nothing here is approved for implementation (CLAUDE.md: design
  first, then approval, then test-first code).
- **Reads with:** [raman.md](raman.md) (routes A–C), [A8-spectra-and-stefan-maxwell.md](A8-spectra-and-stefan-maxwell.md),
  [AI-2-qm-derived-force-field.md](AI-2-qm-derived-force-field.md) (route R1, Drude), decision D1 in
  [delegated-2026-12-03.md](../decisions/delegated-2026-12-03.md).
- **Why it is needed:** the engine has no polarizability (no per-atom α, no induced dipole, no polarizability output).
  Raman needs α(t), the polarizability tensor of the system along the trajectory. The fixed-charge model gives no α.

## 1. Two things called "polarizability"

| | (a) α as a property | (b) α as a dynamical degree of freedom |
|---|---|---|
| What | α(t) is computed from positions, and changes no force | induced dipoles or Drude particles change the forces |
| Needs | the molecular α data in the system package; an evaluation | spec extension (Drude particles, Thole pairs, a non-LJ pair form), a dual thermostat, bridge support, ADR |
| Serves | Raman (D1), dielectric-type analysis | route R1 / C of the ion model (Q7 trigger) |
| Engine change | a passthrough of data and its provenance | a new force provider |

**Proposal:** build (a) now, because Raman needs only α(t). Keep (b) as a separate gate, to be decided after the
Li⁺ binding and viscosity results (Q7). Nothing in (a) changes the trajectory, so it cannot disturb the transport work.

## 2. First-principles source

All α values are computed, not taken from the literature. The method follows decision D1:

- **Method:** ωB97X-D / aug-cc-pVDZ, static dipole polarizability by coupled-perturbed Kohn–Sham (CPKS), and its
  Cartesian derivatives ∂α/∂x_i by central differences (as in `tools/qm/raman_alpha.py`, h = 0.005 Å).
- **Convergence check (D1):** EC with aug-cc-pVTZ; the derivative must change by less than 5 %, else TZ is used for every molecule.
- **Species:** EC, DMC, EMC, VC, PF₆⁻ (its A₁g band is in the Raman window), Li⁺ (computed with the same method,
  not assumed zero; the OPLS paper's "negligible polarizability" is a statement, not a value we use).
- **Reference geometry:** the optimized geometry, stored in the template's atom order (invariant 4).
- **Units:** Psi4 gives atomic units (e²a₀²/E_h). Conversion happens at the importer, to nm³, with the constants from
  the one physical-constants module (invariant 3). No rounded literal in code.
- **What is stored per molecule type:** α₀ (3×3), ∂α/∂x (3N×3×3), reference coordinates, level, basis, Psi4 version,
  and a hash of the inputs. Provenance rule: a changed level is a changed package.
- **Literature:** used only as a check, never as input. Experimental or literature molecular polarizabilities
  (cited, in the ledger) are compared with the QM α₀ and reported.

**Limit to state with every result:** the QM α are gas-phase, one molecule each. The liquid's local field changes the
molecular α by an amount not yet measured here. Its size is part of step P5 below.

## 3. How α(t) of the box is obtained

Decision D1 already fixes the first-order expansion (route B): α(t) = Σ_mol R_mol α_mol(x(t)), with
α_mol(x) ≈ α₀ + Σ_i ∂α/∂x_i · Δx_i. The question is whether that is accurate in a liquid, where molecules are far from
their reference geometry.

| Model | What | Limit |
|---|---|---|
| **M-lin** (D1) | α_mol linear in the displacement from the reference, rotated by the molecule's orientation | valid near equilibrium; the test in P4 decides |
| **M-fit** | an atom-centred anisotropic model fitted to QM α at geometries sampled from the MD, with rotational covariance built in | needs a fitting set (CPKS per sampled geometry) and a held-out test |
| **M-bond** (route A) | bond polarizabilities α‖, α⊥ (Wolkenstein) | literature bond parameters must be cited; crude |

**Proposal:** start with M-lin. Compare it with M-fit on held-out QM geometries taken from the MD of the 1 M box.
Switch to M-fit only if M-lin fails the criterion fixed here: **held-out relative RMS error of α_mol ≤ 5 %** (proposed
threshold; the author sets it). M-bond is a cross-check only.

**Intermolecular terms:** both M-lin and M-fit are molecular. Li⁺-induced changes of α enter only through the molecular
geometry changes that Li⁺ causes. A cross-molecule term is what route (b) would add. This limit is the same as in
raman.md and is reported with every spectrum.

## 4. Engine and spec

- **Spec (author's approval needed; spec-v0.1.3 is tagged, CLAUDE.md asks before changing it).** One additive section
  in the system package: `polarizability` per molecule type and per ion, with the fields of §2. The change is additive:
  an optional section, so existing packages stay valid. Version: 0.1.4 or 0.2.0, the author's choice. JSON Schema,
  validator and fixtures are updated with it.
- **Engine.** The engine reads the section, checks shapes and finiteness (invariant 6, applied to data), and records its
  hash in provenance (invariant 9). It does **not** use α in any force. It does not evaluate α(t) in this plan.
- **Where α(t) is computed. Option X (recommended):** `ucmd-analysis`, a module that reads the trajectory's positions
  and the package's α data. Dynamics is untouched, the engine needs no new output, and the analysis owns the
  interpretation (the architecture rule). **Option Y:** an engine output observer writing α(t) during the run. Only
  needed for on-the-fly use; it adds a dependency on the spec data inside the run loop. Author's decision (Q3).
- **Storage:** a 100 ps segment every 2 fs is about 8 GB at 12.9k atoms (raman.md). Option X keeps this out of the
  engine's outputs; the segment is a separate run, as D1 requires.

## 5. Steps and gates

| Step | What | Where | Gate |
|---|---|---|---|
| **P0** | Benchmark: CPKS time per molecule and geometry at ωB97X-D/aug-cc-pVDZ (EC, EMC, PF₆⁻), 16 threads, one geometry each | CPU, Docker (`tools/qm`) | sets the cost of P1 and P3; no parameter chosen |
| **P1** | Static α₀ and ∂α/∂x per species on the reference geometries; aug-cc-pVTZ check on EC; QM artifacts with provenance | CPU (queue, `--needs cpu`) | author approves the level and the check (Q5) |
| **P2** | Spec section (additive), ADR, validator and fixtures; engine passthrough and provenance tests | repos `spec`, `ucmd-engine` | author approves the spec change (Q4) |
| **P3** | M-lin implementation in `ucmd-analysis`; M-fit only if P4 fails. Fitting set from existing trajectories (e.g. V-2 1x) | `ucmd-analysis` | author approves the criterion (Q2) |
| **P4** | Tests (§6), including the held-out M-lin vs M-fit comparison | `ucmd-analysis` | the criterion of §3 decides M-lin vs M-fit |
| **P5** | Validation: liquid α(t) against QM α on the same frames; the local-field size; gas-phase Raman activities vs Psi4 | CPU/GPU via queue | author reviews the report |
| **P6** | Raman spectrum (A8 / raman.md / D1), after P5 | `ucmd-analysis` | separate plan |

Drude / route (b) is not in this plan. It is a separate gate with its own ADR, after the Q7 test.

## 6. Tests and acceptance (fixed before the code)

- **Finite differences:** ∂α/∂x from the package equals a numerical derivative of the QM α at displaced geometries
  (within the CPKS noise, stated).
- **Rotational covariance:** rotating a molecule rotates α as R α Rᵀ, to machine precision (double).
- **Translation invariance:** α(t) of the box is unchanged under a rigid translation of all atoms.
- **Symmetry:** α is symmetric; the isotropic and anisotropic invariants are reproduced.
- **Additivity:** α(t) of the box equals the sum over molecules, with no cross terms, in the M-lin model.
- **Input checks:** wrong shapes, NaN, a missing species, or a hash mismatch are errors (invariant 7), not zeros.
- **Validation (P5):** α(t) from the liquid frames against QM α at the same geometries; gas-phase Raman activities against
  Psi4 harmonic values.
- **No tolerance is loosened.** A failed check is reported with its numbers.

## 7. Cost

Not estimated yet. P0 measures it: the CPKS time per molecule and geometry decides the number of QM points for M-fit.
The only timing so far is a smoke test (PF₆⁻, STO-3G, no optimization, shared CPU, 473 s). That is not representative of
aug-cc-pVDZ and is not used for estimates.

## 8. Open questions for the author

- **Q1.** Build (a) now and keep (b) for the Q7 gate? *(Recommended: yes.)*
- **Q2.** M-lin first, with M-fit only if the held-out criterion fails? And is 5 % RMS the right threshold? *(Recommended: yes, 5 %.)*
- **Q3.** α(t) in `ucmd-analysis` (option X) or as an engine observer (option Y)? *(Recommended: X.)*
- **Q4.** Spec version for the additive section: 0.1.4 or 0.2.0, and the ADR number?
- **Q5.** Level of theory: ωB97X-D/aug-cc-pVDZ with the aug-cc-pVTZ check, as D1 says; confirm? And is Li⁺ computed (recommended) or fixed at zero?
- **Q6.** Local-field correction: report the gas-phase α only, or also a continuum or cluster estimate in P5?

## 9. Not decided here

No code, no spec change, no parameter, no QM job. The first QM job is P0, and it waits for approval and the queue.
The Drude route (b), Raman production and the choice of M-fit or M-lin are not decided here.
