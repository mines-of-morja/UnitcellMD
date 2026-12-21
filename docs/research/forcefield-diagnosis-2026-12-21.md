# Force-field diagnosis, 2026-12-21: why is M1's liquid too slow?

**Status:** discussion document for the author and Jo. It proposes no parameter and changes no decision.
Its numbers come from the studies and records it names.

## 1. Question

M1 is the fixed-charge OPLS-AA model, frozen as the control arm (ADR 0009, 0014; board D4).

**On the Gruber electrolyte, from 0 to 45 °C** (summary of 2026-12-20, PR #104):
- density within 0.3 %;
- viscosity 2.5–4.2× too high;
- conductivity 0.27–0.53 of measured;
- activation energies about twice the measured ones.

**The question:** what does M1 model correctly, what deviates, and does the deviation come from the engine, from the
analysis, or from the force field? If it comes from the force field, which part?

## 2. Short answer

- **Engine and analysis:** all evidence so far says they reproduce the model faithfully. One independent check is still
  missing; it is queued (§3).
- **Force field:** the deviation is mostly in the solvent.
  - Pure EMC, with no salt, is already 2.8× too viscous and 31 % too cohesive. DMC is 32 % too cohesive as well.
  - 72 % of M1's EMC cohesion is LJ. The 1.14 charge factor carries only 27 % of the excess (D2).
  - The salt adds a further factor of about 1.5.
- **Transport:** within errors, the slow transport and its steep temperature dependence are one viscosity effect.
- **Direction:** the route that addresses this is decided: ADR 0027 and R1. The discussion is therefore about what R1
  must be shown to fix, and in which order to test it.

## 3. Engine, analysis or force field?

| Possible source | What would show it | What we have |
|---|---|---|
| **Engine: forces** | energies or forces that differ from an independent reference | The engine's single points match OpenMM to 10⁻¹³ for the 1 M box (M2a). Every GPU run starts with the bridge's conformance check against the engine (tolerance 10⁻⁶ in energy); V-1's EMC runs passed it with 2.2·10⁻⁷. The cross-check's identity test gives 6·10⁻¹⁰ (energy) and 6·10⁻⁸ (forces) for pure EMC. |
| **Engine: integration, thermostat** | energy drift; wrong temperature of the slow modes; dynamics that differ from an independent integrator | T_com lies within 0.5 K of T₀ in every transport run checked (ADR 0020; V-1, 12-13, 12-16). Argon matches OpenMM (E1.12). Water's Green–Kubo η agrees with Wu 2006 (V-1 condition 1). **Not yet done:** the same model run by an independent integrator. → [cross-check study](../../studies/2026-12-21_emc-openmm-crosscheck/README.md), three GPU jobs queued. |
| **Analysis** | observables that disagree with each other | D comes from positions; η comes from the pressure tensor. These are independent paths, and both say "too slow". At 45 °C they agree quantitatively: the Walden ratios are r_σ = 1.90 against r_η = 2.49, and they are consistent within errors (summary 12-20). |
| **Statistics** | large scatter between seeds | η has an error of 12–15 %, against a deviation of 150–320 %. t₊ and the Li⁺–PF₆⁻ friction are statistics-limited, but they are not part of the viscosity question. |
| **Force field** | errors that persist when everything above is right | Pure EMC: η ×2.8 and ΔH_vap +31 % (below). |

**Cross-check readings (proposed, for the author):**
- **A:** D_EMC from plain OpenMM equals ours within 2 SE.
- **B:** a difference of at most 10 %.
- **C:** larger; force-field conclusions are then on hold.

The resolution is about 2–5 %. Only C would change this document.

## 4. What M1 describes, by quantity

| Quantity | M1 against experiment | Class |
|---|---|---|
| Density, −20 to 45 °C | within 0.3 % | Describes it. This is weak evidence for the model: OPLS LJ parameters were historically fitted to liquid densities, so a correct ρ does not show correct cohesion. |
| Pressure | 0–42 bar in NVT at the NPT volume | consistent; not tested beyond 1 bar |
| Viscosity | ×2.5 (45 °C), ×2.7 (25 °C), ×4.2 (0 °C) | **force field** |
| Conductivity | 0.53, 0.49 and 0.27 of measured | **force field**, through η (§5.4) |
| Activation energies, 0–45 °C | D_Li 30.5, κ_NE 27.6, κ 24.7 ± 3.2, fluidity 24.8 ± 3.1 kJ/mol; measured: σ 13.5, fluidity 16.2 | **force field**, through η (§5.4) |
| t₊ | 0.36–0.50, ±20–40 % | statistics |
| Stefan–Maxwell | ion–solvent frictions resolved; Li⁺–PF₆⁻ indicative only | statistics (partly) |
| Thermodynamic factor | not computed | missing |
| Ion pairing | K_a 0.16–0.27 L/mol, against Gruber's 0.040 ± 0.012 | **force field** (likely ion–ion and ion–solvent balance, §5.2) |

## 5. Where in the force field?

### 5.1 Solvent cohesion: the strongest evidence

**EMC**
- **Viscosity:** pure LigParGen EMC is 1.80 ± 0.13 mPa s at 25 °C, against 0.65 (×2.8; V-1, `studies/2026-11-28_v1-viscosity-gk`).
- **Cohesion:** ΔH_vap is 53.17 ± 0.04 kJ/mol, against SC-7's target of 40.5 ± 1.0. That is 31 % over-cohesive (SC-7
  step 0, 2026-11-27).
- **Density:** about 2–3 % too high with the tail correction (ADR 0009 amendment).
- **Reading:** the over-cohesion and the over-viscosity point the same way. A density that is nearly right is compatible
  with both, because ρ fixes the volume per molecule, not the depth of the attraction.

**EC (M1, Caleman 2012)**
- ΔH_vap is +5.6 % (ADR 0014): much closer than EMC.

**DMC**
- ΔH_vap is 50.23 ± 0.03 kJ/mol, against 38.0 ± 0.2 (NIST table, not in the ledger): +12.2 kJ/mol, or +32 %
  (`studies/2026-11-27_dmc-dhvap-calibration`).
- EMC's excess is +12.7 kJ/mol. That study's reading, fixed before its runs: the over-cohesion is shared by the
  LigParGen carbonate types. DMC and EMC use the same LJ types.
- Together they are 70 % by volume of the Gruber solvent.

**Which term carries it (D2, 2026-12-21, `studies/2026-12-21_m1-emc-cohesion-terms`)**
- EMC's intermolecular energy per molecule is −14.64 ± 0.04 kJ/mol Coulomb and −37.89 ± 0.04 kJ/mol LJ.
- LigParGen's 1.14 charge factor adds 3.4 kJ/mol at fixed structure, 27 % of the excess. Without it, EMC would still be
  about 9 kJ/mol too cohesive.
- **Reading:** the LJ part is the main suspect. D2 shows where the energy sits. It does not show which term is wrong;
  that takes a reference for each part (D3).

**Evidence against a simple "the LJ is wrong"**
- M0's EC has the same LJ σ and ε as EMC (checked in the reference packages), yet its ΔH_vap is only 1.7 % too high
  (ADR 0014). So these types do not over-bind in every molecule.
- Two explanations are open: in EC a too-weak Coulomb part may cancel a too-strong LJ part, or the fault is specific to
  the linear carbonates. EC–EC pairs as a control for D3 would separate them (proposed as F4 in #111).

**Conformers (study `2026-12-21_m1-conformers-qm`, PR #112)**
- M1 misses the QM energy gaps between the conformers of EMC and DMC by 6 to 16 kJ/mol. The cis-trans error is mostly
  the C–O–C–O torsion. M1 also favours EMC's stretched ethyl conformer by 8 kJ/mol, through the Coulomb term.
- So the bonded terms are a second suspect. That study infers that they do not explain the over-cohesion, because M1 makes
  the polar conformers too rare. Their effect on the viscosity is untested.
- **For D3:** its pairs carry M1's own conformers. M1 and SAPT are compared at the same geometry, so the comparison is
  fair, but the sample is M1's liquid, not the real one.

### 5.2 The salt adds about ×1.5

η rises from ×2.8 (pure EMC) to ×4.2 (1 M EC:EMC 3:7, 20 °C; V-1). So ion–solvent and ion–ion interactions add about a
factor of 1.5 on top of the solvent.

What points at the ions:
- **Li⁺ first shell:** it has about 1.2 EC fewer than the DRS bound, and EMC makes up about 77 % of it (ADR 0014).
  - QM (MP2/aug-cc-pVTZ, gas phase) prefers EC over EMC by 6.24 kcal/mol; M1 gives 1.24.
  - The force fields' Li–O distance is 1.94–2.04 Å, against 1.75–1.76 Å in QM (STATUS, 2026-11-21).
- **Li⁺–VC, gas phase:** the force field gives −83 kJ/mol (ζ = 0.75) or −115 (full charges), against MP2's −184.
  - Scaled charges are meant to underbind in the gas phase, so this is no direct test.
  - It does show how much induction a fixed-charge model leaves out.
- **Pairing:** K_a is 4–7× Gruber's value, so the ions are too associated.
- **ζ = 0.75 is not ours.** Lehnert fitted it to κ, with Maestro OPLS_2005 solvent parameters (ADR 0009, 0027).
  - With our more cohesive LigParGen solvent, the same ζ need not compensate in the same way.
  - Part of the ion effect may be a ζ effect. Inference, not tested.

### 5.3 Missing polarization

A fixed-charge model has one charge set for all environments: gas phase, pure solvent, the Li⁺ shell, the contact
pair. The 1.14 factor (solvent) and ζ = 0.75 (ions) are two separate patches for the same missing physics. They pull in
opposite directions, and neither was fitted to our combination.

This is the argument for ADR 0027's route: R1, with Drude polarization and parameters from QM. It is also why
re-fitting ζ or the EMC charges to transport was ruled out: that would hide the error, not remove it.

### 5.4 The temperature dependence follows from the viscosity

- **Same activation energy:** the model's fluidity (1/η) has the same activation energy as its conductivity: 24.8 ± 3.1
  against 24.7 ± 3.2 kJ/mol. Both are about twice the measured values (16.2 and 13.5).
- **Walden test:** at 45 °C the conductivity deficit is explained by η. At 0 and 25 °C the test is not decisive, because
  the errors are too wide.
- **Reading:** a too-cohesive liquid has too high a barrier for viscous flow, and the ions inherit it. Nothing so far
  needs a separate, ion-specific temperature effect. The cold end (×4.2 at 0 °C) is where an over-deep attraction
  matters most.

## 6. Relation to what is decided

- **ADR 0027 (2026-12-19), "ab initio first":** experiment is held-out validation only. SC-7, the EMC refit to ρ and
  ΔH_vap, is stopped. R1 is the main route, and M1 stays the frozen control arm.
- **First campaign run:** R1 at 1 M, 25 °C, about 15 GPU days in double (delegated-2026-12-19 B1). It starts after C0,
  the R1 review and the #73 diagnosis.
- **What this document adds:** a concrete list of what R1 must be shown to fix, on systems far cheaper than the anchor
  run:
  1. pure EMC cohesion and viscosity;
  2. the extra factor from the salt;
  3. the temperature dependence.

## 7. Proposed diagnostics, cheapest first

| # | Diagnostic | Cost | What it separates |
|---|---|---|---|
| D1 | **Engine cross-check** (queued: `studies/2026-12-21_emc-openmm-crosscheck`) | 3 GPU jobs of about 1 h | engine against force field |
| D2 | **Per-term cohesion of M1's EMC. Done 2026-12-21:** 72 % LJ; the 1.14 factor carries 27 % of the excess (§5.1) | done | where the cohesion sits |
| D3 | **M1 against SAPT2+/aug-cc-pVDZ** on 12 EMC–EMC contact pairs from the liquid (`studies/2026-12-21_m1-emc-pairs-qm`). 1 of 12 pairs done, the rest queued | up to 43 h CPU | whether M1 over-binds solvent pairs, and in which part |
| D4 | **The Gruber solvent blend without salt:** η of EC:DMC:EMC without LiPF₆. ΔH_vap of DMC is already known (§5.1). On hold: it needs a measured η, and the author decided against a new literature search | about 1 GPU day | the solvent's share of Gruber's ×2.7 at 25 °C, against the salt's |
| D5 | **R1 on the same held-out tests before the anchor:** pure EMC ΔH_vap and η, then the 1 M EC:EMC η | a few GPU days in double | whether R1 fixes 5.1 and 5.2 before 15 GPU days go into the anchor |

D2 and D3 compare with experiment and QM only. No parameter is fitted from them (ADR 0027).

## 8. Questions for the author

**Answered on 2026-12-21 (#105):** "go ahead"; use the literature we already have; rather more first-principles
computations.
1. **Cross-check readings A/B/C** are taken as confirmed, as written.
2. **D2 and D3** go first. D5 waits for the R1 parameters and the GPU queue.
3. **No new literature search.** D4's blend viscosity is on hold.

**Open:** is "M1 is too viscous because of its solvent, mainly the linear carbonates EMC and DMC" the project's current
reading, with D1 and D3 still pending?
