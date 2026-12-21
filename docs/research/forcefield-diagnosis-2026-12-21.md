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
  - Pure EMC, with no salt, is already 2.8× too viscous and 30 % too cohesive.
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
| **Force field** | errors that persist when everything above is right | Pure EMC: η ×2.8 and ΔH_vap +30 % (below). |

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
- **Cohesion:** ΔH_vap is 53.17 ± 0.04 kJ/mol, against SC-7's target of 40.5 ± 1.0. That is 30 % over-cohesive (SC-7
  step 0, 2026-11-27).
- **Density:** about 2–3 % too high with the tail correction (ADR 0009 amendment).
- **Reading:** the over-cohesion and the over-viscosity point the same way. A density that is nearly right is compatible
  with both, because ρ fixes the volume per molecule, not the depth of the attraction.

**EC (M1, Caleman 2012)**
- ΔH_vap is +5.6 % (ADR 0014): much closer than EMC.

**DMC**
- STATUS has no cohesion number for it. Its calibration was queued under SC-7, which ADR 0027 later stopped.
- DMC is 35 % by volume of the Gruber solvent, so this gap matters.

**Inference, not tested.** The likely carriers are the LigParGen 1.14·CM1A-LBCC charges and the OPLS LJ of the alkyl
carbonate.
- The 1.14 factor is meant to mimic condensed-phase polarization in a fixed-charge model. It makes the solvent's
  dipole–dipole attraction stronger at every temperature.
- Which of the two dominates (charges or LJ) has not been measured.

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
| D2 | **Per-term cohesion of M1's EMC:** the LJ and Coulomb parts of the liquid's intermolecular energy from existing V-1 frames (oracle `energy_terms`) and from gas-phase molecules | CPU, minutes | which term carries the 30 % (charges or LJ). It needs a reference split; see D3. |
| D3 | **M1 against QM dimer energies:** EMC–EMC and EMC–EC dimers sampled from the liquid, compared with the QM (SAPT) dimer energies of the R1 work, where they exist for these pairs | CPU; QM already in R1 | how much and where M1 over-binds solvent pairs |
| D4 | **DMC and the Gruber solvent blend without salt:** ΔH_vap of pure DMC, and η of EC:DMC:EMC without LiPF₆ | about 1 GPU day | the solvent's share of Gruber's ×2.7 at 25 °C, against the salt's (needs a measured η of the blend; to be found) |
| D5 | **R1 on the same held-out tests before the anchor:** pure EMC ΔH_vap and η, then the 1 M EC:EMC η | a few GPU days in double | whether R1 fixes 5.1 and 5.2 before 15 GPU days go into the anchor |

D2 and D3 compare with experiment and QM only. No parameter is fitted from them (ADR 0027).

## 8. Questions for the author

1. **Cross-check readings A/B/C** (§3; the study's README §5): confirm them, in particular the 10 % boundary, before
   the result is read.
2. **D2–D5:** which of them should run, and should D5 come before the R1 anchor run?
3. **D4 needs a measured viscosity of the salt-free Gruber solvent** (EC:DMC:EMC 30:35:35 vol %). Is one known to you,
   or should we search the literature?
4. **The summary's wording:** "M1 is too viscous because of its solvent, mainly EMC". Is it right to state this as the
   project's current reading, with D1 still pending?
