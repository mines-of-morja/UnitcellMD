# Force-field diagnosis, 2026-12-21: why is M1's liquid too slow?

**Status:** discussion document for the author and Jo. It proposes no parameter and changes no decision.
Its numbers come from the studies and records it names. The plan that follows from it is
[forcefield-iteration.md](../design/forcefield-iteration.md) (#111, PR #112, approved 2026-12-21).

## 1. Question

M1 is the fixed-charge OPLS-AA model, frozen as the control arm (ADR 0009, 0014; board D4).

**On the Gruber electrolyte, from 0 to 45 °C** (summary of 2026-12-20, PR #104):
- density within 0.3 %;
- viscosity 2.5–4.2× too high;
- conductivity 0.27–0.53 of measured;
- activation energies 1.5× (fluidity) and 1.8× (conductivity) the measured ones.

**The question:** what does M1 model correctly, what deviates, and does the deviation come from the engine, from the
analysis, or from the force field? If it comes from the force field, which part?

## 2. Short answer

- **Engine and analysis:** they reproduce the model faithfully. The independent check, the same model in plain OpenMM
  (D1), gives reading A on 2026-12-22: D_EMC agrees within 1.8 ± 1.4 % (§3).
- **Force field:** the deviation is mostly in the solvent.
  - Pure EMC, with no salt, is already 2.8× too viscous and 31–35 % too cohesive (§5.1). DMC is at least 32 % too
    cohesive.
  - 72 % of M1's EMC cohesion is LJ. The 1.14 charge factor carries only about a quarter of the excess (D2).
  - How much the salt adds is open: ×1.5 ± 0.2 in V-1, nothing visible in the Gruber electrolyte at 25 °C (§5.2).
- **Transport:** within errors, the slow transport and its steep temperature dependence are one viscosity effect.
- **Direction:** the route that addresses this is decided: ADR 0027 and R1. The discussion is therefore about what R1
  must be shown to fix, and in which order to test it.

## 3. Engine, analysis or force field?

| Possible source | What would show it | What we have |
|---|---|---|
| **Engine: forces** | energies or forces that differ from an independent reference | The engine's single points match OpenMM to 10⁻¹³ for the 1 M box (M2a). Every GPU run starts with the bridge's conformance check against the engine (tolerance 10⁻⁶ in energy); V-1's EMC runs passed it with 2.2·10⁻⁷. The cross-check's identity test gives 6·10⁻¹⁰ (energy) and 6·10⁻⁸ (forces) for pure EMC. |
| **Engine: integration, thermostat** | energy drift; wrong temperature of the slow modes; dynamics that differ from an independent integrator | T_com lies within 0.5 K of T₀ in every transport run checked (ADR 0020; V-1, 12-13, 12-16), except one viscosity run of 12-16 (`T25_s2`: 0.54 K, 2.4 SE), which its analysis now leaves out (corrected 2026-12-22, #119). Argon matches OpenMM (E1.12). Water's Green–Kubo η agrees with Wu 2006 (V-1 condition 1). **Done 2026-12-22 (D1):** the same model run by OpenMM's own integrator and thermostat, with no ucmd code in the loop, gives D_EMC = 4.022 ± 0.050 against our 3.952 ± 0.023 · 10⁻¹⁰ m²/s, ratio 1.018 ± 0.014: **reading A**. All six runs pass the T_com check. → [cross-check study](../../studies/2026-12-21_emc-openmm-crosscheck/README.md) §8. |
| **Analysis** | observables that disagree with each other | D comes from positions; η comes from the pressure tensor. These are independent paths, and both say "too slow". At 45 °C they agree quantitatively: the Walden ratios are r_σ = 1.90 against r_η = 2.49, and they are consistent within errors (summary 12-20). |
| **Statistics** | large scatter between seeds | η has an error of 11–20 % (11–15 % before #119 left a 25 °C run out), against a deviation of 150–320 %. t₊ and the Li⁺–PF₆⁻ friction are statistics-limited, but they are not part of the viscosity question. |
| **Force field** | errors that persist when everything above is right | Pure EMC: η ×2.8 and ΔH_vap +31 to +35 % (below). |

**Cross-check readings (confirmed by the author on 2026-12-21, before any run):**
- **A:** D_EMC from plain OpenMM equals ours within 2 SE.
- **B:** a difference above 2 SE, but at most 10 %.
- **C:** larger than both; force-field conclusions are then on hold.

The resolution is about 2–5 %. Only C would change this document. **Result (2026-12-22): A**, see the row above.

## 4. What M1 describes, by quantity

| Quantity | M1 against experiment | Class |
|---|---|---|
| Density, −20 to 45 °C | within 0.3 % | Describes it. This is weak evidence for the model: OPLS LJ parameters were historically fitted to liquid densities, so a correct ρ does not show correct cohesion. |
| Pressure | 0–42 bar in NVT at the NPT volume | consistent; not tested beyond 1 bar |
| Viscosity | ×2.5 (45 °C), ×2.5 (25 °C; corrected from ×2.7, #119), ×4.2 (0 °C) | **force field** |
| Conductivity | 0.53, 0.49 and 0.27 of measured | **force field**, through η (§5.4) |
| Activation energies, 0–45 °C | D_Li 30.5, κ_NE 27.6, κ 24.7 ± 3.2, fluidity 24.9 ± 3.1 kJ/mol (24.8 before #119); measured: σ 13.5, fluidity 16.2 | **force field**, through η (§5.4) |
| t₊ | 0.36–0.50, ±20–40 % | statistics |
| Stefan–Maxwell | ion–solvent frictions resolved; Li⁺–PF₆⁻ indicative only | statistics (partly) |
| Thermodynamic factor | not computed | missing |
| Ion pairing, 0–45 °C | K_a 0.16–0.27 L/mol, against Gruber's 0.040 ± 0.012 | **force field** (likely ion–ion and ion–solvent balance, §5.2) |

## 5. Where in the force field?

### 5.1 Solvent cohesion: the strongest evidence

**EMC**
- **Viscosity:** pure LigParGen EMC is 1.80 ± 0.13 mPa s at 25 °C, against 0.65 (×2.8; V-1, `studies/2026-11-28_v1-viscosity-gk`).
- **Cohesion:** ΔH_vap is 53.17 ± 0.04 kJ/mol, against SC-7's target of 40.5 ± 1.0. That is 31 % over-cohesive (SC-7
  step 0, 2026-11-27).
  - That value is biased low: its liquid ran about 4 K warmer than its gas phase. Corrected it is 54.56 ± 0.05 kJ/mol,
    14.1 kJ/mol or 35 % too much (ADR 0020; `studies/2026-11-27_emc-dhvap-baseline`, Addendum).
- **Density:** about 2–3 % too high with the tail correction (ADR 0009 amendment).
- **Reading:** the over-cohesion and the over-viscosity point the same way. A density that is nearly right is compatible
  with both, because ρ fixes the volume per molecule, not the depth of the attraction.

**EC (M1, Caleman 2012)**
- ΔH_vap is +5.6 % (ADR 0014): much closer than EMC.

**DMC**
- ΔH_vap is 50.23 ± 0.03 kJ/mol, against 38.0 ± 0.2 (NIST table, not in the ledger): +12.2 kJ/mol, or +32 %
  (`studies/2026-11-27_dmc-dhvap-calibration`).
- The liquid has the same temperature bias as EMC's, so this excess is a lower bound. No corrected value exists.
- EMC's excess, with the same protocol, is +12.7 kJ/mol. That study's reading, fixed before its runs: the over-cohesion
  is shared by the LigParGen carbonate types. DMC and EMC use the same LJ types.
- Together they are 70 % by volume of the Gruber solvent.

**Which term carries it (D2, 2026-12-21, `studies/2026-12-21_m1-emc-cohesion-terms`)**
- EMC's intermolecular energy per molecule is −14.64 ± 0.04 kJ/mol Coulomb and −37.89 ± 0.04 kJ/mol LJ.
- LigParGen's 1.14 charge factor adds 3.4 kJ/mol at fixed structure: 27 % of the 12.7 kJ/mol excess, or 24 % of the
  corrected 14.1. Without it, EMC would still be 9 to 11 kJ/mol too cohesive.
- **Reading:** the LJ part is the main suspect. D2 shows where the energy sits. It does not show which term is wrong;
  that takes a reference for each part (D3).
- **D3 (2026-12-22):** M1 overbinds EMC–EMC contact pairs by 7–15 % in total, less than its 31–35 % excess in ΔH_vap.
  Its parts compensate: the point charges miss two thirds of SAPT's elst + ind, and the LJ more than makes up for it. Charge
  penetration, which a fixed-charge model can carry only in its LJ, keeps this from naming the LJ as the faulty term.
- **Set B (2026-12-23):** DMC–DMC (ρ = 1.19 ± 0.10) and EC–EC (0.80 ± 0.12, M1's Caleman EC) both agree with SAPT2+/aDZ
  within the band, so by its fixed table the pair energies do not explain the excess cohesion; many-body effects and
  structure are next (D5). EC shows the same compensation of parts as EMC and DMC, so the pattern is generic and the LJ
  is not named. DMC's point estimate is above EMC's, but 12 pairs do not resolve it
  (`studies/2026-12-22_m1-dmc-ec-pairs/README.md` §8).

**Evidence against a simple "the LJ is wrong"**
- M0's EC has the same LJ σ and ε as EMC (checked in the reference packages), yet its ΔH_vap is only 1.7 % too high
  (ADR 0014). So these types do not over-bind in every molecule.
- Two explanations are open: in EC a too-weak Coulomb part may cancel a too-strong LJ part, or the fault is specific to
  the linear carbonates. Set B (EC–EC as control, DMC–DMC; F4 of #111) read 2026-12-23: both within the band. The pairs
  lean that way (DMC 1.19, EMC 1.15 against EC 0.80) but do not resolve it at 12 pairs each.

**Conformers (study `2026-12-21_m1-conformers-qm`, PR #112)**
- M1 misses the QM energy gaps between the conformers of EMC and DMC by 6 to 16 kJ/mol. The cis-trans error is mostly
  the C–O–C–O torsion. M1 also favours EMC's stretched ethyl conformer by 8 kJ/mol, through the Coulomb term.
- So the bonded terms are a second suspect. That study infers that they do not explain the over-cohesion, because M1 makes
  the polar conformers too rare. Their effect on the viscosity is untested.
- **For D3:** its pairs carry M1's own conformers. M1 and SAPT are compared at the same geometry, so the comparison is
  fair, but the sample is M1's liquid, not the real one.

### 5.2 What the salt adds is open

- **V-1:** the deviation rises from ×2.77 ± 0.20 (pure EMC, 25 °C) to ×4.2 ± 0.6 (1 M EC:EMC 3:7, 20 °C): a factor of
  1.5 ± 0.2. It contains the salt, but also the EC and the 5 °C.
- **Gruber electrolyte, 25 °C:** ×2.55 ± 0.51, within errors the same as pure EMC. No extra factor is visible there.
  - *Corrected 2026-12-22 (#119):* this read ×2.69 ± 0.33, an average that included run `T25_s2`, which fails the
    T_com check its study leaves out (`studies/2026-12-16_gruber-vc-viscosity-gk-T`, README §5). The reading is
    unchanged.
- So the share of the salt is not established. The viscosity of the salt-free solvent (D4) would settle it.

What points at the ions as a further error, whatever its size in η:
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

- **Same activation energy:** the model's fluidity (1/η) has the same activation energy as its conductivity: 24.9 ± 3.1
  (24.8 before #119) against 24.7 ± 3.2 kJ/mol. The measured values are 16.2 and 13.5, so the model is 1.5× and 1.8× too steep.
- **Walden test:** at 45 °C the conductivity deficit is explained by η. At 0 and 25 °C the test is not decisive, because
  the errors are too wide.
- **Reading:** a too-cohesive liquid has too high a barrier for viscous flow, and the ions inherit it. Nothing so far
  needs a separate, ion-specific temperature effect. The cold end (×4.2 at 0 °C) is where an over-deep attraction
  matters most.

## 6. Relation to what is decided

- **ADR 0027 (2026-12-19), "ab initio first":** experiment is held-out validation only. SC-7, the EMC refit to ρ and
  ΔH_vap, is stopped. R1 is the main route, and M1 stays the frozen control arm.
- **First campaign run:** R1 at 1 M, 25 °C, about 15 GPU days in double (delegated-2026-12-19 B1). It starts after C0,
  the R1 review and the #73 diagnosis, and, since 2026-12-21, after R1 has run on neat EMC and DMC (F3 of #111).
- **What this document adds:** a concrete list of what R1 must be shown to fix, on systems far cheaper than the anchor
  run:
  1. pure EMC cohesion and viscosity;
  2. the extra factor from the salt, if there is one;
  3. the temperature dependence.

## 7. Proposed diagnostics, cheapest first

| # | Diagnostic | Cost | What it separates |
|---|---|---|---|
| D1 | **Engine cross-check. Done 2026-12-22, reading A:** D_OpenMM / D_ucmd = 1.018 ± 0.014 on neat EMC, within 2 SE (`studies/2026-12-21_emc-openmm-crosscheck` §8). The engine is not the cause | done | engine against force field |
| D2 | **Per-term cohesion of M1's EMC. Done 2026-12-21:** 72 % LJ; the 1.14 factor carries about a quarter of the excess (§5.1) | done | where the cohesion sits |
| D3 | **M1 against SAPT2+/aug-cc-pVDZ** on 12 EMC–EMC contact pairs from the liquid (`studies/2026-12-21_m1-emc-pairs-qm`). **Done 2026-12-22: M1 overbinds the pairs**, ρ = 1.154 ± 0.052, of which up to about 8 % may be the QM level's own underbinding. The parts compensate (point charges a third of elst + ind, LJ 7 kJ/mol more attractive than exch + disp) and cannot name the faulty term alone, because of charge penetration. **Set B, 2026-12-23:** DMC–DMC 1.19 ± 0.10 and EC–EC 0.80 ± 0.12, both within the band: pair energies do not explain the excess; EC shows the same parts | done | whether M1 over-binds solvent pairs, and in which part |
| D4 | **The Gruber solvent blend without salt:** η of EC:DMC:EMC without LiPF₆. ΔH_vap of DMC is already known (§5.1). On hold: it needs a measured η, and the author decided against a new literature search | about 1 GPU day | the solvent's share of Gruber's ×2.5 at 25 °C (×2.7 before #119), against the salt's |
| D5 | **R1 on the same held-out tests before the anchor. Decided 2026-12-21, extended to DMC (F3 of #111):** ρ, ΔH_vap and η of neat EMC and DMC before the electrolyte point | a few GPU days in double | whether R1 fixes 5.1 and 5.2 before 15 GPU days go into the anchor |

D2 and D3 compare with experiment and QM only. No parameter is fitted from them (ADR 0027).

## 8. Questions for the author

**What the author wrote on 2026-12-21 (#105):** "go ahead, just note that the queue is currently down (another agent is
working on the queue to extend it). Lets work with the lit we already have and rather make more first principle
computations."
1. **Said:** no new literature search, so D4's blend viscosity is on hold. More first-principles work, so D2 and D3 go
   first.
2. **Decided on #111 the same day:** D5 runs before the electrolyte point, on EMC and DMC (F3). DMC–DMC and EC–EC pairs
   follow D3 (F4).
3. **Confirmed later that day, when asked directly:** the cross-check readings A/B/C with their 10 % boundary, and the
   corrected thermostat target of D1. No D1 run had started. (The agent's comment on #105 had already taken "go ahead" as
   the confirmation, although the author's words did not name the readings.)

**Was open:**
- Is "M1 is too viscous because of its solvent, mainly the linear carbonates EMC and DMC" the project's current reading,
  with D1 and D3 still pending? #112 states nearly this (§2 there) and calls it provisional until D1 has run.

**Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to
overrule.** Yes, as a provisional reading, in this wording:

> M1 is too viscous mainly because of its solvent: the linear carbonates EMC and DMC are 32–35 % too cohesive, and neat
> EMC is already 2.8× too viscous. Which term carries the excess is open (D3). The reading is provisional until D1 is
> read.

- **Why:**
  - The cohesion half does not depend on D1. ΔH_vap comes from energies that match OpenMM to 10⁻¹³ (M2a), with the
    temperature bias corrected (ADR 0020): EMC +35 %, DMC at least +32 % (§5.1). EC, the other 30 % of the solvent, is
    +5.6 %.
  - The viscosity half does depend on D1. But D1 resolves 2–5 %, and its reading C starts at 10 %, against a factor 2.8
    for neat EMC. Water's Green–Kubo η through the same GPU bridge agrees with Wu 2006 (V-1 condition 1, §3), which
    makes an engine error of that size unlikely.
  - The Gruber electrolyte at 25 °C is ×2.5 ± 0.5 (corrected, #119): within errors the factor of neat EMC
    (×2.77 ± 0.20). Only V-1's 1 M EC:EMC at 20 °C shows more (×1.5 ± 0.2 on top, with salt, EC and 5 K mixed).
  - It is a reading, not a parameter or a plan: ADR 0027, R1 and F1–F4 stay as decided. Editing this paragraph
    withdraws it.
- **Limits, stated with it:** "mainly" rests on 20–25 °C data; at 0 °C (×4.2) no neat-solvent value exists. DMC's
  evidence is its cohesion only; its viscosity was never computed. The LJ term is not part of the reading: D2 makes it
  the main suspect, D3 decides.
- **Rejected:**
  - Waiting for D1 and D3 before stating any reading. The cohesion evidence depends on neither, and D3 asks which term
    is wrong, not whether the solvent is.
  - Stating it without condition. D1 is the only independent test of the dynamics, and the viscosity half rests on it.
  - Naming the LJ now. D2 shows where the energy sits, not which term is wrong.
- **What would withdraw or change it:**
  1. **D1 reading C** (D_EMC from plain OpenMM differs from ours by more than 2 SE and 10 %): the reading is on hold,
     as §3 says for C. The ΔH_vap numbers stand.
  2. **R1 on neat EMC and DMC (D5, F3):** if R1 brings both ΔH_vap within ±1 kJ/mol and η of EMC within 20 %
     (scorecard bands of forcefield-iteration.md §6), but R1's electrolyte stays as far above the measured η as M1's,
     the salt is the main cause and this reading is wrong.
  3. **A salt-free solvent η near experiment** (D4, or neat EMC at 0 °C) while the electrolyte is ×4.2 at 0 °C:
     "mainly the solvent" then fails in the cold.
  4. **D3 refines, it does not falsify.** "Agrees" or "underbinds" on all 12 SAPT2+ pairs would move the cause from
     pair energies to many-body or conformer effects, still in the solvent model. "Overbinds", with the excess in the
     LJ part, would sharpen the reading to the LJ.


**D1 read on 2026-12-22: reading A** (ratio 1.018 ± 0.014, all runs valid). Withdrawal condition 1 did not occur, so the
reading is no longer provisional on D1. It stands as written; D3 can still sharpen it to a term, and conditions 2 and 3
still apply.

**Set B read on 2026-12-23** (DMC 1.19 ± 0.10, EC 0.80 ± 0.12, both within the band). With D3's "overbinds" for EMC,
condition 4 neither sharpens the reading to the LJ nor moves it: the pairs of the linear carbonates lean to overbinding,
but the cause of their excess cohesion is not settled at the pair level. The reading stands; D5 tests the many-body side.