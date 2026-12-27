# Two solvents in the VOL frame: size of the Eq. 3 approximation (review RV-4)

- **Label:** estimate, 2026-12-24, for ucmd-analysis#1. **Proposed, not approved.** No new run and
  no new data: trial T1's committed block values and ledger entries only.
- **Command:** `python3 docs/research/vol-two-solvents/estimate.py docs/research/vol-two-solvents/estimate.json`
  (stdlib only; output `estimate.json`).

## Question

Eq. 3 of [design A1.5](../../design/A1.5.md) (§2.2) writes the volume-averaged transference number
of EC + EMC as t₊^VOL = c₀ν₀ t₊^SOL + c₋ν₋, with the mass-weighted solvent velocity of
[ADR 0013](../../decisions/0013-transference-frames.md) item 2. ucmd-analysis implements it in
`frames.py` (`vol_from_sol`). Review item RV-4 says that the first form of Eq. 3,
c_EC ν_EC t₊^EC + c_EMC ν_EMC t₊^EMC + c₋ν₋, equals the second only for equal partial specific
volumes, and that the error is about 0.02 on the pilot, above the A/B band of 0.010.

## Algebra (checked)

t₊ is linear in the frame weights (A1.5 Eq. 1; T1 (c) confirmed it to 2e-13). In the volume frame
the solvent weights are c_s ν_s. Their sum is c₀ν₀ = 1 − c_e ν_e, so the exact value is
c₀ν₀ (φ_EC t₊^EC + φ_EMC t₊^EMC) + c₋ν₋, with φ_s = c_s ν_s / c₀ν₀ the volume fraction of s within the
solvent. Eq. 3 puts the mass fractions w_s there instead, because t₊^SOL = w_EC t₊^EC + w_EMC t₊^EMC.
Since φ_EMC − w_EMC = −(φ_EC − w_EC):

> δ = t₊^VOL(exact) − t₊^VOL(Eq. 3) = c₀ν₀ (φ_EC − w_EC)(t₊^EC − t₊^EMC).

φ_EC = w_EC holds exactly when ν_EC/M_EC = ν_EMC/M_EMC. **RV-4's algebra is right.**

## Inputs

| input | value | source |
|---|---|---|
| per-block t₊^EC, t₊^EMC, t₊^SOL, t₊^VOL (A, B), c_e | T1 pilot, 5 blocks | `../trials/T1/t1_result.json` (T1-tplus-frames.md:34-42) |
| ν_e | 55.7 cm³/mol | the same file; T1-tplus-frames.md:17 (Landesfeind fit, 20 °C) |
| w_EC (EC mass fraction within the solvent) | 0.29974 | recovered from T1 as (SOL − EMC)/(EC − EMC); the same in all five blocks to 2.5e-13; nominal 0.3 (3:7 w:w, T1-tplus-frames.md:8) |
| A/B band | 0.0100 | T1 `a_delta_AB`; ADR 0013:14 |
| ρ_EC, ρ_EMC (four readings) | see the table below | ledger `lehnert2025_si_table_s2_component_densities` (RV-4's numbers, `solvent-densities/README.md:13-15`), `caleman2012_ec_oplsaa` (EC, 312.15 K, DIPPR, `checked_vor` false), `density_dmc_emc_ec_fluid2018` (EC, 318.15 K, `checked_vor` false), `oh2018_table1_emc_density_nd` (EMC, 298.15 K, `checked_vor` true) |
| ρ_EC, ρ_EMC of the model (added 2026-12-27) | M1 EC 39 °C (1 fs), LigParGen EMC 25 °C (0.5 fs) | `../density-c-T/v4.json` `ideal_mixing` (V-4, `studies/2026-11-28_solvent-density-M1`): the model's own densities, not a ledger entry. The pilot is M0; its EMC is the same LigParGen EMC, its EC is not |
| ρ₀ check | p₁ + p₃T | ledger `landesfeind2019_density_fit_ec_emc_3_7` |
| stress case for ideal mixing (added 2026-12-27) | ν₀ = 87 cm³/mol, 3:7 solvent in the electrolyte, 25 °C; M_EC, M_EMC from the formulas | ledger `nyman2008_partial_molar_volumes_ec_emc` (`checked_vor` true; the entry notes it is not usable for ρ₀), `iupac_atomic_weights` |
| scenario only | t₊^EMC/t₊^EC = 1.24 ± 0.25 (eNMR), 1.48 ± 0.21 (MD) | Fang 2023 as read in A1.5.md:45. **Not in the ledger**, one reading, EC:EMC 1:1 v:v |
| scenario only | t₊^SOL(1 M) = 0.331 | ledger `lehnert2025_tplus_com_sol_fit_ec_emc` (SI Table S6) |

No ledger entry gives the partial molar volumes of EC and EMC **in the electrolyte**. Nyman 2008
give one for the 3:7 solvent taken as one species (87 cm³/mol), not per solvent. The estimate
uses the pure liquids (ideal mixing): φ_EC = (w/ρ_EC) / (w/ρ_EC + (1 − w)/ρ_EMC).

## Result

c₀ν₀ = 0.9450 (pilot box, 0.987 mol/L); t₊^EC − t₊^EMC = 0.454 ± 0.379 (T1).

| densities | ρ_EC | ρ_EMC | φ_EC | φ_EC − w_EC | c₀ν₀(φ − w) | δ (block mean ± SE) | \|Δt\| at which \|δ\| = band |
|---|---|---|---|---|---|---|---|
| Table S2 (RV-4's inputs) | 1.3210 | 1.00600 | 0.2458 | −0.0539 | −0.0509 | **−0.0231 ± 0.0193** | 0.196 |
| measured, EC 39 °C | 1.3214 | 1.00688 | 0.2459 | −0.0538 | −0.0508 | −0.0231 ± 0.0193 | 0.196 |
| measured, EC 45 °C | 1.3157 | 1.00688 | 0.2467 | −0.0530 | −0.0501 | −0.0228 ± 0.0190 | 0.199 |
| EC extrapolated to 20 °C ᵃ | 1.3395 | 1.00688 | 0.2434 | −0.0563 | −0.0532 | −0.0242 ± 0.0202 | 0.187 |
| model M1, own pure liquids ᵇ | 1.3193 | 1.03732 | 0.2518 | −0.0479 | −0.0453 | −0.0206 ± 0.0172 | 0.220 |

ᵃ Linear through the two measured EC points to 293.15 K: a supercooled liquid, my extrapolation.
EMC stays at 25 °C (no 20 °C value in the ledger).
ᵇ Added 2026-12-27: the densities of the model's own pure liquids (row above in the inputs).

- **Sensitivity to the source of the volumes (2026-12-27):** only ρ_EMC/ρ_EC enters φ_EC, and
  d[c₀ν₀(φ_EC − w_EC)]/d ln(ρ_EMC/ρ_EC) = c₀ν₀ φ_EC(1 − φ_EC) = 0.175. So 1 % in the density ratio
  moves the coefficient by 0.0018. Over the five readings it lies in −0.053 … −0.045, and δ on the
  pilot moves by 0.004, well inside its SE (0.019) and below the band. M0's own EC (LigParGen,
  −3.4 % at 40 °C, `../solvent-densities/README.md`) and EMC (+2.8 % at 25 °C) would lower the
  ratio by about 6 % and give about −0.041 (my arithmetic with the slope above). The source of the
  ν_s matters much less than t₊^EC − t₊^EMC, which sets δ.

- On the pilot, t₊^VOL(A) is 0.2426 ± 0.1193 by Eq. 3 and 0.2195 ± 0.1107 with the volume split
  (ideal mixing, EC 39 °C). B is lower by the same 0.0100 in both.
- **Check of ideal mixing (total only):** ρ₀ at c = 0 and 25 °C is 1.0842 g/cm³ by ideal mixing
  and 1.0850 from Landesfeind's fit (−0.07 %, inside the fit's rounding of ±0.0065). The fit is
  extrapolated below its 0.1 M range. This tests the total volume of the solvent, not how it
  splits between EC and EMC; the split is what δ depends on.
- **Nyman 2008 disagrees with ideal mixing (added 2026-12-27, review finding D2):** their partial
  molar volume of the 3:7 solvent in the electrolyte, 87 cm³/mol at 25 °C, is 4.05 cm³/mol (4.4 %)
  below ideal mixing of the measured pure liquids (91.05, M₀ = 98.71 g/mol, x_EC = 0.336). The
  ledger entry notes the 87 is not usable for ρ₀ (it implies ρ₀ 4.6 % above Landesfeind's fit),
  so it is a stress case, not a correction. Where the deficit sits sets φ_EC
  (`estimate.json` `nyman_stress_case`):

  | deficit | φ_EC | c₀ν₀(φ − w) | δ on the pilot |
  |---|---|---|---|
  | none (ideal mixing, EC 39 °C) | 0.2459 | −0.0508 | −0.0231 ± 0.0193 |
  | on EC only | 0.2109 | −0.0840 | −0.0382 ± 0.0319 |
  | on EMC only | 0.2574 | −0.0400 | −0.0182 ± 0.0152 |
  | in proportion to the volumes | 0.2459 | −0.0508 | −0.0231 ± 0.0193 |

  So a deficit of this size could move the coefficient from −0.051 to between −0.084 and −0.040.
  Its sign stays; δ stays unresolved on the pilot in every case. Electrostriction around Li⁺,
  which prefers EC (A1.5 §2.3), would put more of a deficit on EC.
- **Scenario, not a result:** with Fang's ratio and Lehnert's SOL fit, t₊^EC − t₊^EMC ≈ −0.07 (eNMR)
  or −0.12 (MD). Then δ = +0.0035 (−0.0002 … +0.0061) or +0.0060 (+0.0038 … +0.0078): below the
  band, and of the **opposite sign** to the pilot. In Fang's data Li⁺ drags EC preferentially
  (A1.5.md:44-45), so t₊^EC < t₊^EMC; the pilot has the reverse, unresolved.
- **Production runs:** with errors about 3× smaller (T1-tplus-frames.md:25), the SE of δ would be
  about 0.006.

## Reading

1. **RV-4 holds**, with its own inputs and with the measured densities: δ = −0.023 ± 0.019 on the
   pilot, i.e. Eq. 3 is 0.023 higher than the volume split. The central value is 2.3× the A/B
   band. The sign follows from EC being denser than EMC (φ_EC < w_EC) and t₊^EC > t₊^EMC on the
   pilot.
2. Like T1 (b), δ is **not resolved** (1.2 SE). Its size is set by t₊^EC − t₊^EMC. The
   coefficient c₀ν₀(φ_EC − w_EC) is well determined under ideal mixing: −0.050 to −0.053 for the
   four density readings. δ exceeds the band when |t₊^EC − t₊^EMC| > 0.19 to 0.20. The pilot's central value (0.45) is
   above that; Fang's ratios (0.07 to 0.12) are below it.
3. Ideal mixing is an assumption. Li⁺ solvation compresses its shell (electrostriction; Marcus &
   Hefter 2004, §6.1.2, as cited in A1.5 §4), and Li⁺ prefers EC (A1.5 §2.3). So EC's partial
   molar volume in a 1 M electrolyte may differ from the pure liquid. The ledger has no value to
   test this.

## Options for the author

- **(a) Keep Eq. 3.** State in ADR 0013 and A1.5 §2.2 that it approximates the volume split by
  the mass split, and give its size: c₀ν₀(φ_EC − w_EC) ≈ −0.05 times t₊^EC − t₊^EMC. Lehnert's
  printed frame rules write one solvent "0" with c₀ν₀ and ω₀ (main Eq. 9, ledger
  `lehnert2025_frame_rules_d_pm`), and they use one solvent volume for the mixture (one 25 °C
  EC:DEC value, SI §S1.5; A1.5 §3). So Eq. 3 is the closest form to theirs; how they weight EC
  and EMC inside the solvent is not printed.
- **(b) Use the volume split.** ucmd-analysis PR #21 adds it as an
  opt-in: `transport(..., solvent_volumes={...})` returns `t_plus_VOLsp_A/B`, and no default
  output changes. It needs a ν_s for each solvent, with its source. Candidate sources, none chosen:
  1. the pure-liquid molar volumes M_s/ρ_s (ideal mixing, as here; the same assumption ADR 0025
     uses for number densities);
  2. partial molar volumes from our own NPT runs at two or more EC:EMC ratios (needs runs and the
     queue);
  3. measured partial molar volumes of EC and EMC in LiPF₆ electrolytes (none in the ledger; a
     literature task).
- In both cases the t₊^VOL values reported so far (T1: 0.243 ± 0.119 for A, 0.233 ± 0.119 for B)
  stay on record, with a dated note saying which split they used.

## What the project's records already decide (2026-12-27; proposed, not approved)

A reading of the existing records, so that the author's choice between (a) and (b) is made on
what is already fixed and what is not.

1. **`t_plus_VOL_A/B` is the volume frame with EC + EMC lumped into one solvent**, and the
   records chose that form. ADR 0013 item 3 names ν_e as VOL's only volume input, and its
   consequences route every comparison across frames through Eq. 3. PLAN.md A1.5 asks for
   Lehnert's Eqs. 7–9, whose rules have one solvent "0" (Table S4: SOL = δ₀ᵢ; main Eq. 9 with c₀ν₀
   and ω₀; ledger `lehnert2025_frame_rules_d_pm`), with one EC:DEC solvent volume (A1.5 §3, SI
   §S1.5). A1.5 §8 approved the implementation as built, and the wiki (Transport-Theory, "Reference
   frames for t₊") already states that the code treats the solvents as one species. So (a)'s
   statement corrects the second "=" of Eq. 3. It does not change the method, and the values
   reported so far keep their meaning.
2. **Each reference needs its own form.** Lehnert's MD value (0.373) has one solvent component,
   so Eq. 3 is the closest form to it. That their solvent velocity is mass-weighted is inferred, not printed: Eq. 2
   reproduces their SOL fit from their COM fit (ADR 0013 item 2). eNMR (0.343) measures in a cell of
   fixed volume (ADR 0013, context), i.e. in the volume split of A1.5 §2.1 (weights c_jν_j over EC,
   EMC, +, −; Kilchert 2023 Eqs. 5–6). ADR 0013 item 1 compares each frame only with data in the
   same frame, and PLAN.md A2.4 compares t₊^VOL(c) with both Lehnert's MD and eNMR. So A2.4 needs
   Eq. 3 against Lehnert's MD, and against eNMR either the volume split or Eq. 3 with δ stated
   beside it.
3. **When the split becomes necessary is also fixed.** ADR 0013 item 4 and A1.5 §8 put the
   per-solvent frames into step 2, which is designed when a production result resolves the EC and
   EMC frames. δ is proportional to t₊^EC − t₊^EMC, so the same trigger applies to δ. |δ| exceeds
   the band only for |t₊^EC − t₊^EMC| > 0.20 (ideal mixing; 0.22 with the model's densities) or
   > 0.12 (the Nyman stress case with the deficit on EC). If production does not resolve the
   difference, δ is not resolved either.
4. **No record decides the source of the ν_s (a scope gap).** A1.5 §3 lists ν₀ and ν_e only. "ν
   from our own ρ(c, T)" (A1.5 header; publication.md decision 10) cannot split ν₀: ρ(c) at a fixed
   EC:EMC ratio gives only ν₀ = x_EC ν_EC + x_EMC ν_EMC. The decision belongs in the step-2 part of
   A1.5 (§3, inputs) and in ADR 0013 item 3. Candidates, with the size of their effect:
   - the model's own pure liquids by ideal mixing (V-4 has them for M1; for M0, the pilot's model,
     the EC density is committed only as a deviation). Coefficient −0.045 for M1;
   - the ledger's pure-liquid densities by ideal mixing, as ADR 0025 does for number densities.
     Coefficient −0.050 to −0.053;
   - the model's own NPT runs at two or more EC:EMC ratios at the same c. These give the model's
     true partial molar volumes and test ideal mixing (GPU, through the queue);
   - measured per-solvent partial molar volumes in LiPF₆ electrolytes. None is in the ledger, so
     finding one is a literature task.

   **Recommendation (not decided):** the model's own pure liquids by ideal mixing, with the ledger
   densities as a cross-check. The reasons:
   - a frame transformation of a model trajectory needs the model's own volume frame;
   - ν_e already comes from the model's own ρ(c) (publication.md decision 10, gruber-campaign.md
     §6.4, design A11);
   - `volume_closure` (ucmd-analysis PR #21) then tests ideal mixing within the model.

   The choice of densities moves the coefficient by less than 0.008. Ideal mixing itself is the
   larger uncertainty: −0.040 to −0.084 in the Nyman stress case. So the two-ratio runs are worth
   doing only if production resolves t₊^EC − t₊^EMC.
5. **The Gruber electrolyte** (EC, DMC, EMC, VC; gruber-campaign.md §6.4) uses the same lumped VOL.
   There the difference is c₀ν₀ Σ_s (φ_s − w_s) t₊^(s), which ucmd-analysis PR #21 tests with three
   solvents. Its t₊ has no measurement and is reported without a band (§7), so this needs nothing
   now beyond the statement.
