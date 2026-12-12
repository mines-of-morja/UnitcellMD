# Experimental targets T1–T8 (POL-T)

- **Label:** reference data for the scorecard of iteration 2
  ([polarizability.md](../../design/polarizability.md) §2), 2026-12-11. Experiment is the test, never a fit target.
- **Table:** [`targets.json`](targets.json), built by `python3 -I build_targets.py` from the ledger
  (`../summary/literature.json`). `--check` says whether it is current. Tests: `pytest docs/research/targets`.
- **No number is typed here by hand:** every row names its ledger entry, and computed rows name their equation.

## How to read a row

- `kind`: **measured** (printed by the paper that measured it), **quoted** (printed by a paper that quotes another one
  we have not read), **fit** (the paper's printed fit, evaluated here), **derived** (ours, from printed numbers), **gap**
  (no source; the value is null).
- `primary`: the row to score against. The other rows are cross-checks.
- `uncertainty` says what the number is. "Rounding" is the worst case of the printed digits of a fit, computed here.

## What is covered

| # | quantity | band (§2) | primary reference | states covered | limit |
|---|---|---|---|---|---|
| T1 | density | ±1 % | Landesfeind 2019 fit | 0.5–2 M, 10–40 °C, all | known to about ±0.6 %, half the band |
| T2 | viscosity | ±20 % | Logan 2018 | 0 and 1 mol/kg, 10–40 °C | nothing over c at 20 °C |
| T3 | conductivity | ±15 % | Landesfeind 2019 Eq. 15 | 0.5–2 M, 10–40 °C, all | error bars 3 %; rounding up to 8 % at 2 M, 10 °C |
| T4 | t₊ | ±0.1 | Landesfeind 2019, measured 0.16 | 1 M, 20 °C | **the same paper's fits give 0.12 and 0.22** |
| T5 | thermodynamic factor | ±25 % | Landesfeind 2019 Eq. 21 | 0.5–2 M, 20 °C | **1.44 or 2.07 from the same data** |
| T6 | self-diffusion | ±20 % | neat EC, neat DMC only | neat 25 and 40 °C | **no D₊ or D₋ for this electrolyte** |
| T7 | neat ρ, ΔH_vap, η | ±1 %, ±1 kJ/mol, ±20 % | several | EC 40 °C; EMC, DMC 25 °C | EMC ΔH_vap derived; EC ΔH_vap unchecked |
| T8 | dielectric constant | ±15 % | Borodin 2009 (quoting) | EC 40 °C, DMC 25 °C | **EMC is a gap** |

T1 and T3 cover every state point of the plan's §6.

## Where the reference is weaker than the band

1. **T5.** At 1 M, 20 °C Landesfeind's per-temperature fit (Eq. 21) gives 1.44, and the all-temperature fit of the same
   points (Eq. 19) gives 2.07. Rounding explains at most 0.49 of the 0.63 between them. Nyman 2008 gives 1.99 at 25 °C.
   Eq. 21 is primary because the authors call it more reliable at a single temperature. A model at 2.0 would fail against Eq. 21
   and pass against the other two.
2. **T4.** Measured 0.16, fits 0.12 and 0.22: the spread is the width of the band. Eq. 20 cannot be evaluated from its
   printed digits.
3. **T2 over c.** Bergstrom 2021 (30 °C) is 23 % above Logan at 1 mol/kg. Two laboratories differ by more than the band.

## Corrections to the plan's §2

- **Landesfeind 2019 measured no viscosity** (named for T2) **and no self-diffusion** (named for T6). Their D± is the salt diffusion
  coefficient. It is in the table as a secondary row; comparing with it needs the Onsager matrix and the thermodynamic factor.
- **Nyman 2008 Table 3 misprints a sign** in the thermodynamic factor. As printed it is negative near 1 M. Fig. 9 of the paper prints the
  polynomial with the right sign, and that one is used.

## The R0 reproduction gate (POL-D4)

`r0_reproduction` holds OPLS&Pol's own neat-liquid numbers (SI Tables 12 and 13) with the experimental values and the sources they cite:

| | ρ model | ρ experiment, as cited | D model, 10⁻⁹ m²/s | D experiment, as cited |
|---|---|---|---|---|
| EC | 1.3158 | 1.321 (Xu 2004) | 0.3164 | 0.800 (Hayamizu 1999) |
| EMC | 1.0266 | 1.01 (Li 2024) | 0.9150 | none |
| DMC | 1.0670 | 1.063 (Xu 2004) | 1.5730 | 2.600 (Hayamizu 1999) |

- **EC's run temperature is not printed.** SI Fig. 23 and Fig. 32 give 298.15 K for EMC and DMC; Fig. 23 has no neat-EC box. EC melts near 36 °C, so
  it may have run as a supercooled liquid. POL-D4 has to choose EC's temperature before its run.
- **Their D are still low:** EC by 60 %, DMC by 39 % against the values they cite. R0 cannot meet T6's ±20 % for neat EC if it reproduces
  their number at the same temperature. Their boxes hold 200 molecules and no finite-size correction is mentioned.
- Borodin & Smith quote the same Hayamizu paper at 313 K (EC) and 303 K (DMC), not 298 K.

## Gaps

The list is in `targets.json` (`gaps`). The sources that would close them, none of them read:

- T6: Capiglia et al., J. Power Sources 81–82, 859 (1999): ⁷Li and ¹⁹F self-diffusion in EC:EMC 2:8 (Nyman 2008, ref. 4).
- T8: Hall, Self, Dahn, J. Phys. Chem. C 119, 22322 (2015): neat EMC.
- T7, T8: the primaries behind the quotations (Hayamizu 1999; Barthel & Gores 1998; Neuhaus 2018).
- T3–T5: Landesfeind's measured points (decision 8 in [publication.md](../publication.md)), or a digitization of their Figs. 8–10.
