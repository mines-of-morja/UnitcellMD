# PUB-0.1 — Inventory of results (2026-12-07)

Step PUB-0.1 of [roadmap.md](roadmap.md). Every number is copied from the named source, not recomputed.
Status column: **expl** = exploration (not a production set per publication.md rule 1); nothing is production yet.

Model throughout, unless stated: **M1**, i.e. EC from Caleman 2012 OPLS-AA types; EMC, DMC (VC) from LigParGen 1.14*CM1A-LBCC;
Li⁺ JJ06; PF₆⁻ CL&P; ζ = 0.75 (ADRs 0009, 0014).

## 1. The solvent: too cohesive, too dense, too viscous

| quantity | model | experiment | deviation | n | source | status |
|---|---|---|---|---|---|---|
| ΔH_vap EMC, 25 °C | 53.17 ± 0.04 kJ/mol (1 fs; 54.56 corrected to BAOAB, ADR 0020) | 40–41 ± 1 (Goldberg 2026 40.35, read per delegated-2026-12-07 N7) | **+31 %** | 3 gas seeds, SC-1 liquids | `studies/2026-11-27_emc-dhvap-baseline` | expl |
| ΔH_vap DMC, 25 °C | 50.23 ± 0.03 kJ/mol | 38.0 ± 0.2 (NIST, not in the ledger) | **+32 %** | 3 gas seeds | `studies/2026-11-27_dmc-dhvap-calibration` | expl |
| cohesion split, EMC | intermolecular −52.24 kJ/mol, of which LJ −37.68 (72 %) | — | — | 3 seeds | `docs/research/emc-literature/cohesion_split.json` | expl |
| ρ pure EMC / EC / DMC | +2.8 % (25 °C) / −3.4 % (40 °C) / +2.3 % (25 °C) | Lehnert SI Table S2 | | | `docs/research/solvent-densities` | expl |
| ρ salt-free EC:EMC 3:7, 20 °C | 1.12168 ± 0.00025 g/cm³ | 1.09047 (Landesfeind fit, c = 0) | **+2.86 %** | 3 packings | `studies/2026-11-28_solvent-density-M1` (V-4) | expl |
| η pure EMC, 25 °C | 1.80 ± 0.13 mPa s | 0.65 | **×2.8** | 12 segments | `studies/2026-11-28_v1-viscosity-gk/result/viscosity.json` (V-1) | expl |
| η 1 M LiPF₆ EC:EMC, 20 °C | 12.8 ± 1.7 mPa s | 3.05 | **×4.2** | 12 segments, 5.4 ns analysed | same | expl |

The ΔH_vap ratio of DMC to EMC excess is 0.97, so the over-cohesion belongs to the shared LigParGen carbonate types, not to one
molecule.

## 2. The electrolyte: density right by cancellation

| quantity | model | experiment | deviation | source | status |
|---|---|---|---|---|---|
| ρ 1 M EC:EMC, 20 °C | 1.1970 | 1.1813 (Landesfeind fit, ±0.6 %) | +1.33 % | SC-4, `studies/2026-11-27_density-concentration-M1` | expl, 1 run per point |
| ρ 0.1 / 2 / 3 M, 20 °C | 1.1306 / 1.2690 / 1.3365 | 1.0997 / 1.2738 / 1.3639 | +2.81 / −0.38 / −2.01 % | same | expl |
| dρ/dc | 0.0710 ± 0.0009 g cm⁻³ M⁻¹ | 0.0912 | **−22 %** | same | expl |
| dρ/dT (1 M) | −0.001081 g cm⁻³ K⁻¹ | −0.00109 | right | same | expl |
| V_φ(LiPF₆), 1 → 3 M | 68.0 → 71.6 cm³/mol | 55.7 (linear fit) | too large, growing with c | V-4 | expl |
| ρ Gruber mix, 1 M, 25 °C | 1.2298 ± 0.0003 | 1.22916 (Gruber 2026 SI1) | **+0.05 %** (box at 1.029 M) | `summary_260412`, 3 NPT replicas | expl, ADR 0020 protocol |

Reading (SC-4/V-4): the solvent is ~3 % too dense, each mole of salt adds too little density, and the two cancel near 1 M.

## 3. Transport: about half the measured conductivity

| quantity | model | experiment | deviation | source | status |
|---|---|---|---|---|---|
| κ 1 M EC:EMC, 20 °C, formal charges | 0.26 ± 0.08 (1×), 0.44 ± 0.01 (2×), 0.39 ± 0.07 (8×) S/m | 0.84 (Landesfeind 2019) | **about −50 %** | V-2, `docs/research/finite-size/v2.json` | expl, pre-ADR 0020 |
| κ_NE same | 0.50, 0.50, 0.52 S/m | — | κ_NE/κ_exp ≈ 0.6 | same | expl |
| κ Gruber mix, 25 °C, formal | 0.545 ± 0.071 S/m | 1.109 ± 0.004 | **−51 %** | `summary_260412`, 6 × 20 ns | expl, ADR 0020 |
| κ_NE Gruber | 0.673 ± 0.015 S/m | — | −39 % | same | expl |
| D(Li⁺), D(PF₆⁻) Gruber | 0.673 ± 0.017, 1.068 ± 0.024 ×10⁻¹⁰ m²/s | (no measured D in hand) | — | same | expl |
| t₊ Gruber (COM / solvent frame) | 0.56 ± 0.19 / 0.50 ± 0.21 | — | too noisy | same | expl |
| t₊ 1 M EC:EMC (COM, pilot) | 0.29 ± 0.11 | 0.343 (eNMR, via Lehnert) | — | transport pilot | expl |
| Stefan–Maxwell Đᵢⱼ Gruber | all undetermined (1/Đ within 2 s.e. of 0) | — | — | same | expl |

Reading: κ_NE is already well below experiment, so the deficit is mobility (a too-viscous solvent), not ion association.
Collective quantities (κ, t₊, Đ) scatter strongly at 20 ns per segment; self-diffusion is well determined (1–3 %).

## 4. Li⁺ solvation: set by the EC carbonyl model

| per Li⁺, 1 M EC:EMC, 20 °C | M0 (LigParGen EC) | M1 (Caleman EC) | experimental bound | source | status |
|---|---|---|---|---|---|
| EC carbonyl O within 0.28 nm | 0.444 ± 0.012 | 0.973 ± 0.010 | 2.2 ± 0.1 (DRS, Self 2024) | trial T2, 3 seeds each, 5 ns | expl, pre-ADR 0020 |
| EMC carbonyl O within 0.28 nm | 3.58 ± 0.02 | 3.29 ± 0.03 | — | same | expl |

The EC model alone doubles the EC count in the shell (34 SE). Both models stay far below the DRS bound.

## 5. What exists only as a method check (not a result about electrolytes)

- Engine: bitwise CPU reproducibility, OpenMM agreement to 10⁻¹³, argon and SPC/Fw water validation (rung W), the ADR 0020
  temperature protocol (V-3).
- Analysis: TDF method target 1 passed (LJ mixture); target 2 (NaCl) on hold. Green–Kubo η validated on water (V-1).
- QM: Li⁺–carbonate MP2 binding reproduces Olguin 2016; AI-1 S66 gate 1 passed.

## 6. Gaps between this and a production set ([publication.md](../research/publication.md) rule 1)

1. **Protocol:** SC-4, T2, V-2 and the pilot predate ADR 0020 (slow modes +3.4 K at 1 fs). Only the Gruber runs and V-1
   use it. Production runs need the current protocol.
2. **Engine:** at least four engine builds across the studies (`2ea7e82`, `c9098de`, `c2cc427`, `36b2837`). Production needs one
   tagged release.
3. **Replicas:** SC-4 has one run per point; T2 and ΔH_vap have 3 seeds; rule 2 asks for ≥ 4 independent packings.
4. **Collective transport is noise-limited:** κ and t₊ scatter by a factor of 2–5 between 20 ns segments. A paper-grade κ needs
   either much more sampling or the finite-size/box-size route of V-2 with more runs. This is the largest compute item.
5. **References:** the ΔH_vap of DMC (NIST) and the EMC working range are not all in the ledger. The Gruber 2026 data need a
   ledger entry and a check of what may be published.
6. **η of the Gruber mix** is not simulated (N4 of delegated-2026-12-07: ~28 GPU h, needs the unpushed engine `ucmd-engine-visc`).

## 7. What the data say, in one paragraph (the candidate claim, revised)

The open OPLS-AA carbonate model (LigParGen types) is about 30 % too cohesive (ΔH_vap of EMC and DMC). That shows up only
weakly in the density (+3 % neat), and in the 1 M electrolyte the density error cancels against the salt's volume, so the
standard first check (density) passes. Transport does not: the solvent is 3–4× too viscous, self-diffusion and κ_NE are too low,
and κ is about half the measured value in two different electrolytes (EC:EMC at 20 °C, EC:DMC:EMC + VC at 25 °C). The Li⁺ shell
composition is set by the EC carbonyl model. **Proposed message:** "density agreement is not validation; ΔH_vap and η are the
tests that catch the error". That differs from the earlier hypothesis ("κ right for the wrong reason"), which came from
Lehnert's model; in our open model κ is not right.

**Questions this raises for P0.2 (novelty):** is the ~30 % over-cohesion of LigParGen/OPLS-AA linear carbonates already
reported? Do other OPLS-based electrolyte studies report κ ≈ ½ experiment, or match it through ζ or other scaling?
