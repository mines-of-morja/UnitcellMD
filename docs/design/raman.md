# Raman spectrum from the trajectory (design; decided under delegation 2026-12-03, see docs/decisions/delegated-2026-12-03.md D1; nothing implemented)

**Continued in** [A8-spectra-and-stefan-maxwell.md](A8-spectra-and-stefan-maxwell.md) (2026-12-04): where it lives, IR, Stefan–Maxwell, GUI, acceptance tests, open questions.

**Why a design first (CLAUDE.md):** the engine has no polarizability, and classical fixed-charge MD gives no
Raman intensity by itself. A spectrum needs the time series of the system polarizability tensor α(t).

## Options
| | Route | Needs | Limits |
|---|---|---|---|
| A | Bond-polarizability model: α = Σ bond α‖,α⊥ along bond vectors (Wolkenstein) | literature bond parameters per bond type (to cite, none invented) | crude; no environment effects, e.g. Li⁺-induced band shifts come only from the force field's frequencies |
| B | Per-molecule QM α derivatives (Psi4, `tools/qm`): ∂α/∂Q for the normal modes of EC, DMC, EMC, VC, PF₆⁻, projected on MD geometries | Psi4 runs (Docker), method choice needs the author | best for intensities per band; a classical frequency is the OPLS one (harmonic, not DFT) |
| C | Drude/induced dipoles | route C of the ion model; engine + spec + bridge work | large effort; changes the whole force field |

Recommendation: B for the molecules, A as cross-check; C is a separate phase (ADR needed).

## Data and analysis
- Separate segment: 100 ps NVE (or NVT) from an equilibrated frame, positions every **2 fs** (Nyquist 8 ps⁻¹ ≈ 8300 cm⁻¹ at 2 fs; 4 fs would still cover 4000 cm⁻¹ but aliases C–H at 3000 only just) ≈ 8 GB at 12.9k atoms, float32.
- `ucmd-analysis`: new module `raman`: α(t) → I_VV and I_VH(ω) = FT of ⟨δα(0)δα(t)⟩, with a window, quantum correction factor (ω/(1−e^{−ħω/kT})) stated, and the molecule-resolved parts.
- Validation first: gas-phase single molecule vs Psi4 harmonic Raman activities; PF₆⁻ ν₁ (≈ 741 cm⁻¹) and EC ring bands (893/715 cm⁻¹, free vs Li⁺-bound 904/730, `li-shell-experiments.md`) as the liquid-phase check.

## Open questions
1. Route (B + A recommended). 2. QM level for α derivatives. 3. Is relative intensity per band enough, or absolute?
