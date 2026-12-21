# A11: salt diffusion coefficient D± from the Onsager matrix and the TDF (design entry)

- **State:** entry written 2026-12-14 on the request of the review in UnitcellMD#82 ("a short design
  entry"). The code is on ucmd-analysis `main` (`salt_diffusion.py`, CLI `transport --tdf`, from
  `jo/a11-salt-diffusion`, merged in ucmd-analysis#13). Nothing here is approved by the author.
- Items marked "mine" are my own derivations, not printed equations.

## 1. What it computes

The Fickian salt diffusion coefficient D± of a binary 1:1 salt, the D_e(c) of Newman-type cell models,
from the ion block of the Onsager matrix (Einstein form, `transport`) and the thermodynamic factor.

With the Onsager coefficients L⁰ in the solvent-fixed frame (fluxes J_i = −Σ_j L⁰_ij ∇μ_j), zero current
and μ_salt = μ₊ + μ₋ = 2 k_B T ln(c f±) (mine, standard) the salt flux is J_salt = −D± ∇c with

> D± = (2 k_B T · TDF / c) · (L⁰₊₊ L⁰₋₋ − (L⁰₊₋)²) / (L⁰₊₊ + L⁰₋₋ − 2 L⁰₊₋),
> TDF = 1 + d ln f± / d ln c   (molarity basis, Newman's normalisation)

L in 1/(J m s), c the salt number concentration in 1/m³, so D± is in m²/s. The relation to Lehnert 2025
Eq. 6 is the same expression written with Lehnert's TDF; see section 3.

## 2. Frame: from COM to the solvent frame

`transport` gives L in the barycentric frame. With Σ_i M_i J_i^M = 0 and the solvent merged to one
mass-weighted pseudo-species 0 (the SOL frame of `frames.py`), J⁰_i = J^M_i − (c_i/c₀) J₀^M and
J⁰ = T J^M with T_ij = δ_ij + c_i M_j/(c₀ M₀) (mine). For a 1:1 salt c_i M_j/(c₀ M₀) = ω_j/ω₀, with the
mass fractions ω of `frames.py`, and L⁰ = T L^M Tᵀ. The t₊ of the transformed L⁰ is Eq. 2 of the frames
note, t₊^SOL = (t₊^COM − ω₋)/ω₀, which `sol_from_com` checks independently.

D± here is in the solvent-velocity frame (Newman's convention). Restricted-diffusion experiments measure
in the volume-average frame (Newman and Chapman 1973); the difference is second order for dilute salt
and is stated, not corrected.

## 3. The TDF convention (factor 2)

Lehnert's TDF is twice Newman's (A1.7 §1; `thermodynamic_factor.py`). The prefactor 2 k_B T above is
tied to Newman's TDF: with it, uncorrelated ideal ions (L⁰_ii = c D_i/(k_B T), L⁰₊₋ = 0, TDF = 1) give
D± = 2 D₊ D₋/(D₊ + D₋), the Nernst–Hartley limit (Newman and Thomas-Alyea, Electrochemical Systems,
3rd ed., 2004, dilute binary electrolyte [eq. no. to be checked]). With Lehnert's printed TDF the
prefactor is k_B T, not 2 k_B T (mine, from the factor 2). The function takes the Newman TDF; converting Lehnert's value is the
caller's job. The Nernst–Hartley test fixes this.

## 4. API and CLI

- `salt_diffusion(L_pp, L_mm, L_pm, c, temperature_K, tdf)` → D± in m²/s; refuses tdf ≤ 0.
- `solvent_frame_l(L_pp, L_mm, L_pm, omega_plus, omega_minus, omega_0)` → (L⁰₊₊, L⁰₋₋, L⁰₊₋).
- `salt_diffusion_from_transport(result, tdf)`: per block the COM-frame L is transformed and D±
  evaluated; mean ± sem from the blocks (`uncertainty.mean_sem`). Refused without the SOL frame
  (non-binary salt or a charged extra species).
- `ucmd-analyze transport … --tdf X` adds a `salt_diffusion` block (`D_pm_m2_per_s`, `frame = "solvent"`,
  `tdf`).

## 5. Tests (in `tests/test_salt_diffusion.py`)

Nernst–Hartley limit; the frame change against Eq. 2 on random positive-definite matrices; D± linear in
the TDF; refusals; block-wise mean and sem; the transport result with t₊^SOL consistency; the CLI.

## 6. Risks and limits

| # | Risk / limit | Handling |
|---|---|---|
| 1 | The TDF has its own error (8–15 % after 90 ns, A1.7) and enters linearly | D± reports the block sem of L only; the TDF error is the caller's, to be propagated in the per-point pipeline (GRU-1) |
| 2 | Newman against Lehnert TDF (factor 2) | input is Newman's; stated in the docstring and §3 |
| 3 | Solvent frame, not volume-average frame | stated, not corrected |
| 4 | L₊₋ noise: the denominator L₊₊ + L₋₋ − 2 L₊₋ is the conductivity, small at high c | block sem shows it; no regularisation |
| 5 | Equation number of the Nernst–Hartley reference not verified | marked "to be checked"; ledger entry before the number is quoted in a paper |
