# A11: salt diffusion coefficient D± from the Onsager matrix and the TDF (design entry)

- **State:** entry written by Jo on 2026-12-14, on the request of the author's review in UnitcellMD#82 ("a short design
  entry"); it waits for the author's review. That review found the formula and the frame transform right. The code is on
  ucmd-analysis `main`: `salt_diffusion.py` and CLI `transport --tdf` (ucmd-analysis#13), used per state point by
  `point.py` (ucmd-analysis#15).
- **Checked against the code on 2026-12-21** (Claude Opus 5.5, ucmd-analysis `e63e779`): §1, §4 and §5 hold. Corrected:
  the relation to the volume-average frame (§2) and to Lehnert's Eqs. 6 and 9 (§2, §3), both read in the paper.
- Items marked "mine" are Jo's own derivations, not printed equations. "Derived 2026-12-21" marks those of the check.

## 1. What it computes

The Fickian salt diffusion coefficient D± of a binary 1:1 salt, relative to the solvent velocity (§2),
from the ion block of the Onsager matrix (Einstein form, `transport`) and the thermodynamic factor.

With the Onsager coefficients L⁰ in the solvent-fixed frame (fluxes J_i = −Σ_j L⁰_ij ∇μ_j), zero current
and μ_salt = μ₊ + μ₋ = 2 k_B T ln(c f±) (mine, standard) the salt flux is J_salt = −D± ∇c with

> D± = (2 k_B T · TDF / c) · (L⁰₊₊ L⁰₋₋ − (L⁰₊₋)²) / (L⁰₊₊ + L⁰₋₋ − 2 L⁰₊₋),
> TDF = 1 + d ln f± / d ln c   (molarity basis, Newman's normalisation)

L in 1/(J m s), c the salt number concentration in 1/m³, so D± is in m²/s. Lehnert 2025
Eq. 6 is the same expression written with Lehnert's TDF; see §3.

## 2. Frame: from COM to the solvent frame

`transport` gives L in the barycentric frame. With Σ_i M_i J_i^M = 0 and the solvent merged to one
mass-weighted pseudo-species 0 (the SOL frame of `frames.py`), J⁰_i = J^M_i − (c_i/c₀) J₀^M and
J⁰ = T J^M with T_ij = δ_ij + c_i M_j/(c₀ M₀) (mine). For a 1:1 salt c_i M_j/(c₀ M₀) = ω_j/ω₀, with the
mass fractions ω of `frames.py`, and L⁰ = T L^M Tᵀ. The t₊ of the transformed L⁰ is Eq. 2 of the frames
note, t₊^SOL = (t₊^COM − ω₋)/ω₀, which `sol_from_com` checks independently.

**This D± is the solvent-frame one, and the frame matters at 1 M.** In the volume-average frame (VOL), with the same
concentration gradient and zero current (derived 2026-12-21),

> D±^VOL = (1 − c ν_e) · D±^SOL,   ν_e the partial molar volume of the salt, c₀ν₀ = 1 − c ν_e

With ν_e = 56.8 cm³/mol (Lundgren 2015, EC:DEC, quoted in [A1.5](A1.5.md)) that is 5.7 % at 1 M. The difference is of
first order in c, not of second order as this entry and the docstring of `salt_diffusion.py` first said. It agrees with
Lehnert 2025 Eq. 9, D±^VOL/TDF^VOL = (c₀ν₀/ω₀)² · D±^COM/TDF^COM: in that notation the TDF depends on the frame too,
and TDF^VOL = TDF^SOL/(c₀ν₀) (derived 2026-12-21, from Gibbs–Duhem). Both relations were checked numerically on a random
positive-definite L.

- The code reports SOL only. [gruber-campaign.md](gruber-campaign.md) §6.7 plans COM and VOL; the factor above gives VOL
  from SOL. It is **not implemented**, and which frame the campaign reports is the author's choice.
- Which frame a measured D± belongs to must be read from each source before a comparison. The first version said that
  restricted diffusion measures in the VOL frame (Newman and Chapman 1973). That paper is neither in the ledger nor in
  our literature folder, so the statement is **unverified**.

## 3. The TDF convention (factor 2)

Lehnert's TDF is twice Newman's ([A1.7](A1.7-tdf.md) §1; `thermodynamic_factor.py`). The prefactor 2 k_B T above is
tied to Newman's TDF: with it, uncorrelated ideal ions (L⁰_ii = c D_i/(k_B T), L⁰₊₋ = 0, TDF = 1) give
D± = 2 D₊ D₋/(D₊ + D₋), the Nernst–Hartley limit (Newman and Thomas-Alyea, Electrochemical Systems,
3rd ed., 2004, dilute binary electrolyte [eq. no. to be checked]). Lehnert's Eq. 6 prints the
prefactor RT/c, without the 2, and the text below it says that this TDF uses the chemical potential of the neutral salt;
so the two forms agree. The function takes the Newman TDF; converting Lehnert's value is the caller's job. The
Nernst–Hartley test fixes this.

## 4. API and CLI

- `salt_diffusion(L_pp, L_mm, L_pm, c, temperature_K, tdf)` → D± in m²/s; refuses tdf ≤ 0.
- `solvent_frame_l(L_pp, L_mm, L_pm, omega_plus, omega_minus, omega_0)` → (L⁰₊₊, L⁰₋₋, L⁰₊₋).
- `salt_diffusion_from_transport(result, tdf)`: per block the COM-frame L is transformed and D±
  evaluated; `D_pm_m2_per_s` = {`mean`, `sem`, `blocks`} (`uncertainty.mean_sem`); without per-block values the sem is
  NaN. Refused without the SOL frame (non-binary salt or a charged extra species).
- `ucmd-analyze transport … --tdf X` adds a `salt_diffusion` block (`D_pm_m2_per_s`, `frame = "solvent"`,
  `tdf`). `point.analyze_point` adds the same block from the TDF of the same trajectory.

## 5. Tests (in `tests/test_salt_diffusion.py`)

Nernst–Hartley limit; the frame change against Eq. 2 on random positive-definite matrices; D± linear in
the TDF; refusals; block-wise mean and sem; the transport result with t₊^SOL consistency; the CLI.

## 6. Risks and limits

| # | Risk / limit | Handling |
|---|---|---|
| 1 | The TDF has its own error (8–15 % after 90 ns, A1.7) and enters linearly | D± reports the block sem of L only; the TDF error is the caller's. `point.py` passes the mean TDF only, so the propagation is **still open** (GRU-1) |
| 2 | Newman against Lehnert TDF (factor 2) | input is Newman's; stated in the docstring and §3 |
| 3 | Solvent frame, not volume-average frame: 5.7 % at 1 M, first order in c (§2) | stated; conversion not implemented |
| 4 | L₊₋ noise: the denominator L₊₊ + L₋₋ − 2 L₊₋ is the conductivity, small at high c | block sem shows it; no regularisation |
| 5 | Equation number of the Nernst–Hartley reference not verified | marked "to be checked"; ledger entry before the number is quoted in a paper |
