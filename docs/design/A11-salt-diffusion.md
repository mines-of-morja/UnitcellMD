# A11: salt diffusion coefficient D± from the Onsager matrix and the TDF (design entry)

- **State:** **accepted with changes** (the author's review of this entry, §7). Decided 2026-12-22 by Claude Opus 5.5
  (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to overrule. The changes are in ucmd-analysis#17:
  D± in the volume frame (§2), the TDF error carried into the error of D± (§6 row 1), the docstring corrected. Entry
  written by Jo on 2026-12-14, on the request of the author's review in UnitcellMD#82 ("a short design entry"); that
  review found the formula and the frame transform right. The code is on ucmd-analysis `main`: `salt_diffusion.py` and
  CLI `transport --tdf` (ucmd-analysis#13), used per state point by `point.py` (ucmd-analysis#15).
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

- **Reported (decided 2026-12-22, §7 D1):** SOL always, VOL when `transport` was given ν_e. The campaign reports VOL as
  the headline with SOL beside it, and converts with the model's own ν_e from its ρ(c) (`gruber.nu_e_from_density`,
  the same ν_e as t₊^VOL in [gruber-campaign.md](gruber-campaign.md) §6.4). The error of ν_e is a separate part,
  `err_nu_e` = c·D±^SOL·err(ν_e). COM is not reported. The split of ν_e into ions does not enter.
- **The frame of a measured D±, as the sources read on 2026-12-22 state it:**
  - Nyman 2008, Eqs. 5–6 and Table 1: the flux relative to the solvent is −TDF·(c_tot/c₀)·D̃·∇c, and their "apparent
    diffusion coefficient" is (1 − c V_LiPF6) times that coefficient. So their apparent coefficient is our D±^VOL.
    Ledger `nyman2008_table1_transport_definitions`.
  - Lehnert 2025, Fig. 4 (caption): MD D±^VOL is shown with the "electrochemically measured" D± of Landesfeind 2019 and
    Valøen 2005, so Lehnert reads those as VOL.
  - Landesfeind 2019 (Eq. 1) names no frame.
  - The first version of this entry said that restricted diffusion measures in VOL (Newman and Chapman 1973). That paper
    was not read, so the statement stays **unverified**.
- **Lehnert's SI Eq. S11 as printed contradicts their Eq. S10.** S10 gives ∇μ^Ψ = −c₀∇μ₀/(cΨ₀), proportional to 1/Ψ₀.
  S9b defines TDF^Ψ by ∇μ^Ψ = (RT/c)·TDF^Ψ·∇c, so TDF^Ψ = (Ψ̃₀/Ψ₀)·TDF^Ψ̃, the rule used above. S11 prints Ψ₀/Ψ̃₀;
  with it their Eq. S8 would give D±^VOL = (c₀ν₀)³·D±^SOL. Their SI does not say which rule its COM and SOL tables
  (S5, S6) used, so we compare no D± with those tables before that is checked. Read in the SI PDF and checked against
  the page image (SI p. 4); ledger `lehnert2025_frame_rules_d_pm`.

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
- `salt_diffusion_from_transport(result, tdf)`: `tdf` is one value, or one value per block of the same trajectory and
  blocks (`TDF_newman["blocks"]` of `thermodynamic_factor`). Per block the COM-frame L is transformed and D± evaluated,
  with that block's TDF if there is one. Returns `D_pm_SOL_m2_per_s` = {`mean`, `sem`, `blocks`}
  (`uncertainty.mean_sem`) and `tdf`. With ν_e in the transport result it adds `D_pm_VOL_m2_per_s` (with `err_nu_e`)
  and `volume_factor` = 1 − c ν_e; without, `not_reported` says why. Without per-block L the sem is NaN and a per-block
  TDF is refused. Refused without the SOL frame (non-binary salt or a charged extra species). *The keys were
  `D_pm_m2_per_s` and `frame = "solvent"` until 2026-12-22.*
- `ucmd-analyze transport … --tdf X [--nu-e-cm3-per-mol ν]` adds a `salt_diffusion` block. `point.analyze_point` adds
  the same block with the TDF of each block of the same trajectory, and VOL when it is given ν_e.

## 5. Tests (in `tests/test_salt_diffusion.py`)

Nernst–Hartley limit; the frame change against Eq. 2 on random positive-definite matrices; D± linear in
the TDF; refusals; block-wise mean and sem; the transport result with t₊^SOL consistency; the CLI. Added 2026-12-22:
D±^VOL = (1 − c ν_e)·D±^SOL per block with `err_nu_e`; D±^VOL against Lehnert Eq. 9 evaluated on the COM-frame L
directly, with the S10 frame rule (independent of `solvent_frame_l`); a per-block TDF paired with the blocks of L,
its scatter in the sem, mismatched blocks refused; the CLI with ν_e; `point.analyze_point` passes the TDF blocks and
ν_e (`tests/test_point.py`).

## 6. Risks and limits

| # | Risk / limit | Handling |
|---|---|---|
| 1 | The TDF has its own error (8–15 % after 90 ns, A1.7) and enters linearly | **done 2026-12-22:** `point.py` passes the TDF of each block, and D± of a block uses the L and the TDF of that block, so the sem contains the TDF error and its correlation with L. With one TDF value (CLI `--tdf`) the TDF error stays the caller's |
| 2 | Newman against Lehnert TDF (factor 2) | input is Newman's; stated in the docstring and §3 |
| 3 | Solvent frame against volume-average frame: 5.7 % at 1 M, first order in c (§2) | **done 2026-12-22:** VOL reported with ν_e; the campaign's headline (§2) |
| 4 | L₊₋ noise: the denominator L₊₊ + L₋₋ − 2 L₊₋ is the conductivity, small at high c | block sem shows it; no regularisation |
| 5 | Equation number of the Nernst–Hartley reference not verified | marked "to be checked"; ledger entry before the number is quoted in a paper |
| 6 | Lehnert's SI Eq. S11 as printed is the inverse of the rule their Eq. S10 implies (§2) | flagged here and in the ledger; their SI COM and SOL D± are not used for comparison until checked |

## 7. Review (2026-12-22)

The author's review of this entry, delegated: decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's
delegation of 2026-12-21; open to overrule. Jo's own answer is welcome.

**Checked and right.**

1. §1: with J⁰ = −L⁰∇μ̃ per particle, zero current gives J_salt = −(det L⁰/(L⁰₊₊ + L⁰₋₋ − 2L⁰₊₋))·∇μ_salt, and
   ∇μ_salt = 2k_BT·TDF·∇c/c with the molarity TDF. `TDF_newman` is that TDF (`thermodynamic_factor.py`: TDF =
   TDF_m/(1 − c₁V̄₁), A1.7 Eq. 1).
2. §2: T and L⁰ = T L^M Tᵀ. det T = 1/ω₀ and the denominator is the same in every frame, so
   D±^SOL = (2k_BT·TDF/c)·det L^M/(ω₀²(L₊₊ + L₋₋ − 2L₊₋)^M); the new Lehnert test uses this.
3. §2: J^VOL = c₀ν₀·J⁰ at zero current, so D±^VOL = (1 − c ν_e)·D±^SOL, first order in c.
4. §3: the factor 2 and the Nernst–Hartley test.

**Changes made** (ucmd-analysis#17): the TDF error is carried (§6 row 1); VOL is reported (§2); the docstring no
longer says "second order" or cites the unread Newman and Chapman as fact; the frames of measured D± now come from
sources that were read (§2). Found in passing: Lehnert's SI Eq. S11 (§2, §6 row 6). Still open: the equation number of
the Nernst–Hartley limit (§6 row 5), before a paper quotes it.

**D1: the campaign reports D± in VOL, with SOL beside it; ν_e is the model's own, from its ρ(c).**
- Reason: Nyman's apparent coefficient is D±^VOL, and Lehnert reads the measured D± of Landesfeind and Valøen as VOL,
  so VOL is the frame of every comparison the campaign can make (all are proxies, gruber-campaign.md §2.4). SOL is what
  A11 computes and what Newman's flux equation uses, so it stays beside VOL. The model's own ν_e keeps the prediction
  free of experiment (ADR 0027) and equals the ν_e of t₊^VOL (§6.4). Its error matters little: 15 % on ν_e is about
  0.9 % on D±^VOL at 1 M.
- Rejected: COM and VOL, as §6.7 planned. No measurement uses COM, and Lehnert's COM convention rests on the frame
  rule whose printed form (S11) is inconsistent (§2). SOL only: then D± would differ by 5.7 % at 1 M from the measured
  quantity it is compared with. A literature ν_e: it would put experiment into a prediction.
- What would change it: a source we can read that puts a measured D± in another frame; or a model ρ(c) too noisy for
  ν_e (SE of ν_e above about 30 %, i.e. about 2 % on D±^VOL at 1 M). Then the S⁰ route's ν_e of the same trajectory
  (`thermodynamic_factor`, `nu_e_cm3_per_mol`) is the fallback, still the model's own.

**D2: the TDF error enters by pairing the TDF and L block by block.**
- Reason: both come from the same blocks of the same trajectory, so pairing carries the TDF scatter and its
  correlation with L into the sem without assuming independence. It is one change in `point.py`.
- Rejected: adding the relative errors in quadrature, which assumes the two are independent; one whole-run TDF with
  its own sem, which loses the correlation.
- What would change it: if a block's TDF is not usable (refused fit, or TDF ≤ 0 in a block) while the whole-run TDF is.
  Then the whole-run TDF with its sem in quadrature, stated as an independence assumption.
