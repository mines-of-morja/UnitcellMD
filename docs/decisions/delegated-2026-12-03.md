# Decisions taken under the author's delegation, 2026-12-03 (open to overrule)

The author asked the agent to decide the two open questions of the Gruber-electrolyte study
(`studies/2026-12-03_gruber-ecdmcemc-vc-25C`) "by reasoning". Status: decided 2026-12-03, for review.

## D1 — Raman: what is measured, and the route

**Experimental view.** A liquid-electrolyte Raman measurement is a backscattering spectrum, usually polarized (I_VV)
or unpolarized, sometimes with I_VH. What it is used for is the *solvation structure*: the ring and skeleton modes of
a carbonate shift when it binds Li⁺ (EC 893 → 904 and 715 → 730; EMC 928/937 → 946 cm⁻¹, from
`docs/research/li-shell-experiments.md`), and the PF₆⁻ A₁g band (≈ 741 cm⁻¹) reports ion pairing. The number the
literature extracts is bound/total band area. Band *positions* are not predicted by classical MD: they are the
force field's harmonic frequencies. Band *areas and their change with the environment* are the meaningful MD output.

**Decision.**
1. Outputs: I_VV, I_VH, and the isotropic part I_iso = I_VV − (4/3) I_VH, per species and per shell state
   (Li⁺-bound vs free carbonate), in 600–1100 cm⁻¹ (headline), 1700–1850 cm⁻¹ (C=O) and 2800–3100 cm⁻¹ (C–H).
2. Route B of `docs/design/raman.md`, concretely: per-molecule QM polarizability and its Cartesian derivatives
   ∂α/∂x_i (finite displacements, Psi4 in `tools/qm`), expanded to first order around the equilibrium geometry in
   the molecule's Eckart frame, rotated by the molecule's orientation: α(t) = Σ_mol R α_mol(x(t)). Route A (bond
   polarizabilities) only as a cross-check and only with cited parameters. Drude (route C) is not needed for this.
3. Level of theory: ωB97X-D/aug-cc-pVDZ, with EC checked against aug-cc-pVTZ (the derivative must change by < 5 %,
   else use TZ). Validation before the liquid: gas-phase harmonic Raman activities of each molecule from Psi4.
4. The claim that the spectrum must carry is relative band areas and bound/free fractions compared with
   `raman_morita1998_ec_dmc`, `raman_uchida2021_ec_dmc` (EC/DMC) and the positions of
   `raman_phelan2025_bands_ec_emc`. No claim on absolute positions. The frequency shift on binding is reported as
   found, with the caveat that OPLS bonded terms do not know Li⁺.
5. Run: a separate 100 ps segment, positions every 2 fs (≈ 8 GB), after the NPT; not part of the transport chain.

## D2 — Thermostat/barostat protocol for the VC system

**Reasoning.** The system has flexible X–H bonds at 1 fs and the same chemistry class as the 1 M EC:EMC box on
which ADR 0020 was measured, so its mechanism (on-step thermostat → slow modes +(2/3)ΔT_half warm) applies with
ΔT_half ≈ 5.4 K expected (VC adds 2 H per 6 atoms; not measured). Statics need the right temperature of the
molecule centres; transport needs the same plus an undamped thermostat.

**Decision: apply ADR 0020 unchanged.**
- Statics (NPT, density): Langevin BAOAB γ = 1 ps⁻¹ with the barostat; 3 ns, mean volume of the last 500 ps.
- Transport (NVT, κ, Onsager, Đ_ij, t₊): velocity Verlet + Nosé–Hoover chain τ = 0.1 ps, target
  T_set = 298.15 K − (2/3)·ΔT_half, ΔT_half measured on ≥ 20 frames with forces of *this* system; velocities stored
  every 1 ps; T_com must be 298.15 K within 2 SE or 0.5 K, else the run is flagged. Analysis with T₀ = 298.15 K.
- The two no-VC probes (queued before this decision) use NHC at T₀ and c-rescale; they are timing probes, not
  reference results, and are labelled so.
