# 2026-12-12 Gruber electrolyte, first temperature scan (M1, NPT)

**Question.** How does the fixed-charge control model M1 (OPLS-AA, ζ = 0.75) follow the temperature
dependence of 1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC (Gruber et al. 2026, SI1)? This is the
first dynamics toward the project target (ρ, η, P, σ, t₊, TDF, Stefan–Maxwell over T). It is a report,
not a gate. The polarizable model cannot cover VC yet (R1 parameters missing), so it is not in this scan.

**System.** `packages/gruber_vc_s1.ucsys`: copied from `../2026-12-03_gruber-vc-nvt-25C/packages`, the end
of the 25 °C NPT run (seed s1) scaled to its mean volume. 12,975 atoms: 91 Li⁺, 91 PF₆⁻, 374 EC,
345 DMC, 281 EMC, 19 VC.

**Protocol.** ADR 0020 statics protocol, as in `../2026-12-03_gruber-ecdmcemc-vc-25C`: Langevin BAOAB,
γ = 1/ps, MC barostat at 1.01325 bar every 50 steps, 1 fs, 1.4 nm cutoff, PME 1e-5, LJ tail correction.
Runs are 2 ns NPT at −20, 0 and 45 °C (25 °C is covered by the earlier 3 ns NPT, three seeds). There is
one seed per temperature. Frames every 2 ps; checkpoints every 100 ps. Data on ext4 (disk workaround,
docs/STATUS.md 2026-12-11 evening).

**Analysis** (skip the first 0.5 ns as equilibration and use the remaining 1.5 ns):
- ρ(T) from the thermo volume, with block errors, against SI1 `rho_g_cm3` at 1 M.
- Ion pairing and the free-ion fraction with `analyze_structure.py`, as the MD counterpart of α_diss
  (Gruber Eq. 4–5).
- Self-diffusion D from the MSD (`ucmd-analyze transport`). Caveat: Langevin γ = 1/ps slows D by a few
  percent, and 1.5 ns is short at −20 °C.
- Nernst–Einstein σ against SI1 `sigma_mS_cm`.

**Not here.** Viscosity, which needs long NVT Green–Kubo runs; collective Onsager and Stefan–Maxwell
coefficients, which need ≥ 20 ns NVT per T. These are the next step if ρ(T) and D(T) look sane.
