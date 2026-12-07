# SC-7 step 1a — the ε map of the EMC refit

- **Design:** [docs/design/SC-7-emc-refit.md](../../docs/design/SC-7-emc-refit.md), approved by the author on
  2026-11-28 ("for SC-7 I take the recommendations"). This is step 1a of §6 item 1, in the order of §7.
- **Why now:** trial T4 decided on 2026-12-07 that the solvent is too viscous (V-1: η ×2.8 for pure EMC, ×4.2 for
  1 M). The next step is M2, which is SC-7. The design queued its GPU work behind the V tasks, and those are done.
  The author asked on 2026-12-07 to keep the GPU working on the project's scope.
- **The conditions of Q1 hold before this run:**
  - the Clausius–Clapeyron script is committed (`tools/thermo/goldberg_dh.py`, with tests);
  - Goldberg 2026 is read: its ledger entries `goldberg2026_table3_emc_vapour_pressure` and
    `goldberg2026_table4_antoine_emc` have `checked_vor: true`;
  - its Antoine fit gives 40.35 kJ/mol, inside the target band of 40.5 ± 1.0, so the target is unchanged.

  The density target is the ledger entry `oh2018_table1_emc_density_nd` (1.00688 g/cm³, `checked_vor: true`).

## Question

How do ρ and ΔH_vap of LigParGen EMC move when every EMC Lennard-Jones ε is multiplied by s_ε ∈ {1.00, 0.85, 0.70}, at
s_σ = 1.00? The answer places step 1b's single σ point (s_σ = 0.98 at the s_ε where ΔH_vap meets the target) and gives
the ε column of the Jacobian for the solve. **The factors are map points, not parameters.** Nothing here chooses a
force-field value. That is the solve (design §4 item 3), after step 1b, with the three-seed confirmation (§4 item 4).

## Protocol

| | liquid (`2026-12-07_sc7-step1a`, GPU) | gas (`2026-12-07_sc7-step1a-gas`, CPU) |
|---|---|---|
| system | SC-1's minimized 500-EMC box (`2026-11-25_timestep-emc-1fs`, `emc_500_s1`), EMC.* ε × s_ε | the first molecule of the same scaled package, centred, not periodic |
| dynamics | ADR 0020 statics: Langevin BAOAB, γ = 1 ps⁻¹, MC barostat at 1.01325 bar, 1 fs | Langevin BAOAB, γ = 1 ps⁻¹, 1 fs |
| length, window | 2 ns, 0.5–2 ns analysed (design §4, SC-1's length) | 10 ns, 0.5–10 ns, three seeds per s_ε |
| interactions | PME 10⁻⁵, cutoff 1.4 nm, LJ tail correction | all pairs, direct Coulomb |
| temperature | 25 °C | 25 °C |

- **What the scaling changes.** The factor goes on the ε of every `EMC.*` atom type, which is the design's option A. The
  1–4 LJ pairs are built from the same types (scale 0.5), so they scale as well. Charges and bonded terms are untouched.
  Liquid and gas packages come from one scaled force field (`make_packages.py`). The package's `provenance.transform`
  records each factor.
- **Corner s_ε = 1.00.** It is rerun here, not taken from SC-1 or step 0. Step 0 mixed a BAOAB gas with a Nosé–Hoover
  liquid and came out about 1.4 kJ/mol low (design, protocol note).
- **Deviation, stated before the runs:** step 0 used γ = 5 ps⁻¹ in the gas phase; here γ = 1 ps⁻¹. That is the statics
  scheme the protocol note asks for "liquid and gas". At fixed Δt, BAOAB's configurational averages do not depend on γ to
  leading order, so only the sampling speed changes.

## Analysis

```sh
ucmd-analysis/.venv/bin/python studies/2026-12-07_sc7-step1a/analyze.py studies/2026-12-07_sc7-step1a/result/step1a.json
ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-07_sc7-step1a/test_analyze.py   # 8 tests
```

- ΔH_vap = ⟨U_gas⟩ − ⟨U_liq⟩/N + RT, as step 0. ρ is the package mass over ⟨V⟩.
- Errors: the liquid from 5 blocks of its window, the gas over its three seeds.
- The script reports s_ε at the ΔH_vap target (linear and quadratic through the three points) and the s_ε at which
  σ × 1.00 would meet the density target. The two interpolations disagreeing beyond the errors is the "visibly
  non-linear" case of design §4 item 3: then one more map point is added before step 1b.

**Cost:** 3 liquids of about 32 min on the GPU, and 9 gas runs of about 17 min each on the CPU.

## Result

(empty until the runs are done)
