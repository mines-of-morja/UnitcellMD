# 0022 — The GPU bridge's pressure tensor: strain differences of a continuous energy

- **Status:** decided 2026-11-28 by agent viscosity under the author's delegation (V-1). The author may overrule.
  Design: [V-1-viscosity-gpu.md](../design/V-1-viscosity-gpu.md) §2, §3, §6, §8. **Reviewed 2026-12-22: stays in
  force**; POL-D3p extended it to Drude packages with the method unchanged (last section).
- **Context:**
  - Spec 0.1.1 defines the thermo tensor columns as the atomic tensor P = (Σ m v⊗v + W)/V of units.md §4, with
    `pressure_bar` its trace / 3.
  - OpenMM 8.5 has no virial. Its MonteCarloFlexibleBarostat gives only the kinetic part off the diagonal in an
    orthorhombic box.
- **Decision:**
  1. The bridge computes W_ab = −∂E/∂ε_ab by central differences over six affine strains, at ε = 10⁻³, in a context that
     never steps.
  2. The energy is that of a probe system: the model with its truncated LJ shifted by −u(r_c) inside the cutoff (the same
     forces, no cutoff jumps) and without the tail. The engine's virial-route tail is added analytically. W is then the
     engine's virial.
  3. On rows with the tensor, `pressure_bar` is its trace / 3 (atomic), as the spec says. The molecular pressure goes
     only to `pressure_molecular_bar`.
  4. Systems with constraints are refused (E_UNSUPPORTED).
  5. A validation-only side file (environment variable `UCMD_BRIDGE_TENSOR_DIAGNOSTICS`) may hold the molecular tensor
     and Σ F⊗F/(mV). It is not a spec output, and nothing outside validation reads it.
- **Consequences:**
  - Bridge and engine agree within 1 bar per component on liquid single points in double precision.
  - In mixed precision the differences carry white noise of a few bar, which does not bias Green–Kubo.
  - A tensor costs twelve energy evaluations.
  - Without the tensor, the bridge's `pressure_bar` keeps its documented molecular meaning.

## Review of 2026-12-22

**Reviewed 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to
overrule.** Verdict: **stays in force.**

- **In use:** every Green–Kubo viscosity since V-1 reads this tensor:
  - `studies/2026-11-28_v1-viscosity-gk`;
  - `studies/2026-12-16_gruber-vc-viscosity-gk-T`;
  - the `gk` stage of `studies/2026-12-21_gruber-m1-control-A1`.

  Water's Green–Kubo η agrees with Wu 2006 (V-1 condition 1;
  [forcefield-diagnosis-2026-12-21.md](../research/forcefield-diagnosis-2026-12-21.md), engine row).
- **Extended without a change of method** by POL-D3p (ucmd-engine `validation/pol-d3p-npt/REPORT.md`):
  - the tensor runs over all particles, cores and Drude particles (spec 0.2.0, units.md §4);
  - the probe shifts the Thole and Tang–Toennies kernel at its cutoff, as it shifts the LJ.
  - Against the engine's analytic virial: ≤ 0.25 bar in double precision (Reference and HIP).
- **Precision:**
  - The consequence "white noise of a few bar in mixed precision" holds for packages without Drude particles.
  - With Drude particles, mixed precision differs from the engine by 5–14 bar, above V-1's 1 bar for single
    configurations. Production tensors with Drude particles therefore run in double (POL-D3p "Not covered"; #73).
- Items 4 (constraints refused) and 5 (the validation-only side file) are unchanged.

