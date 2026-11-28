# 0022 — The GPU bridge's pressure tensor: strain differences of a continuous energy

- **Status:** decided 2026-11-28 by agent viscosity under the author's delegation (V-1). The author may overrule.
  Design: [V-1-viscosity-gpu.md](../design/V-1-viscosity-gpu.md) §2, §3, §6, §8.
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
