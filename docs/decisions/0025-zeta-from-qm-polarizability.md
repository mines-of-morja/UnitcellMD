# 0025 — ζ from the QM electronic permittivity, not from dynamics (proposed)

- **Status:** proposed 2026-12-07 by the agent, for the author's approval. Not in effect until the author accepts it.
  It names the route for ζ and the parameters still to be fixed. It does not choose ζ for any run, and it does not
  change ADR 0024's rules for n_D.
- **Role fixed 2026-12-19, status unchanged** (note of 2026-12-21): [ADR 0027](0027-ab-initio-first.md) Q27.3, adopted by the
  author, keeps ζ from QM as a reported number only. It is computed by this route from R1's molecular α and reported beside
  0.721 and 0.75, without a GPU run unless the author asks. ADR 0027's item AB-2 is folded into this ADR. R1's α
  brings its QM level with it (POL-R1 §2.1). The frequency, the density source and the pass criterion below are still open,
  and the ADR is still not accepted.
- **Context:**
  - The author asked (2026-12-07) for the charge scaling to come from the dynamics, not from literature. Asked which
    dynamics, the author chose ab initio MD.
  - Fitting ζ to any dynamics is a calibration. [forcefield-strategy.md](../research/forcefield-strategy.md) §2
    principle 2 allows ζ to be calibrated against κ only as the last resort (S6), and principle 1 forbids one layer's
    parameter from compensating another layer's error. The rejected option "ζ fitted to κ before layer 1" applies
    equally to a fit to any transport quantity.
  - Ab initio MD (route R3, [ab-initio-direction.md](../research/ab-initio-direction.md) §4) is "not planned": no
    DFT-MD program is installed (no CP2K, CPMD); the route covers picoseconds and a few hundred atoms, against about
    7000 atoms in a 1 M box. Installing one is a heavy dependency that needs the author's approval (CLAUDE.md).
  - [ADR 0024](0024-zeta-from-refractive-index.md) gives ζ_ECC = 0.721 from the measured n_D. ab-initio-direction §4 names
    the cheap interim rung: ε_el from QM polarizabilities instead of n_D, which removes the experimental index from ζ
    and fits nothing.
- **Decision (proposed):**
  1. **No fit of ζ to dynamics.** ζ is not calibrated against κ, D, η or any MD trajectory. An ab initio MD route is
     not adopted; if it is ever wanted, it needs its own ADR.
  2. **ζ = 1/√ε_el** as in ECC, with ε_el = n² from the QM electronic (optical) polarizability of each solvent, not
     from a measured n_D. The mixture uses the ADR 0024 rules: volume-fraction Lorentz–Lorenz as primary, linear n² as
     a check. The local-field model (Clausius–Mossotti or Lorentz–Lorenz) is fixed before the run.
  3. **Recording:** a ζ from this route is a transform with provenance under ADR 0008 §4: the QM method and basis, the
     frequency, the local-field model, the number density source, the mixture and the uncertainty. It is compared with
     ζ_ECC = 0.721 and with 0.75, and the difference is reported as the method's error.
- **Parameters still to fix (the author's choice; the agent does not choose them):**
  - the QM level for α(ω) of EC, EMC and DMC (for example CCSD or a DFT functional with a stated basis set);
    whether Psi4 1.9.1 gives dynamic polarizabilities at that level is **not checked**;
  - the frequency: 589 nm (as ADR 0024), or the static limit, which would not be ε_el;
  - the number density: the ledger density at 25 °C (an experimental input for the conversion from α to ε_el, not for
    the dynamics), or a density from the simulation;
  - pass criteria: the largest ζ difference from 0.721 that counts as agreement, fixed before the calculation.
- **Consequences:**
  - ζ stays 0.721 from ADR 0024 until a QM route is run and accepted. No run is released by this ADR (the S6/T5 gate
    on SC-7 still applies).
  - The QM route is a calculation of single molecules, so it needs queue CPU jobs (`tools/qm`, Psi4 in Docker) and no
    GPU.
  - If the QM ζ and ζ_ECC differ by more than the stated criterion, the difference is reported as the method's error,
    and ζ is not moved toward κ.
