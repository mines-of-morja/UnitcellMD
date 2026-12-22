# 0025 — ζ from the QM electronic permittivity, not from dynamics

- **Status:** accepted 2026-12-22, narrowed to the role ADR 0027 Q27.3 gives it: ζ from QM is a reported number and sets
  no charge in any run. The open choices are decided in the last section. **Decided 2026-12-22 by Claude Opus 5.5
  (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to overrule.** Proposed 2026-12-07 by the agent.
  It does not choose ζ for any run, and it does not change ADR 0024's rules for n_D.
- **Role fixed 2026-12-19, status unchanged** (note of 2026-12-21): [ADR 0027](0027-ab-initio-first.md) Q27.3, adopted by the
  author, keeps ζ from QM as a reported number only. It is computed by this route from R1's molecular α and reported beside
  0.721 and 0.75, without a GPU run unless the author asks. ADR 0027's item AB-2 is folded into this ADR. R1's α
  brings its QM level with it (POL-R1 §2.1). The frequency, the density source and the pass criterion below are still open,
  and the ADR is still not accepted. *(All three decided 2026-12-22, last section.)*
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
- **Decision (as proposed; items 2 and 3 completed in the last section):**
  1. **No fit of ζ to dynamics.** ζ is not calibrated against κ, D, η or any MD trajectory. An ab initio MD route is
     not adopted; if it is ever wanted, it needs its own ADR.
  2. **ζ = 1/√ε_el** as in ECC, with ε_el = n² from the QM electronic (optical) polarizability of each solvent, not
     from a measured n_D. The mixture uses the ADR 0024 rules: volume-fraction Lorentz–Lorenz as primary, linear n² as
     a check. The local-field model (Clausius–Mossotti or Lorentz–Lorenz) is fixed before the run.
  3. **Recording:** a ζ from this route is a transform with provenance under ADR 0008 §4: the QM method and basis, the
     frequency, the local-field model, the number density source, the mixture and the uncertainty. It is compared with
     ζ_ECC = 0.721 and with 0.75, and the difference is reported as the method's error.
- **Parameters still to fix (as proposed; decided 2026-12-22 under the delegation, last section):**
  - the QM level for α(ω) of EC, EMC and DMC (for example CCSD or a DFT functional with a stated basis set);
    whether Psi4 1.9.1 gives dynamic polarizabilities at that level is **not checked**;
  - the frequency: 589 nm (as ADR 0024), or the static limit, which would not be ε_el;
  - the number density: the ledger density at 25 °C (an experimental input for the conversion from α to ε_el, not for
    the dynamics), or a density from the simulation;
  - pass criteria: the largest ζ difference from 0.721 that counts as agreement, fixed before the calculation.
- **Consequences:**
  - ζ stays 0.721 from ADR 0024 until a QM route is run and accepted. No run is released by this ADR (the S6/T5 gate
    on SC-7 still applies). *(2026-12-22: ζ from QM never replaces 0.721; SC-7 is stopped, ADR 0027 Q27.5.)*
  - The QM route is a calculation of single molecules, so it needs queue CPU jobs (`tools/qm`, Psi4 in Docker) and no
    GPU.
  - If the QM ζ and ζ_ECC differ by more than the stated criterion, the difference is reported as the method's error,
    and ζ is not moved toward κ. *(2026-12-22: there is no criterion; the difference is always reported.)*

## Decision of 2026-12-22: accepted, narrowed to a reported number

**Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to
overrule.**

**Status: accept, narrowed.** Decision 1 (no fit of ζ to dynamics) and the recording rule of decision 3 stand. ζ from QM
is computed by decision 2 and reported beside 0.721 and 0.75. It sets no charge in any run: the predictive model has
ions at ±1 with Drude particles (M3 dropped, [polarizability.md](../design/polarizability.md) Q7), and M1 keeps 0.75 as
the frozen control. No GPU run unless the author asks.
- *Rejected: leave it proposed.* ADR 0027 Q27.3 says the open choices "are decided there", and they can be decided now
  from the evidence below.
- *Rejected: withdraw it and keep the number under ADR 0027.* AB-2 would lose the place where its rules are written, and
  the text of an accepted ADR (0027) would have to change.

**The choices** (ADR 0024 is followed wherever it applies):

| choice | decided | why |
|---|---|---|
| QM level | R1's molecular A: M06-2X/aug-cc-pVTZ, finite field, mean over 10 liquid snapshots ([POL-R1](../design/POL-R1-qm-inputs.md) §2.3) | Q27.3 names R1's α. No new QM run; one QM level per quantity (ADR 0027 c) |
| frequency | static (ω → 0) | see below |
| local field | Lorentz–Lorenz, (n² − 1)/(n² + 2) = (4π/3) Σ N_s α_s, as `tools/qm/zeta_ab_initio.py` computes it | the same local field as ADR 0024's mixture rule. An Onsager reaction field would be a second model choice that nothing here needs |
| number density | ledger densities of the pure solvents, the ones [zeta-ecc.md](../research/zeta-ecc.md) uses for its volume fractions; ideal mixing by volume fraction | see below |
| mixtures | the compositions zeta-ecc.md reports (EC:EMC 3:7 w:w and EC:DMC:EMC 30:35:35 vol %, 25 °C first), solvent only, no salt and no VC | as ADR 0024, so every ζ from QM has its 0.721 beside it. With ideal mixing, Σ N_s α_s is exactly the volume-fraction Lorentz–Lorenz rule; linear n² stays the check |
| pass criterion | none | see below |

**Frequency: static.**
- R1's A is static by construction: a finite field at fixed nuclei.
- α at 589 nm cannot be computed at R1's level with the pinned Psi4 1.9.1. Its response (CPKS) path, which a
  frequency-dependent α would need, refuses M06-2X ("RKS does not support rotated V builds for MGGA's", POL-R1 §2, the
  capability table), and a finite field gives only the static value. A 589 nm value at another functional would be a
  second QM level for one number.
- The proposal's note "the static limit, which would not be ε_el" is not right for this α. At fixed nuclei the static α
  has no vibrational part, so it gives the electronic permittivity at ω → 0 (n∞²), which is ECC's ε_el. n_D at 589 nm
  (ADR 0024) is that quantity plus the electronic dispersion up to 589 nm, so n_D > n∞.
- So ζ from the static α is expected slightly **above** a value at 589 nm. The report states that sign and does not
  correct it: a correction from a measured dispersion would put an experimental number into the QM side.

**Number density: ledger, not the model's.**
- With the ledger densities, ζ from QM differs from 0.721 only by α (QM instead of measured n_D) and the local field. The
  difference then measures the QM route's error, which is what the comparison is for.
- R1 has no density yet (set A needs GPU runs), and Q27.3 asks for no GPU run.
- The density is an experimental input to a reported number, not to a model parameter, so ADR 0027 a) is not touched.
- EC is supercooled at 25 °C. Its density is moved from a liquid value as ADR 0024 rule 3 moves the index (a liquid
  value at a higher temperature plus a named ledger slope) and labelled an estimate.
- The model-density version (Jo's tool as written: the counts and the mean NPT volume of the model) is reported beside
  it once R1 has an NPT density. It costs nothing more.

**Pass criterion: none.** The number decides nothing.
- It replaces no ζ (ADR 0024's 0.721 stays the convention).
- No run uses it.
- Decision 1 forbids moving ζ toward κ whatever the difference is.

A band would be a validation threshold that nothing reads. Instead the difference ζ_QM − 0.721 is reported with its
named error sources: gas-phase α in a liquid, the Lorentz local field, static against 589 nm, and the M06-2X level.

**What would change this decision:**
- The author asks for a run with ζ from QM, for example a fixed-charge arm. Then a criterion, and probably α at 589 nm,
  are fixed before that calculation.
- A pinned QM code gives α(ω) at R1's level. Then the 589 nm value is reported beside the static one.
- R1's α changes, for example at the review of R1 (POL-D6). Then ζ from QM is computed again.
