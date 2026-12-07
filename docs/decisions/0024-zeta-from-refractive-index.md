# 0024 — How the ECC charge scaling is derived from refractive indices (convention)

- **Status:** proposed 2026-12-07 by the agent, for the author's review. Not in effect until the author accepts it.
  It fixes how ζ is derived. It does not choose ζ for any run.
- **Context:**
  - Lehnert 2025 fitted ζ = 0.75 to conductivity (SI Table S3). ECC (Leontyev & Stuchebrukhov 2011; Kirby & Jungwirth
    2019) gives ζ = 1/√ε_el with ε_el = n² of the solvent, which would make κ(c, T) a prediction (strategy M3).
  - The first derivation is [research/zeta-ecc.md](../research/zeta-ecc.md): ζ_ECC = 0.721 for EC:EMC 3:7 w:w and
    EC:DMC:EMC 30:35:35 vol %. It needed three choices that a later calculation must make the same way.
  - ADR 0008 §4 already says a transform such as ζ is a separate step, recorded in provenance, and never silent.
  - CLAUDE.md asks the author before choosing a charge scaling ζ.
- **Decision (the method, to be applied the same way everywhere):**
  1. **Index:** n_D at 589 nm of the liquid solvent, from a source in `docs/research/summary/literature.json`. No
     other frequency, and no ε from a dielectric measurement (its ε∞ includes atomic polarization; see
     strategy §8).
  2. **Mixture:** Lorentz–Lorenz, volume-fraction weighted, is the primary rule. Linear n² is reported as a check.
     Volume fractions come from mass or volume fractions and ledger densities at the stated temperature.
  3. **Supercooled solvent:** if a solvent is below its melting point at the run temperature, its index is estimated
     from a liquid value at a higher temperature plus the ledger temperature slope. The result is labelled an
     estimate, and the slope is named.
  4. **Recording:** a ζ from this method is a transform with provenance: the formula, the ledger keys, the mixture,
     the temperature and the uncertainty.
- **Not decided here:**
  - the ζ value for any protocol or run (the author's choice, CLAUDE.md);
  - whether to run the 1 M κ sensitivity (strategy S6, about 40 GPU-hours);
  - a dispersion-based index (a follow-up, see the note).
- **Consequences:**
  - The EC index at 25 °C is an estimate until a primary source is in the ledger.
  - Any later ζ must state which of these rules it uses, or it is not comparable with 0.721.
