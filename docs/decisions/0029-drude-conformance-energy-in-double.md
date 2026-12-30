# 0029 — Drude packages: the start-up energy is checked in a double context, the run steps in mixed (amends 0012 §2) — WITHDRAWN

- **Status:** **withdrawn 2026-12-29** by Claude Opus 5.6 (`claude-opus-5-6`) under PyProgMo's delegation; open to overrule. The GPU part missed
  reading 3: HIP mixed deviates by 3.3·10⁻⁴ in the forces, limit 2·10⁻⁴
  ([delegated-2026-12-29.md](delegated-2026-12-29.md) D3). The text below is the draft as it was. Written 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under #73 Q73.3
  (polarizability.md §8: "(b′) may be written up as an ADR amending ADR 0012 §2 … The ADR needs its own approval").
  It becomes a proposal only if the GPU part of the diagnosis (job `j20261219-145501-a50c`) meets readings 1 and 3 of
  `studies/2026-12-17_pol-precision-terms/README.md` §4 for HIP mixed (row A of the outcome table in polarizability.md
  §8). Otherwise it is withdrawn. The number is provisional, in case another ADR takes 0029 first.
- **Context:**
  - ADR 0012 §2 requires the start-up single point to agree with the Rust engine within 10⁻⁶ in energy for every
    precision. On the 7036-atom R0 box with 3708 Drude particles HIP mixed gives 1.9·10⁻⁶ (job `6d27`) and HIP
    double 1.9·10⁻⁷ (job `977e`). The forces pass in both (1.7·10⁻⁵ against 2·10⁻⁴ in mixed).
  - The diagnosis puts the deviation in OpenMM's PME handling of the large core and Drude charges, not in our
    Thole/Tang–Toennies kernels. On the CPU platform the deviation is nearly the same on two very different
    configurations (+0.109 and +0.113 kJ/mol), and the energy changes of barostat-like volume moves are off by at most
    0.046 k_BT. *[HIP mixed: fill in from `summary.md` of job `j20261222-111710-bb65`.]*
  - The relative energy criterion also depends on the configuration: the conformance configuration displaces every
    particle by 0.01 nm and has +4.06·10⁵ kJ/mol, mostly spring and bond strain. The same absolute deviation is
    9·10⁻⁶ of the relaxed start energy.
  - Double costs about 4× mixed for Drude MD. Set A of the Gruber campaign is about 200 GPU days in double against
    41–61 in mixed (Gruber design §8.1).
- **Decision (proposed for packages with Drude particles only):**
  1. **Two start-up single points, same configuration, same platform.**
     - (i) **In a double-precision context:** energy within 10⁻⁶ and forces within 10⁻⁵ of the Rust engine. This is
       the model identity check of ADR 0010 and ADR 0012 §2 at full precision. The 10⁻⁶ limit does not change.
     - (ii) **In the run's own mixed context:** forces within 2·10⁻⁴ (ADR 0012 §2, unchanged). Its energy deviation is
       recorded, not judged.
     A run starts only if both pass. Both results go into the run log and the H5MD provenance.
  2. **Admission (ADR 0012 §3, unchanged criteria):** before the first production run of a Drude model in mixed, the
     statistical comparison with double runs on a Drude box (the R0 box, NPT with POL-D3p, then NVT): ρ, U, T and P
     within 3 combined standard errors; the first-peak height of a structural RDF within 3 combined standard errors;
     conserved-energy drift in NVT at most 2× that of double plus 1 kJ/mol/ps. It is repeated when the stack changes
     (GPU, ROCm, OpenMM, image).
  3. **Unchanged:** mixed only for thermostatted production runs; double for NVE, validation runs and conformance
     comparisons (ADR 0012 §1). Plain packages keep ADR 0012 §2 as it is (they pass it).
- **Consequences:**
  - **Code (ucmd-engine bridge, test-first):** the conformance step builds a second `Context` in double for packages
    with Drude particles (a few seconds at start-up) and reports both results. Tests: a package whose mixed energy
    fails 10⁻⁶ but whose double energy passes starts; a package with a wrong parameter is refused by (i).
  - **Order:** the bridge change comes before the admission run. Today's check refuses a mixed Drude run at start, so
    the comparison cannot run in mixed until (i) and (ii) exist.
  - **Queue:** `gpu-hip-mixed-pol` becomes usable for Drude production after the admission run and the bridge change.
    `gpu-hip-double-pol` stays for validation and NVE runs.
  - **Cost:** the admission run is about 5–6 GPU hours on the R0 box at the measured speeds (estimate; the precedent
    `validation/e37-precision` runs NPT 1 ns and NVT 0.2 ns per precision). Saving: R1 production in mixed, set A
    41–61 GPU days instead of about 200.
  - **What the check no longer guards:** a defect that shows only in the mixed energy, and not in the double energy
    or in the mixed forces. By construction that is a precision effect. Whether it biases the ensemble is what the
    admission comparison tests.
- **Open for the author (not settled by this draft):**
  1. Should (ii) also check the forces on a relaxed configuration, where the CPU platform misses 2·10⁻⁴
    (6.4·10⁻⁴)? That would be a new criterion. Reading 3 of the diagnosis measures it once, not at every start.
  2. May the Green–Kubo runs use the mixed pressure tensor? It is 5.3–13.7 bar off against the analytic virial in
     mixed, ≤ 0.24 bar in double (ucmd-engine `validation/pol-d3p-npt` §3). ADR 0012 §3 has no tensor criterion; the
     plain-model Green–Kubo runs use the mixed tensor (2.2 bar).
  3. Is the e37-precision length (NPT 1 ns, NVT 0.2 ns per precision) enough for a Drude box? ADR 0012 §3 does not fix
     a length.
  4. Is the comparison repeated for a new Drude model (R1 after R0), or does one Drude box admit every Drude model
     on the same stack? ADR 0012 §3 names only stack changes.
