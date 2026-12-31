# A thermostat for the molecular centres in Drude runs (design note, for approval)

- **Status:** proposal of 2026-12-31, prepared by Claude Opus 5.6 (`claude-opus-5-6`). Nothing is built. The change of `spec/` is the author's.
- **Why:** R0's neat EMC does not run at its set temperature, so no R0 or R1 liquid result is final until this is settled.

## The problem

| R0, neat EMC, target 298.15 K | centres / K | rotation / K | internal / K |
|---|---|---|---|
| 1 fs, 20 ns (arm L) | 303.3 ± 0.3 | 302.8 ± 0.5 | 296.7 ± 0.1 |
| 0.5 fs, 5 ns | 304.1 ± 0.6 | 304.0 ± 0.3 | 296.5 ± 0.1 |

- **Not the time step:** the offset is the same at half the step
  ([study](../../studies/2026-12-30_r0-emc-thermostat-test/README.md) §10).
- **The cause, by exclusion and from the literature:** the Drude motion is held at 1 K and draws heat from the fast vibrations. The atoms'
  thermostat sees only the mean temperature and puts the heat back into all motions alike. So the vibrations end too cold and the slow
  motions too warm. [Son et al. 2019](https://doi.org/10.1021/acs.jpclett.9b02983) show this for acetone and an ionic liquid.
- **Effect:** at about 2 % per K (C0 README §4), 5 to 6 K raise EMC's D by 10 to 12 %. R0's D is 8 % above OPLS&Pol's.
- **Fixed-charge runs (M1) are not affected:** they have no cold Drude bath.

## Two differences from OPLS&Pol matter here

1. They used the temperature-grouped thermostat of Son et al. (LAMMPS `fix tgnpt/drude`): one chain for the molecular centres, one for the
   motion inside the molecules, one for the Drude motion.
2. They held the C–H bonds rigid (SHAKE). Son et al. find that flexible C–H bonds make the error in D much worse. The C0 README §3.3 expected
   this effect to be small; that expectation is not supported.

## Options

| | change | for | against |
|---|---|---|---|
| **A** | Temperature-grouped Nosé–Hoover, own implementation in the bridge | the published method and OPLS&Pol's; dynamics stay usable | new code; spec change; rotation stays in the group of the internal motion (below) |
| B | An existing OpenMM plugin (`scychon/openmm_drudeNose`, `z-gong/openmm-velocityVerlet`) | exists | both only for NVIDIA cards (CUDA), we have an AMD card; no licence stated in either repository; the second is tested by its author only up to OpenMM 8.1.2 |
| C | Rigid C–H bonds alone | as OPLS&Pol; removes the fastest vibrations | the bridge refuses constraints with Drude particles today; in Son et al. the error remained with rigid C–H |
| D | Langevin | correct centres (measured) | friction changes D and η; OpenMM's Drude version makes the vibrations 6 K too warm at 1 fs |

**Recommendation: A first, then C.** A removes the error of the centres; C also makes R0 the model that OPLS&Pol published.

**What A does not fix.** The internal group holds rotation and vibration together, so the same exchange goes on inside it: rotation can stay
too warm and vibrations too cold. Son et al. accept this for the internal motion. We measure rotation separately, so the test below will show it.

## How A could be built

- OpenMM's own integrator keeps the Drude thermostat; its thermostat on the atoms is switched off.
- Every few steps the bridge reads the velocities, applies one Nosé–Hoover chain to the molecular centres and one to the rest, and writes them
  back. This needs no GPU code. **Not tested:** the cost of the transfer, and whether the conserved energy can still be reported.
- If that is too slow or not clean, it has to become a GPU kernel, which is a larger task.

**Order:** a prototype in a study folder (no spec change), judged by the test; only then the spec key, the bridge code and its tests.

**Test (neat EMC, 5 ns at 1 fs, about 2.5 GPU h; limits fixed now):** centres within 1 K or 2 SE of 298.15 K; rotation and internal motion
reported; drift not larger than arm L's 3.0 kJ/mol/ps. Before that, on the CPU: the split of the kinetic energy is exact, and a box without
Drude particles keeps all three temperatures.

## Questions for the author

1. **Option A, prototype first?** (Recommended: yes.)
2. **Spec, after a passed test:** a group for the molecular centres in `[thermostat]`, required for Drude packages with Nosé–Hoover, so that no
   run can fall back to the faulty scheme unnoticed? (Recommended: yes.)
3. **Rigid C–H bonds for R0 and R1 afterwards?** They change the model of the internal motion, for R1 as well. (Recommended: decide after the
   prototype, with the measured rotation and vibration temperatures.)

Until then: C0's stages 1 and 2 stay held, no R1 liquid run starts, and R0's D and liquid energy for EMC stay provisional.
