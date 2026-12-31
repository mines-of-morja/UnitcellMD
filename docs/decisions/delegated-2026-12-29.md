# Decisions of 2026-12-29: the DMC start check, R0's thermostat, precision, prepared jobs (delegated; open to overrule)

**Decided 2026-12-29 by Claude Opus 5.6 (`claude-opus-5-6`) under PyProgMo's delegation of the same day.** The author gave the
four points "What needs a decision" of the 2026-12-29 summary back to Claude ("I give 6. what needs a decision back to you").
They did not choose these personally and may overrule each. Nothing here changes `spec/`, `CLAUDE.md`, a tolerance, a band or a
force-field parameter. Unpausing the queue workers and updating `ucmd-engine` were not part of the delegation.

## D1. The DMC start check: cause found, the limit stays (#73, C0)

- **Cause:** OpenMM's GPU code keeps charges and charge products as 32-bit numbers in every precision mode, "double" included.
  A Drude core and its Drude particle carry up to 3–4 e, so PME adds and subtracts millions of kJ/mol for them. The products are
  rounded one by one, and every molecule of a kind rounds alike, so the errors add up instead of averaging out.
- **Evidence:** `studies/2026-12-17_pol-precision-terms` §9. Those roundings alone, with nothing fitted, give −0.211 kJ/mol for
  DMC (measured −0.209) and, for the R0 electrolyte box, +0.1935 and −0.1240 in the two PME groups (measured +0.1935 and
  −0.1239).
- **What it means:** neither our model nor the engine is wrong. The deviation is nearly a constant: the forces pass (8.9·10⁻⁸
  against 10⁻⁵), and in the R0 box the energy differences of volume moves are off by less than 0.001 k_BT in HIP double. DMC fails and EMC
  passes because of how their charges happen to round.
- **Decision:** the 10⁻⁶ limit stays. The start check should compute this known offset from the package's own charges, subtract
  it, print it, and apply the same limit to the rest. A wrong parameter is still caught, because the offset comes from the
  package and not from the measured deviation. This is an engine change, test-first, with a dated note in ADR 0012; not written yet.
- **Rejected:** a wider limit (it would hide real errors); switching the energy check off for Drude packages; a patched OpenMM
  (a private build to maintain). Reporting it to OpenMM is worthwhile and is the author's step.
- **What would change it:** a package whose deviation the prediction does not explain.

## D2. R0's 5 K offset: test the thermostat before any further R0 or R1 liquid run

- **Finding:** in R0's EMC run the molecule centres sit at 303.3 ± 0.3 K and the internal vibrations at 296.7 ± 0.1 K, for a
  target of 298.15 K. Son et al. 2019 report this pattern for dual Nosé–Hoover thermostats with flexible Drude molecules.
- **Decision, step 1, a test that can fail:** the same EMC box and start in plain OpenMM with `DrudeLangevinIntegrator`, at least
  2 ns after 0.5 ns of equilibration (about 1.5 GPU h at the 42.8 ns/day of arm L). Langevin noise acts on every particle, so
  the heat flow has no slow motion to pile up in.
  - Centres within 2 SE or 1 K of the target: the Nosé–Hoover scheme causes the offset. Go to step 2.
  - Centres still more than 3 K too warm: the explanation is wrong. Look at the bridge and the model first.
  - In between: extend the run once, to 5 ns.
  - It is a diagnostic only. Langevin friction changes D, so no transport is read from it.
- **Step 2, if confirmed:** a design note for a thermostat with a separate group for the molecular centres (temperature-grouped
  Nosé–Hoover, as OPLS&Pol used). It needs a spec change, so the text goes to the author. Open for that note: OpenMM 8.5 has no
  such integrator, so it must be built or taken from a plugin.
- **Update 2026-12-30:** the run gave "confirmed", but step 1 was too weak a test: it cannot exclude a heat source, and arm L's conserved
  energy drifts by 3.0 kJ/mol/ps. Step 2 waits for the drift runs ([study](../../studies/2026-12-30_r0-emc-thermostat-test/README.md) §7).
- **Until then:** R0's D for EMC (9.86 ± 0.33 · 10⁻¹⁰ m²/s) is provisional. C0 stages 1 and 2 stay held, also if D1's fix lands
  first. They are held by the failed job `eb2b`, which is therefore not requeued or closed. No R1 liquid run starts.

## D3. #73: Drude runs stay in double; ADR 0029 is withdrawn

- **Evidence:** job `j20261219-145501-a50c`. HIP mixed misses the force criterion fixed before the run (3.3·10⁻⁴ against 2·10⁻⁴
  in the relaxed configuration); HIP double meets all of them. This is row B of the outcome table in polarizability.md §8, whose
  consequence was fixed beforehand: "mixed is not pursued", and #73 closes with (a).
- **Cost:** double runs 3.8 times slower than mixed (12.1 against 46.3 ns/day on the R0 box), so set A in R1 stays at about 200
  GPU days (estimate of the campaign design). Only the anchor point is committed (delegated-2026-12-19, B1); that stands.
- **P1 (which particles carry the force error) is not run.** With double final for now, no decision depends on it.
- **What would change it:** a stable form of the core–own-Drude correction in OpenMM or the bridge. Worth a look only if R1
  passes its anchor point, because only then does the factor of 3.8 cost anything.

## D4. The prepared jobs

| job | decision | state |
|---|---|---|
| INV-1, t₊ of M1 | submit | `j20261229-194416-cea2`, CPU, about 10 min |
| INV-2, slopes of EMC's density and ΔH_vap | submit | `j20261229-194416-e20c` (gas, about 46 min), then `-cf55` (about 40 min), CPU |
| the L₊₊ check (SC-2 §10 E) | submit | `j20261229-194416-61d2`, CPU, about 30 min |
| NaCl pre-test, Step 0 | later | needs a build with ucmd-engine#28 |
| the run on the old engine | later | needs the start package of the NaCl pre-test |

- **Why the first three:** no GPU, about 2 h together, and criteria fixed beforehand. INV-1 and INV-2 ask where M1's error comes
  from. The inputs were checked before submitting. The queue workers are paused, so they wait.
- **Why not the last two:** the main checkout's `ucmd-engine` stays at `a91ed6b` until the last M1 run (`j20261221-214019-8bb2`) is
  done. **Order:** `8bb2` and the three CPU jobs, then the engine update, then the NaCl pre-test, then the old-engine run.
