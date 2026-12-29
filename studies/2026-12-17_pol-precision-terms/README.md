# 2026-12-17 — Why does the Drude energy fail the conformance check in mixed precision? (issue #73, option c)

**Status: done (2026-12-29): GPU part read, cause found, §9.** Before: CPU part done, GPU part queued (2026-12-19) (decision Q73.2, `docs/design/polarizability.md` §8; result §6). Written before any run
(publication rule). Two queue jobs, both small. Nothing here changes the model, a tolerance or a parameter.

## 1. Question

On the 7036-atom R0 box (1 M LiPF₆ EC:EMC 3:7, 3708 Drude particles) HIP mixed precision fails the start-up
conformance check: energy 406265.0258 against the Rust engine's 406265.8033 kJ/mol, i.e. **0.78 kJ/mol absolute,
1.9·10⁻⁶ relative** against the limit 10⁻⁶ of ADR 0010/0012; forces 1.7·10⁻⁵, within the mixed tolerance 2·10⁻⁴
(job `6d27`, `studies/2026-12-12_pol-chain-smoke/README.md`). HIP double passes (1.9·10⁻⁷). The same happens for neat
EC on OpenMM's CPU platform (2.1·10⁻⁶; `studies/2026-12-12_pol-c0-neat-r0/README.md` §7).

1. **Which term of the model carries the 0.78 kJ/mol?** One force group per OpenMM force, PME reciprocal space apart.
2. **Does it matter for dynamics?** Force error per term, and the error of ΔU in barostat-like volume moves (the Monte
   Carlo barostat accepts on ΔU; an error of a sizeable fraction of k_BT would bias the density, G1 of the Gruber
   design).
3. **What does double really cost?** The 4× of #73 compares a double run of the full chain (7.7–8.0 ns/day) with a
   mixed timing script on a busy CPU (33.5 ns/day, ucmd-engine `validation/pol-d3-drude` §5). This times both
   precisions in the same harness.

**Hypothesis (stated before the run):** the deviation is single-precision rounding of the PME exclusion correction of
each core and its own Drude particle (charges of several e at 0.002–0.02 nm: #73 cites ±2.7 e, the bridge fixture
has up to 4.1 e on a core; about 1.2·10³ kJ/mol per pair in the fixture, cancelled by the reciprocal sum), not an error of our Thole/Tang–Toennies kernels. Support so far:

- the POL-D3 report (§6) expected about three lost digits from the near-cancelling charges;
- a plumbing smoke test of `precision_terms.py` on the 28-particle bridge fixture `drude-ec2-lipf6.ucsys` (20 Drude
  particles, CPU platform against Reference, 2026-12-17; seconds of CPU): every group agrees to 10⁻⁴ kJ/mol except
  "PME direct space and exclusion corrections" (+25 031 kJ/mol, error +0.0025), which cancels against the reciprocal
  group (−25 562 kJ/mol). **A smoke test of the script, not a result.** 0.0025 kJ/mol over 20 pairs is 1.3·10⁻⁴ per
  pair; 0.78 kJ/mol over 3708 pairs is 2.1·10⁻⁴: if this per-pair scaling holds, the error is a systematic bias per
  pair (it grows with N), not random rounding (which would grow with √N).

## 2. Inputs

- Configuration `reference`: the conformance single point of job `6d27`/`977e`
  (`../2026-12-12_pol-chain-smoke/runs/r0_m1start/T20C/out/backend-reference/`: all particles displaced by 0.01 nm,
  Drude particles included, so E = +4.06·10⁵ kJ/mol is mostly spring and bond strain).
- Configuration `relaxed`: the package positions with the Drude particles relaxed, as a run starts (run energy about
  −8.4·10⁴ kJ/mol, thermo row 0 of `977e`). **The relative energy criterion depends on the configuration:** the same
  0.78 kJ/mol is 9·10⁻⁶ of the relaxed energy. This configuration shows the margin a production start would have,
  in double too.
- Model and settings: the run.toml of that run (cutoff 1.4 nm, PME 10⁻⁵, LJ tail), the system built by the bridge of
  the worktree `ucmd-engine-pol-eb50e42` (ucmd-engine `main` with POL-D3p, the code the `-pol` queue tags switch to;
  its Drude model is that of b3ad7b4, which wrote the reference: only the pressure probe and the barostat check differ).

## 3. Protocol (`precision_terms.py`, `run.sh`)

| job | command (from the UnitcellMD root) | tag | platforms | time |
|---|---|---|---|---|
| CPU | `bash studies/2026-12-17_pol-precision-terms/run.sh cpu` | `cpu` | Reference, CPU (single-precision pair forces) | about 10–20 min |
| GPU | `bash studies/2026-12-17_pol-precision-terms/run.sh gpu` | `gpu-hip-double-pol` | Reference, HIP mixed, HIP double; 5000 steps each for timing | about 10 min |

    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> \
        --title "#73 precision terms (CPU)" -- bash studies/2026-12-17_pol-precision-terms/run.sh cpu
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> \
        --title "#73 precision terms (GPU)" -- bash studies/2026-12-17_pol-precision-terms/run.sh gpu

The tag of the GPU job only selects the worker; the script makes its own contexts in both precisions. Per configuration
and platform the script writes the energy and the largest force deviation from Reference of every force group, the
conformance metrics against the Rust engine (configuration `reference`), the magnitudes that cancel (PME self energy,
reciprocal part of the core–Drude pairs, NumPy float64), ΔU errors for relative volume changes ±5·10⁻⁴, ±10⁻³,
±2·10⁻³ (molecules and their Drude particles translated rigidly with their scaled centres, as OpenMM's barostat does
with these packages, ucmd-engine `validation/pol-d3p-npt` §1), and with `--timing-steps` ns/day of the run's
`DrudeNoseHooverIntegrator`. Output `out/cpu/`, `out/gpu/` (JSON, small, not in git).

## 4. Readings (fixed now)

These are readings for the author's decision on #73, not acceptance criteria; the 1e-6 limit is not touched.

1. **Located in PME** (≥ 80 % of |ΔE| of the mixed or CPU platform in the two NonbondedForce groups, and the core–Drude
   reciprocal magnitude ≥ 10⁵ × |ΔE|): the deviation is OpenMM's single-precision handling of the large Drude charges,
   not our kernels. Then either (a) double stays, or a remedy is designed: a numerically stable form of the core–own-
   Drude exclusion correction in the bridge (whether OpenMM allows this without changing the model is that design's
   first question), or the variant (b′) of polarizability.md §8 (energy check in a double context, run in mixed),
   which needs an ADR amending ADR 0012 §2.
2. **Located in our Thole/TT forces** (`CustomNonbondedForce: Thole/TT pairs`, `CustomBondForce: Thole/TT …`): a
   formulation fix in `drude.py` (ucmd-engine), test-first, then the check again.
3. **Dynamics:** force errors per group below the mixed tolerance 2·10⁻⁴, and |ΔU error| of every volume move below
   0.1 k_BT, say that mixed is plausible for NVT and NPT. Then ADR 0012 §3's statistical comparison (NPT ρ, U, T, P,
   RDF, drift; mixed against double on a Drude box) is the admission test, as it was for the plain model
   (`validation/e37-precision`). If either fails, mixed is not pursued.
4. **Speed:** if double is within 2× of mixed in the same harness, (a) costs less than #73 assumes and the campaign
   numbers of `docs/research/gruber/plan_numbers.py` (§8.1 of the Gruber design) are recomputed with the measured
   ratio.

## 5. Not covered

- The pressure tensor: measured already (mixed 5.3–13.7 bar against the analytic virial, double ≤ 0.24 bar;
  `validation/pol-d3p-npt` §3); for the plain M1 box mixed is 2.2 bar (`validation/v1-pressure-tensor` §2).
- The other boxes (neat EC, DMC, EMC of C0; the R1 Gruber boxes): the script takes any run.toml and reference
  directory; C0's EC box is the obvious second input once its first run has written one.

## 6. Result (CPU part, 2026-12-19; the GPU part is queued)

Jobs: CPU `j20261219-145501-4878` (done), GPU `j20261219-145501-a50c` (queued behind the M1 runs of 2026-12-16). Both
run a copy of this folder at `local/2026-12-17_pol-precision-terms/` in the checkout of the queue (scripts identical to the ones
here, checked 2026-12-21), so their output is in `out/cpu/` and `out/gpu/` **there**, not in this folder.

Below, "CPU" is OpenMM's CPU platform (single-precision pair forces) against OpenMM's Reference platform (double). **It is
not HIP mixed.**

| | configuration `reference` | configuration `relaxed` |
|---|---|---|
| ΔE, all terms | +0.1094 kJ/mol | +0.1131 kJ/mol |
| of which PME direct space and exclusion corrections | +0.1109 | +0.1132 |
| PME reciprocal space | −0.0026 | +0.0001 |
| largest other term | +0.0021 (Thole/TT pairs) | −0.0005 (LJ) |
| ΔE relative to the energy of the configuration | 2.7·10⁻⁷ | 1.3·10⁻⁶ |
| largest force deviation, relative to the largest force | 9.6·10⁻⁶ | **6.4·10⁻⁴** (all of it in PME direct space) |

- The Reference platform agrees with the Rust engine to 3·10⁻¹⁰ in energy and 5·10⁻¹⁴ in forces.
- The reciprocal energy of the core–own-Drude pairs is −5.02·10⁶ kJ/mol, 4.6·10⁷ times the deviation.
- ΔU error of the six volume moves: at most 0.046 k_BT (limit of §4: 0.1 k_BT).

**Readings (§4), for this platform:**
- **1 applies: located in PME.** The two NonbondedForce groups carry 99 % and 100 % of ΔE. Our Thole/TT kernels
  (reading 2) are not the cause.
- **3 is met for ΔU and missed for the forces.** In the relaxed configuration, where a run starts, the force deviation
  is 6.4·10⁻⁴, above the mixed tolerance of 2·10⁻⁴. The conformance configuration does not show this, because its
  largest force is dominated by the displaced springs.
- **What this does not say:** HIP mixed deviated by −0.78 kJ/mol on the same box (job `6d27`), seven times more and with
  the other sign. So neither the size of the error nor the force result may be carried over. The GPU part decides
  reading 3 for HIP mixed. If it misses the forces too, mixed is not pursued and the campaign stays in double.
- The speed ratio (reading 4) also needs the GPU part.

## 7. Reading the GPU part (`summarize.py`, added 2026-12-22)

`summarize.py` applies the readings of §4 as written to the JSON of `precision_terms.py`. Readings 1, 3 and 4 use the
numbers of §4 on both configurations and count as met only if met on both. Reading 2 has no number in §4, so its share
is shown and not judged. The script also lists each platform's conformance against ADR 0012 §2 and the per-group table.
It decides nothing and changes no limit. Standard library only; `test_summarize.py` reproduces §6.

    python3 -I summarize.py out/gpu/precision_terms.json --cpu out/cpu/precision_terms.json   # writes out/gpu/summary.{md,json}

Job: `j20261222-111710-bb65` (CPU, priority 5, `--after j20261219-145501-a50c`). It runs the queue's copy in
`local/2026-12-17_pol-precision-terms/` (identical to this script at its first commit). Its log and `out/gpu/summary.md`
there hold the result.

**One choice made in the script, for the author to check:** §4.1 says "≥ 80 % of |ΔE| in the two NonbondedForce
groups". The script reads this as the signed sum of the two groups' ΔE over the total ΔE, which is how §6 got its 99 %
and 100 %. It also prints their share of Σ|ΔE| over all groups (97 % and 99 % for the CPU platform), so that a reading
that depends on the choice is visible.

## 8. Proposal P1: which particles carry the force deviation (2026-12-22; **not submitted, waits for the author**)

**Question.** In the relaxed configuration the CPU platform misses the mixed force tolerance (6.4·10⁻⁴ against
2·10⁻⁴, §6). Is that deviation internal to core–own-Drude pairs, or does it act on the atoms? An equal and opposite
error on a core and its Drude particle moves only the Drude particle, by δF/k. An error in the pair's sum moves the
atom. §4's reading 3 judges the largest component of either kind. P1 changes no reading; it says where a deviation sits,
which a bridge remedy (row B of polarizability.md §8) would need to know.

**What `force_breakdown.py` reports** for each platform and configuration (`relaxed`, and `reference` from the
conformance directory), for all terms and for the PME direct-space group alone:
- the largest deviation of any particle (the measure of §6);
- the largest net deviation on an atom (core plus Drude particle, which the bridge's `atom_forces` sums);
- the largest relative part, and the static Drude displacement it would cause (|relative part| / k, with the pair's
  own spring);
- the largest deviation per molecule type, and the particles with the largest deviation (atom type, core–Drude distance).

**Plumbing test, not a result** (28-particle bridge fixture `drude-ec2-lipf6.ucsys`, CPU platform against
Reference, relaxed, 2026-12-22, seconds of CPU). The largest particle deviation is 8.0·10⁻⁵, the largest net deviation
on an atom 1.8·10⁻⁶. The largest static Drude displacement is 5.7·10⁻⁷ nm, at a core–Drude distance of 1.2·10⁻³ nm. The
top particles are core–Drude pairs of EC (C21) and PF₆⁻ (P, F). Whether the R0 box shows the same is what P1 measures.

**Jobs, after the author's go** (from the UnitcellMD root; the scripts must be in the queue's checkout, or in a copy
under `local/` as for §6):

    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> \
        --title "#73 P1 force breakdown (CPU)" -- bash studies/2026-12-17_pol-precision-terms/breakdown.sh cpu
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double-pol --as <session> \
        --title "#73 P1 force breakdown (HIP mixed)" -- bash studies/2026-12-17_pol-precision-terms/breakdown.sh gpu

CPU about 5 min (the CPU part of §6 took 2.5 min with more evaluations); GPU about 5 min (estimate). Output
`out/breakdown-<mode>/force_breakdown.json`. Tests: `test_force_breakdown.py` (the split is exact; a run on the bridge
fixture, which needs OpenMM and `UCMD_ENGINE` pointing at an engine checkout, or is skipped).

## 9. GPU result and the cause of the energy deviation (2026-12-29)

**GPU part** (job `j20261219-145501-a50c`, OpenMM 8.5; `summarize.py` by job `j20261222-111710-bb65`):

| reading (§4) | HIP mixed | HIP double |
|---|---|---|
| 1, located in PME | met | met |
| 3, dynamics: largest force deviation of a group, relaxed (limit 2·10⁻⁴) | **3.3·10⁻⁴, not met** | 4.2·10⁻⁷, met |
| 3, largest ΔU error of a volume move (limit 0.1 k_BT) | 0.054 | 0.000 |
| 4, speed | 46.3 ns/day | 12.1 ns/day, ratio 3.8, not within 2× |

By §4.3 mixed is not pursued ([decision D3](../../docs/decisions/delegated-2026-12-29.md)).

**Why does HIP double deviate at all?** In 64-bit arithmetic +0.19 kJ/mol on 5·10⁶ is far too much. OpenMM 8.5's GPU source shows
that charges, the products k_e·q_i·q_j of excluded and of 1–4 pairs, and q² in the self energy are 32-bit in every precision mode
(`CommonCalcNonbondedForce.cpp`, `kernels/nonbondedParameters.cc`, `kernels/pmeExclusions.cc`). `float32_storage.py` applies exactly these
roundings on the CPU. No measured deviation enters it.

| box | part | predicted / kJ mol⁻¹ | HIP double − reference / kJ mol⁻¹ |
|---|---|---|---|
| R0 electrolyte (this study) | PME direct space and exclusions | +0.1935 | +0.1935 |
| | PME reciprocal space, with self energy | −0.1240 | −0.1239 |
| neat DMC, refused at start (`j20261221-093522-eb2b`) | electrostatics; measured: all terms | −0.211 | −0.209 |
| neat EMC, passed (same job) | electrostatics; measured: all terms | −0.041 | 0.038 (the log gives no sign) |

- In the R0 box the bonded terms add about +0.005 kJ/mol on HIP. They are not predicted here; that is the size of what remains.
- **This is the offset polarizability.md §8 suspected:** at small core–Drude distance the exclusion term is nearly constant, and all
  pairs of a kind round alike. So it grows with the number of molecules and hardly depends on the configuration.
- **Not explained here:** the larger deviation of HIP mixed (−0.78 kJ/mol), where the arithmetic is 32-bit as well.
- **Run it:** `PYTHONPATH=<ucmd-engine eb50e42>/bridge/src tools/oracle/.venv/bin/python float32_storage.py RUN_TOML BACKEND_REFERENCE_DIR`
  (seconds; OpenMM 8.6.1, Reference platform).
