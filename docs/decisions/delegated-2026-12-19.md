# Decisions of 2026-12-19: the open issues (partly under the author's delegation; open to overrule)

**Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19).**

The author (PyProgMo), 2026-12-19: "I delegate both tasks back to you", on the campaign cost and the outdated engine of
the `-pol` queue tags; and "spawn an agent that makes the decisions. Take the agents recommendations … change them to
decided", on the table of recommendations for the open issues.

So this file has two kinds of decisions, and they are kept apart:

- **Part A, adopted:** Claude recommended, the author adopted the recommendation.
- **Part B, delegated:** the author left the choice to Claude, or the question came up only while the recommendations
  were carried out. Claude chose. The author did not choose these personally and may overrule each of them.

Nothing here chooses a force-field parameter outside the R1 choices of #76, loosens a tolerance or moves a band. R1
itself is not approved: the author still reviews it (POL-D6).

## Part A: recommendations the author adopted

| issue | decision | where it is written |
|---|---|---|
| #72 Gruber campaign | Q1–Q10. The protocol is fixed; the run lengths after the anchor are not (Q7). Scope: B1 | [gruber-campaign.md](../design/gruber-campaign.md) §10 |
| #73 precision of Drude runs | HIP double for now; find the cause (two jobs); mixed only through an ADR and a statistical comparison with double. The 10⁻⁶ limit stays | [polarizability.md](../design/polarizability.md) §8 |
| #74 start state of C1 | the minimized fixed-charge twin, as for C0; M1's packing as the fallback. One builder command `ucmd-build positions` | polarizability.md §10 |
| #75 barostat and Drude particles | a barostat never changes a core–Drude vector; spec 0.2.1 | [ADR 0028](0028-barostat-and-drude-particles.md) |
| #76 R1 choices | PF₆⁻ charges without the RESP restraint; EMC charges from both low conformers; Dang's Li⁺ LJ; a Drude particle on Li⁺ with α = 0.0290 Å³; everything else as run. Bands unchanged; the q′ (EC, DMC) and carbonyl α results are recorded as misses | polarizability.md §4 |
| #77 C0 gate | Q1–Q4; all of C0 in double; EC at 25 °C as a labelled extra | `studies/2026-12-12_pol-c0-neat-r0/README.md` §9 |
| #78 queue autostart | the queue starts at boot | [queue.md](../design/queue.md) §6 item 4 |
| #79 unreadable files | the reviewed rescue script, in one boot of kernel 6.12 with the queue switched off. **Not done yet: needs the author's reboot** | STATUS.md, 2026-12-19 |
| #80 ADR 0027 | accepted with amendments; Q27.1–Q27.8 | [ADR 0027](0027-ab-initio-first.md) |
| #10, #11 trials T5 and T6 | superseded by the polarizable route, with conditions for a revival | [T5](../research/trials/T5-charge-scaling.md), [T6](../research/trials/T6-li-carbonyl-correction.md) |

**Jo's recorded answers** (2026-12-14, #72, #73, #77). These issues were assigned to Jo, but their rule asks for a
delegating comment, and there is none. The decisions of today replace the question of whether they counted. They agree
with Jo's answers except in four points: when the size check of #72 Q5 runs, the run lengths of #72 Q7, whether to look
for the cause in #73, and double for all of C0 in #77 Q4.

## Part B: chosen by Claude under the delegation

### B1. Campaign cost (#72): commit to the anchor point only

- **Decision:** the first campaign run is R1 at 1 M, 25 °C (about 15 GPU days in double). The rest of set A1, then A2 and
  the size check, are decided after its report. Sets B and C are not started in double. The M1 control on A1 may run
  earlier. The bands G1–G8 do not change. The start needs C0 passed, R1 reviewed and the #73 diagnosis read.
- **Why:** set A with its controls is now estimated at about 270 GPU days in double, not 40–70. The estimate rests on a
  modelled speed and on M1's noise. The anchor measures both, and it is already a test against Gruber.
- **What would change it:** mixed precision admitted for Drude runs (about 60–90 GPU days for set A with its controls), or
  a measured cost of the anchor that differs clearly from the estimate.
- **Note from #83:** a standard error from three runs is itself uncertain by about 50 %. The anchor report therefore shows
  the value of every replica, not only mean and SE.

### B2. Engine of the `-pol` queue tags: ucmd-engine `eb50e42`

- **Decision:** both tags use a separate build and worktree of `eb50e42`, which has Drude NPT and the pressure tensor
  (POL-D3p). The old build of `b3ad7b4` stays in place as the way back.
- **Evidence before the switch:** the whole bridge test suite against the new build, 128 tests, all passed. It contains
  the Drude pressure tensor, Drude NPT and the conformance check. No GPU run was made with the new build; the GPU check of
  the same bridge code is in ucmd-engine `validation/pol-d3p-npt`.
- **Takes effect** at the next restart of the GPU worker. The worker was busy, so it was not restarted.
- **What would change it:** a failed start check of the first run on the new build. Then go back to the old configuration.

### B3. IR spectra have one intensity column (#82)

- **Decision:** the IR table keeps "classical = harmonic-corrected" and drops the separate "harmonic" column. Raman keeps
  both. This refines item 2 (A9, A10) of [delegated-2026-12-04.md](delegated-2026-12-04.md).
- **Why:** for the IR the two are equal by algebra (the review of #82), so a second column repeats the same numbers and
  looks like a second result.
- **What would change it:** a comparison of IR intensities with an experiment that needs another correction, with a source.

### B4. Single points of the Li⁺(S)₄ clusters (#11): released

- **Decision:** the ωB97M-V/def2-TZVPD single points run now, at low priority (job `j20261219-145646-a1fd`, about one CPU
  day, estimate). They are the reference of R1's report-only check L7.
- **Why:** L7 compares with these energies, and they do not exist. It is the only check of R1 at four-fold coordination.
- **What would change it:** CPU work that R1 itself waits for. Then this job yields.

### B5. The model's refractive index is reported (#10)

- **Decision:** results of R0 and R1 report n_D and ε∞ from the molecular α at the model's own density, beside the value
  1.387 (25 °C) computed from measured n_D of the solvents. No pass band.
- **Why:** Q-AI.3 asks for the test. No source gives a scatter from which a band could be fixed.
- **What would change it:** a measured n_D of the mixture.

### B6. Smaller choices on T5, T6 and IM-A0

- **If T5 is revived:** one ζ, the 25 °C value, for all temperatures; ζ(T) only as a sensitivity estimate. A measured
  n_D(T) of EC and EMC would change it.
- **The σ_Li scan of 25 November** no longer counts as evidence on a hard Li–O wall. It varied a soft repulsion. It stays on
  record for what it measured.
- **IM-A0 step A0.3** (a liquid run with the cited Li⁺ LJ) is parked. It waited for the EMC of SC-7, and SC-7 is stopped
  (ADR 0027, Q27.5).

### B7. C0 stage 2: the 25 °C run of EC is a system of its own (#77)

- **Decision:** stage 2 starts each EC temperature from its own stage-1 volume. The package for 25 °C is called
  `ec_200_T25C`.
- **Why:** one package per species would have started the 25 °C run at the density of 20 °C.

## Open points after today

The list is kept in [STATUS.md](../STATUS.md) (entry of 2026-12-19) and in [tasks.toml](../tasks.toml).
