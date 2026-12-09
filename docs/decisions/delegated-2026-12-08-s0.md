# Decisions of 2026-12-08: S0 into the design, NaCl cancelled, SC-7 confirmation, Gates B1a/B2a closed

The author, 2026-12-08: "cancel the NaCl runs, make the decisions to integrate S0 into the project. Run the EMC refit
again and finish 4" (item 4 of the open list: Gates B2a and B1a, approved but not closed formally). Session
`unitcellmd-74`. N1 and R1 carry out the author's orders. S1–S4 are taken under the delegation and are open to overrule.
Nothing here changes `spec/` or pushes.

## S1 — the S0 rule applied: LJ + Drude

- **Numbers:** `tools/abinitio/results/s0_cost_hip_ig.json` (job `j20261207-142253-e732`). SAPT-FF + Drude costs 5.24×
  the LJ model with the plain evaluation and 6.97× with interaction groups; the smaller is above 4. LJ + Drude costs
  2.31× (plain) and 2.99× (groups).
- **The rule, fixed before the run** (`tools/abinitio/README.md`): SAPT-FF + Drude is kept only at ≤ 4×; otherwise LJ +
  Drude with the cheaper evaluation. So the AI-2 model is **LJ + Drude, plain evaluation**. The plain SAPT-FF value rose
  from 4.76 to 5.24, so the timing-noise clause does not apply.
- **Side finding:** interaction groups are slower on the GPU too. They are not used.

## S2 — what the fallback keeps of requirement 2 (one term per effect)

- **Decision:** C6 and C12 of the LJ are fitted separately, C6 to the SAPT dispersion and C12 to SAPT exchange plus the
  short-range rest, with q (ESP) and α (probe ESP) from monomers. Geometric combination. No fit to total energies.
  SAPT induction is a test of the Drude model. Design §2.1.
- **Why:** a single 12-6 fit to totals would lose "the why" (the reason the design first ruled LJ out). Separate fits
  keep a counterfactual handle on each coefficient. The form needs no new spec pair form (spec 0.1.2 has LJ with the
  geometric rule and pair overrides).
- **What is lost, stated as a limit:** exchange is an r⁻¹² wall and dispersion is undamped.
- **What would change it:** the C12 fit failing the bands of the implementation design in the attractive region; then
  the form question goes back to the author with numbers.

## S3 — Li⁺

- **Decision:** Li⁺–X pairs use QM-fitted pair overrides (ADR 0015), and the Li⁺–Drude damping term stays (M4-0: without
  it the model collapses). The `cbs-cv` Li⁺ binding curves of AI-1c are the test.
- **Why:** the steep r⁻¹² at the Li⁺–carbonyl contact is the second objection of the design against LJ. Per-pair σ, ε is
  the most LJ can do against it without a new form.
- **What would change it:** a failed Li⁺–O contact fit. A Li⁺-only exponential repulsion is then the author's question
  (a new pair form in the spec).

## S4 — the cost rule carries over; the QM level is not chosen here

- The complete model (LJ + Drude + Li⁺ damping) is timed again with `s0_cost.py` before S3 and must stay at ≤ 4× LJ.
- The QM fitting level stays pending AI-1b (AI-1's level so far: SAPT2+(3)δMP2/aTZ, passing gate 2 against `cbs-cv`;
  session `unitcellmd-e5`). S0 does not change the QM side.
- The spec extension shrinks to Drude sites and the Li⁺–Drude damping term (design §7), still proposed after S2.

## N1 — NaCl (A1.7 target 2) cancelled

- No NaCl job was queued or running; the last queue entry (`j20261207-131606-cba7`) was already cancelled.
- The stopped run `nacl_m3_w4000/T25C` was set from `stopped` to `failed` in its local `status.json`, with the
  cancellation as the reason. **Why `failed`:** the study driver continues `stopped` runs and would start an unknown
  state such as `cancelled` afresh, deleting its output; it skips `failed`. A `cancelled` state in `tools/study` is a
  possible later change, not made today while study jobs are running from the root tree.
- The data (1.1 GB) stay on disk. The study README says "cancelled"; a later target 2 is a new study (ADR 0020 protocol,
  current engine) after the 280.6 K question.

## R1 — SC-7: the refit runs through to its confirmation

- On 2026-12-08 step 1b was already running (`39e3` liquid on the GPU, `245d` gas), with the solve chained (`8cb2`).
- The three-seed confirmation was "not automated, the author's step". The author's order to run the refit is taken as
  that step: `chain_confirm.sh` is queued after the solve (`j20261208-092006-471d`). On a candidate it submits three
  liquids (GPU) and three gas runs (CPU) and the analysis. Without one it submits nothing.
- The rule (README "Confirmation") is the design's §4 item 4, applied to the means over three liquid seeds; it was
  written before the solve had a result.
- **What would change it:** a solve outside the map (then nothing runs; the next map point is a decision), or the author
  cancelling `471d`.

## G1 — Gates B1a and B2a closed

- Both were approved on 2026-11-28 ("sind getestet und passt"). Their reports now carry the decision (gate-b1a.md §6,
  gate-b2a.md §7), and STATUS no longer lists them as waiting.
- All open items of gate-b1a §4 were done earlier (validator 0.1.1, Landesfeind SI, Gate E1).
- gate-b2a §6 Q3 (spec v0.1.4 for the graceful-stop exit codes, the restarts record and the extended-XYZ trajectory)
  is a spec change and stays with the author, now as task `SPEC-B2a`. Q4 (live frames) is deferred to after E2.7 and
  E3.7 in the same task.
