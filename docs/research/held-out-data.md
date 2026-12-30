# Which experimental data are still a blind test?

Decided by the author on 2026-12-30 ([ADR 0027](../decisions/0027-ab-initio-first.md), amendment of that day). **Blind:** never compared with a
run. **Seen:** compared with a run; it can show an improvement, but it no longer proves a prediction. **Used:** went into a model input
or a choice. A row only ever moves down that list. Whoever makes the first comparison changes the row in the same pull request.

| data | state | since, why |
|---|---|---|
| Gruber electrolyte, 1 M, −20 to 45 °C: ρ, η, σ | **seen** | M1 runs of November and December 2026 |
| Gruber electrolyte, all other concentrations: η, σ, and ρ away from 25 °C | **blind** | opened once, with the final model |
| Gruber electrolyte, ρ(c) at 25 °C | **used** | fixes the salt count of every box (gruber-campaign.md §4) |
| Neat EMC, DMC, EC: ρ, ΔH_vap; EMC: η | **seen** | the diagnosis of M1 (#105) |
| EC:EMC 3:7 (Lehnert 2025 and its references): κ, t₊, D±, thermodynamic factor | **seen** | V-1, V-2, `ucmd-inverse` |

- **Caveat for the blind row:** Gruber's published Walden-type relation is fitted to all their concentrations, and M1's 1 M points were
  compared with it. So the blind data have entered indirectly, through that relation.
- The blind row rests on a search of the studies on 2026-12-29 that found no comparison.
