# 2026-12-31 Li⁺(EC)₄ again, from twisted rings (T6 stage 1b, POL-R1 check L7)

**Status: planned and queued.** Written by Claude, for the author to check. Asked for at the end of
[T6, stage 1b](../../docs/research/trials/T6-li-carbonyl-correction.md). The readings below were committed before the first run started.

**Question.** The stored Li⁺(EC)₄ cluster has four flat EC rings (torsion O–C–C–O 0.6°). In the clusters with 1 to 3 EC the rings are twisted
(14–18°). Is the flat cluster an artefact of its start, and what are E_bind and ΔE₄ with twisted rings?

**Why it is probably an artefact (found 2026-12-31).** The stored cluster has S₄ symmetry: its four symmetry operations map every atom within
0.02 Å (`li_ec4.py`, `symmetry`). No symmetry was imposed. But on a symmetric structure every force that would break the symmetry is zero, so
an optimizer cannot leave it, even at a saddle point.

## Start

`li_ec4.py start` builds `li_ec4_twisted.xyz` from two structures in `tools/qm/results/t6_clusters_wb97m-v_sp.json`:

1. **The shell** is the flat cluster: positions and directions of the four EC, Li–O 1.939 Å.
2. **The rings** are EC's own twisted gas-phase minimum at the same level (ωB97X-D/def2-SVP, torsion 20.9°). It is the free EC with the lowest
   energy in that file.
3. Each flat ring is replaced by the twisted EC. The planar O=C(O)O groups are laid on each other (least squares), and the carbonyl O stays where it was.
   The other sense of the twist is the mirror image.

**Which senses: + − − −.** Each ring can twist two ways, so there are 16 combinations, 6 of them different by symmetry. One is used, chosen by
symmetry and not by energy:

- The flat cluster has a small rest twist, + − − +, which S₄ leaves unchanged. Starting from that pattern would keep the symmetry, and the
  optimizer could be trapped again.
- So **one ring of the pattern is inverted**. This is the smallest change that removes every symmetry operation. Which ring is inverted does
  not matter: the four choices are the same structure within 0.004 Å (tested).
- No other combination is run. How much the energy depends on the senses is not known. The result is *a* structure, not the search for the lowest one.

## Protocol

The same as for the other four clusters (T6, amendments 3 to 5). Same script `tools/qm/cluster_dft.py`, same as the file of the single-point job
`a1fd` (checksum in `cluster_dft.sha256`), image `ucmd-psi4:1.9.1`.

| job | level | settings | time |
|---|---|---|---|
| `run.sh opt` | ωB97X-D/def2-SVP | `--opt-coordinates both --geometry-only`, the free EC too | about 1 to 4 h (estimate) |
| `run.sh sp`, after `opt` | ωB97M-V/def2-TZVPD | with counterpoise, as n = 0 and 4 had | about 3.5 h (the flat cluster's time) |

- **The time of `opt` is uncertain.** One step takes 2.6 min on 16 threads (log of the flat cluster). The flat cluster needed 20 steps; the others needed 77 to 171.
- **Differences from the first runs:** 12 threads instead of 16 for the geometry, and at most 12 GB of memory instead of 20. Neither changes the method.
- `tools/qm/run_psi4.sh` got one new option, `UCMD_PSI4_MOUNTS`, so that the output can lie in `~/ucmd-runs/2026-12-31_li-ec4`.

## Reading (fixed 2026-12-31, before the first run)

**The geometry counts if all three hold.** `run.sh opt` checks 2 and 3 at its end. If one fails, the job fails, and the single point does not start.

1. The optimization converges by Psi4's criteria, as for the other clusters.
2. All four rings are twisted: |torsion| above 7.1°. That is halfway between the flat cluster (0.64°) and the least twisted ring of n = 1–3 (13.6°).
3. Its ωB97X-D/def2-SVP energy is below the flat cluster's (−1375.66476819 hartree, last step of 2026-11-25).

| outcome | what follows |
|---|---|
| all three hold | The flat cluster is not the lowest structure. The new one replaces it as n = 4 of T6 and L7; the old numbers stay on record. ΔE₄ and the counterpoise check of amendment 5 are computed again with T6's own functions. |
| a ring goes flat again | The flat ring is then not just an artefact of the start. Nothing is replaced; the author decides. |
| twisted, but not lower | Two structures, neither shown to be the right one. Both are reported, nothing is replaced; the author decides. |
| not converged | No result. The old n = 4 stays, with its warning. |

**Is it a minimum?** Items 1 to 3 do not prove that. They show a converged structure without symmetry, so none of the symmetry traps above, and
lower than the old one. The text will say "probably a minimum" and no more. **Only frequencies decide it:** all real means a minimum.

- **Cost of the frequencies, not submitted:** Psi4 1.9.1 has no analytic second derivatives for ωB97X-D (checked), so it needs
  2 × (3·41 − 6) = 234 gradients. At 2.6 min each that is **about 10 h on 16 threads**, somewhat more on 12.

**Expected, not a criterion:** the twisted free EC lies 0.41 kcal/mol below the flat one. If each of the four rings gained that much,
ΔE₄ would go from −1.53 to about −3.2 kcal/mol. Li⁺ favours flatter rings, so a smaller gain is more likely.

**What this can change:** the n = 4 row of T6 and the report-only check L7. No band, no fit and no parameter depends on it.

## Running

From the UnitcellMD root. `CHECKOUT` is the worktree of this branch:

    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as claude-confirm --title "Li+(EC)4 geometry …" \
        -- bash CHECKOUT/studies/2026-12-31_li-ec4-twisted/run.sh opt
    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as claude-confirm --after JOB --title "Li+(EC)4 single point …" \
        -- bash CHECKOUT/studies/2026-12-31_li-ec4-twisted/run.sh sp

When both are done:

    D=~/ucmd-runs/2026-12-31_li-ec4
    tools/oracle/.venv/bin/python CHECKOUT/studies/2026-12-31_li-ec4-twisted/li_ec4.py evaluate $D/cluster_wb97x-d.json $D/cluster_wb97m-v_sp.json

It prints the flat and the twisted n = 4 side by side and writes `result.json` next to the script. It also checks that E(Li⁺) is the same as in the
old single points, which shows that functional, basis and grid are the same. On the stored flat cluster it gives T6's numbers (ΔE₄ −1.53).

Tests: `ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-31_li-ec4-twisted`.
