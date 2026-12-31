# 2026-12-22 R1: held-out off-axis Li⁺ points (L5) and the B0 checks on the carbonate minima

**Status: done (2026-12-23); results in §4.** §1–3 were written before the first run. Two pieces of the POL-R1 QM work that the job list of
[POL-R1-qm-inputs.md](../../docs/design/POL-R1-qm-inputs.md) §5 names but that were never queued
([tools/qm/README.md](../../tools/qm/README.md), "Not queued yet"). Task POL-D6. Both use existing scripts unchanged and
choose nothing new: levels, geometries and bands are those of the design, decided 2026-12-19
([polarizability.md](../../docs/design/polarizability.md) §4, "R1 choices of #76": Q6, the proposed bands, confirmed).

## 1. What and why

1. **L5, job R1-Li3: held-out off-axis points.** Li⁺ turned 30° about the carbonyl O at the MP2/aug-cc-pVTZ minimum
   distance r₀: in the carbonate plane on both sides and out of it (`pol_r1_common.scan_geometry`, `OFFAXIS_DEG`).
   Three points per carbonate at `mp2cbs-cv`; the δCCSD(T) part is taken from the radial curve on the host, as the
   design says. These points are held out of the Li⁺ pair-override fit, so they have to exist before the fit is
   judged (band L5: within 2 b_i). **Species:** EC, DMC, EMC and VC, the carbonates of the target electrolyte that have a
   radial curve. PC is in the design but not in the target and has no curve (tools/qm/README.md, POL-R1 section);
   it is left out here too.
2. **The B0 checks on EC, DMC and EMC.** R1 misses two reproduction bands (q′ of EC and DMC, the lumped carbonyl
   α). The rule decided for a miss is "diagnose, α-P cross-check, then the author chooses R1's or R0's value per
   quantity" (polarizability.md §4, note on Q6). The first diagnostic of design §6 is "`b3lyp` against `b3lyp5`";
   `pol_r1_monomer.py minima --checks` computes it, together with the finite-field step check (α at F = 0.002 a.u.)
   and the B3LYP5 finite-field α against CPKS. Until now only VC ran with `--checks` (README choice 7). Here the job
   starts from a copy of the committed `r1_minima_<SP>.json`, so the geometries, descriptors and ESP stay exactly as
   committed and only the `checks` block is added (the run checks that the geometries are unchanged).

Not here: the α-P probes (R1-M3). `pol_r1_monomer.py` has no `probes` step yet, and the design leaves the probe
positions open beyond "about three per heavy atom outside the vdW surface". The other diagnostics of §6 (geometry
without D3, the MK point density) have no option in the script except `--no-d3`, which is marked for smoke tests only.

## 2. Running

From the UnitcellMD checkout that holds this folder; one queue command job per line, CPU, 12 threads (the scripts'
default). `tools/qm/run_psi4_capped.sh` gives Psi4 at most 12 GB and never more than the memory free at the start
minus 3 GB; below 4 GB it waits up to 12 h, then exits 1 without starting.

    bash studies/2026-12-22_r1-l5-and-checks/run.sh checks EC      # and DMC, EMC
    bash studies/2026-12-22_r1-l5-and-checks/run.sh offaxis EC     # and DMC, EMC, VC

Outputs: `out/r1_checks_<SP>.json`, `out/r1_li_offaxis_<SP>.json`, Psi4 logs in `out/psi4/` (not committed). Each job
resumes from its JSON. Exit 0 only if the file holds all three checks (geometries unchanged) or all three points
with a finite `mp2cbs-cv`. No time limit, no "submit again" exit code.

**Expected cost** (12 threads, from the measured jobs of tools/qm/README.md): checks about 15 min (VC took 16 min),
20–40 min for EMC; off-axis 3 × `mp2cbs-cv` per species, about 15 min (EC, VC), 15–20 min (DMC), 25–35 min (EMC) at
16 threads, more if Psi4's memory limit puts the DF integrals on disk. In all about 2–3 CPU hours.

## 3. Reading (fixed now)

- **L5:** E_int of the force field (after the override fit) against these points, band within 2 b_i (design §3.5).
  The fit itself is host work after this job; nothing here fits.
- **Checks:** reported as the diagnosis of the two misses: the RESP charges from the `b3lyp` ESP against those from
  `b3lyp5` and against SI Table 7; α at F = 0.002 against 0.001 (relative change); finite field against CPKS.
  They decide nothing by themselves: the author chooses per quantity (polarizability.md §4).

## 4. Results (2026-12-31; written by Claude, for the author to check)

All seven jobs ended with exit 0 on 2026-12-23. The three checks kept the committed geometries; every off-axis file holds its
three points.

**Files:**
- `tools/qm/results/r1_li_offaxis_{EC,DMC,EMC,VC}.json`: the L5 points, copied unchanged.
- `result/r1_checks.json`: the checks, reduced by `resp_check.py` to the values used below.
- The raw check files (0.27, 0.45 and 1.2 MB; mostly the ESP grids) are not in git. They are on the workstation, in the `out/`
  folder of this study in the worktree the jobs ran in (branch `claude/holiday-cpu-jobs`). Their SHA-256 sums are in the
  reduced file.

### 4.1 Checks: the QM details are not the cause of the misses

| | EC | DMC | EMC (cc-g) |
|---|---|---|---|
| ESP, `b3lyp` against `b3lyp5` (MK points, relative RMS) | 0.051 % | 0.093 % | 0.101 % |
| RESP charges, `b3lyp` against `b3lyp5`: max / RMS (e) | 0.0007 / 0.0004 | 0.0006 / 0.0003 | 0.0009 / 0.0004 |
| `b3lyp5` charges against SI Table 7: max / RMS (e) | 0.116 / 0.073 | 0.103 / 0.044 | 0.239 / 0.103 |
| `b3lyp` charges against SI Table 7: max / RMS (e) | 0.116 / 0.073 | 0.103 / 0.044 | 0.240 / 0.103 |
| band (R1 design §6) | 0.05 / 0.03 | 0.05 / 0.03 | 0.05 / 0.03 |
| molecular α at F = 0.002 against 0.001 a.u. | +0.0053 % | +0.0058 % | +0.0068 % |
| molecular α, finite field against CPKS (B3LYP5) | +0.0024 % | +0.0026 % | +0.0032 % |

- **The RESP comparison of §3 had not been done by the jobs; it is done now.** It needed no QM: `resp_check.py` fits the stored ESPs
  with R1's own fitter (two stages, MK radii). It reproduces the recorded misses of EC and DMC.
- **Charges (q′):** the choice of the B3LYP variant moves them by less than 0.001 e. The misses against Table 7 are 100 times
  larger and stay as they are. So the variant is ruled out as their cause.
- **α:** field step and method change the molecular α by less than 0.01 %, far inside the 0.5 % of the design. So the numerics of
  α are ruled out. **What this does not test:** the recorded miss is in the split of α over the atoms (carbonyl C and O), not in
  the molecular α, which passes its band. The test for the split is α-P, which has not been run.
- **EMC misses the q′ band as well.** The note on Q6 in polarizability.md §4 names EC and DMC only. The check ran on the lowest
  minimum, cc-g. R1's own EMC charges, the joint fit over cc-g and cc-t, miss by 0.149 / 0.064 e (`b3lyp5`). The joint fit with
  `b3lyp` would need the ESP of cc-t, which was not computed. The labels of Table 7 follow SI Fig. 1
  (`docs/research/opls-pol/second-reading.md` §3).
- **Still open from design §6:** the geometry without D3, the density of the MK points, and α-P. Then the author chooses R1's or
  R0's value per quantity. Nothing here decides that.

### 4.2 L5: the 12 off-axis points

E_int in kcal/mol, counterpoise-corrected, solvent rigid, Li⁺ at r₀ and turned by 30° about the carbonyl O. "Target" is
`mp2cbs-cv` plus δCCSD(T) of the radial curve at r₀, as design §3.5 defines it.

| | r₀ / Å | on the axis, `mp2cbs-cv` | δCCSD(T) at r₀ | orientation | `mp2cbs-cv` | target | band 2 b |
|---|---|---|---|---|---|---|---|
| EC | 1.7615 | −52.17 | −0.47 | in plane + | −51.68 | −52.15 | 2.09 |
| | | | | in plane − | −51.68 | −52.15 | 2.09 |
| | | | | out of plane | −50.76 | −51.23 | 2.05 |
| DMC | 1.7584 | −45.02 | −0.50 | in plane + | −43.65 | −44.15 | 1.77 |
| | | | | in plane − | −43.65 | −44.15 | 1.77 |
| | | | | out of plane | −43.55 | −44.05 | 1.76 |
| EMC | 1.7544 | −45.83 | −0.52 | in plane + | −44.45 | −44.97 | 1.80 |
| | | | | in plane − | −44.53 | −45.05 | 1.80 |
| | | | | out of plane | −44.50 | −45.01 | 1.80 |
| VC | 1.7705 | −47.65 | −0.44 | in plane + | −47.01 | −47.45 | 1.90 |
| | | | | in plane − | −47.01 | −47.45 | 1.90 |
| | | | | out of plane | −46.25 | −46.69 | 1.87 |

- **These points are held out.** They may judge the Li⁺ pair fit, but not enter it. `tools/abinitio/fit_li_pairs.py` reads only the
  `r1_li_scan_<SP>.json` curves its command names. No fit is judged here.
- The δ is taken from the axis. How far it changes with the angle was not computed.
- Turning costs 0.5–1.5 kcal/mol, which is less than the band 2 b at every point. So a model without any angular dependence would
  still pass L5 if it is right on the axis: L5 is a weak test of the angle.

**Commands:**

```sh
tools/oracle/.venv/bin/python studies/2026-12-22_r1-l5-and-checks/resp_check.py \
    studies/2026-12-22_r1-l5-and-checks/out --out studies/2026-12-22_r1-l5-and-checks/result/r1_checks.json
tools/oracle/.venv/bin/python -m pytest studies/2026-12-22_r1-l5-and-checks   # 9 tests, committed data only
```
