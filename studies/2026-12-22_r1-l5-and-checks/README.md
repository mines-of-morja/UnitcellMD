# 2026-12-22 R1: held-out off-axis Li⁺ points (L5) and the B0 checks on the carbonate minima

**Status: planned; written before the first run.** Two pieces of the POL-R1 QM work that the job list of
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
