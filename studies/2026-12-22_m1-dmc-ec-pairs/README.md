# 2026-12-22 — Set B, home part: M1's DMC–DMC and EC–EC contact pairs (LRZ-21)

Item LRZ-21 of the LRZ campaign (`docs/lrz/TODO.md`, section E; `docs/lrz/PLAN.md` §8, "set B"). This README, `pairs_setb.py`
and its tests were written before any energy of these pairs was computed.

**No quantum chemistry is computed here.** Decision F4 (issue #111, `docs/design/forcefield-iteration.md` §7) allows the
DMC–DMC and EC–EC pairs only once D3 (`../2026-12-21_m1-emc-pairs-qm`) is read. This study picks the pairs, writes their
geometries and computes M1's energies, which need no QM. The QM commands are prepared (§6) and not submitted.

## 1. Question

Why does M1 overbind the linear carbonates (ΔH_vap of DMC and EMC about 31–32 % too high) while EC, built from the same
LJ types, misses by only about +1.7 % (ADR 0014)? H3 of PLAN.md §8: do M1's pair energies explain it, and if so, in the
Coulomb part or in the LJ part? EC is the control. Because EC's small error could be two errors that cancel, the parts
are compared, not only the totals: M1 Coulomb against SAPT elst + ind, M1 LJ against SAPT exch + disp.

The 12 DMC pairs also test the fit of set A (LRZ-25) on geometries that occur in a real liquid.

## 2. Inputs (local runs, not in git)

| solvent | run | T | frames used |
|---|---|---|---|
| DMC | `studies/2026-11-17_solvent-densities-tail-on/runs/dmc_pure/T25C` (500 DMC, NPT, 0.5 ns) | 25 °C | 250–500 ps, every 10 ps: 26 frames |
| EC | `studies/2026-11-20_ec-opls-test/runs/ec_ligpargen_1000/T39C` (1000 EC, NPT, 2 ns) | 39 °C | 500–2000 ps, every 2 ps: 751 frames |

- **Frame windows:** each study's own averaging window (DMC: the second half of the run, as in its INDEX.md; EC: 0.5–2 ns,
  as in its README). The frames before them are equilibration.
- **Molecules are whole** in both trajectories (checked: largest distance from a molecule's first atom 0.35 nm for DMC,
  0.33 nm for EC). `pick` checks this against half the box for every pair.
- **Parameters of the runs:** DMC is `library:opls-aa-carbonates/DMC@1` (LigParGen, 1.14·CM1A-LBCC), which is M1's DMC.
  EC is the LigParGen EC (`library:opls-aa-carbonates/EC`), that is M0's EC, not M1's. PLAN.md §8 takes this run on purpose:
  its EC has the same LJ types as DMC.

## 3. Pairs (`pick`, numpy and h5py)

D3's rule, unchanged:
- 12 pairs per solvent, one each from 12 distinct frames of the window, chosen at random.
- In each frame: a random molecule, and a random partner whose closest heavy atom lies within 0.40 nm of it (minimum image).
  The partner is shifted next to the molecule. The 0.40 nm cut is D3's sampling choice (the first shell), not a parameter.
- The monomers are rigid, in the shape they have in the liquid.
- **Never chosen by energy:** `pick` reads no energy; the energies are computed afterwards, for the pairs as picked.

**Seed: 20261222**, confirmed by the author on 2026-12-22. It follows D3's rule:
the study's date as the seed (D3: 2026-12-21 → 20261221). DMC and EC each get their own stream,
`numpy.random.default_rng([20261222, k])` with k = 0 for DMC and 1 for EC, so either set can be repeated alone. The same
number is also set A's seed (PLAN.md §7, LRZ-13); the streams draw different things from different data, so this
coincidence does not couple them.

**Outputs** (in the study's run folder outside git, and the pairs copied to `out/` here, which git ignores):
- `pairs_dmc.json`, `pairs_ec.json`: per pair the point name (`dmc-01` … `dmc-12`, `ec-01` … `ec-12`), D3's fields (id,
  frame, molecules, closest heavy-atom and centre-of-mass distances, elements, coordinates in nm), the box, and the
  geometry text with its SHA-256.
- `xyz/<solvent>/<point>.xyz` and `xyz/<solvent>/points.txt`: the geometries in the set format of the cluster scripts
  (two fragments separated by `--`, each starting with charge and multiplicity, Å). The text is byte for byte the geometry
  that D3's `qm` builds from the same coordinates, so LRZ-22 (cluster) and LRZ-23 (home) can check the same hash.
  The sets `prod-b-dmc` and `prod-b-ec` themselves (`set.conf` with `WALL` from LRZ-16) are not written here.

**Size:** both dimers have 24 heavy atoms. DMC–DMC has 24 atoms (12 H), EC–EC 20 atoms (8 H).
- Basis functions (spherical): aug-cc-pVTZ 828 (DMC–DMC) and 736 (EC–EC), the `NBF` of PLAN.md; aug-cc-pVDZ, D3's level,
  384 and 348. `pairs_setb.py` counts them from the elements; the test checks 828 and 736.

## 4. M1 energies (`ff`, oracle venv)

As D3: the isolated dimer minus both molecules alone; no box, no cutoff; OpenMM Reference platform through
`tools/oracle/oracle.py`.
- **Coulomb:** all intermolecular charge pairs. **LJ:** intermolecular LJ (`lj` + `lj14`; the 1-4 pairs are intramolecular,
  so they cancel, as in D3). **Bonded check:** bonds, angles, dihedrals and impropers must cancel (≈ 0).
- **Parameters, DMC:** the run's own package (M1's DMC = M0's DMC).
- **Parameters, EC: M1's EC, Caleman 2012 OPLS-AA** (ADR 0014), from
  `studies/2026-11-20_ec-opls-test/systems/ec_oplsaa_1000/minimized.ucsys`. Its molecule type and atom types are identical
  to the EC of M1's electrolyte package (`studies/2026-12-03_gruber-ecdmcemc-vc-25C/systems/gruber_vc_s1`), checked by the
  hash `model_sha256` that `ff` writes (§7).
  - The geometries come from the LigParGen run, whose atom order differs from Caleman's. `ff` maps the atoms by element and
    bond graph. EC's graph has symmetries, so several maps are valid; `ff` uses the first and reports, per pair, the spread
    of the energy over all valid maps (`map_spread_kjmol`), which is zero if the parameters respect the symmetry.
- **Also, EC with M0's EC (LigParGen)**, for the record: `ff_ec_m0.json`. This is the model the EC liquid was run with.
  The readings use M1's EC.

**Outputs:** `ff_dmc.json`, `ff_ec.json` (M1), `ff_ec_m0.json` (M0 EC); per pair Coulomb, LJ, total, bonded check, map spread.

## 5. Readings (fixed now; taken only after the QM exists)

For each solvent, D3's rule (D3 README §4), with SAPT2+/aug-cc-pVDZ at home (LRZ-23) and with the cluster level of set B
(LRZ-22, PLAN.md §5):
- ρ = Σ E_M1 / Σ E_SAPT over the 12 pairs; SE from the per-pair differences, relative to the mean SAPT energy.
- **Overbinds** if ρ − 1 > max(2 SE, 0.10); **underbinds** if 1 − ρ > max(2 SE, 0.10); otherwise **agrees within the band**.
- Parts, reported without a band: M1 Coulomb against elst + ind, M1 LJ against exch + disp (means and sum ratios).

| DMC | EC (control) | meaning for H3 (PLAN.md §8, unchanged) |
|---|---|---|
| overbinds, mainly in the LJ part | agrees | the linear carbonates' LJ terms are the first suspect |
| overbinds, mainly in the Coulomb part | agrees | the charges of the linear carbonates are the first suspect |
| overbinds | overbinds | pair energies do not explain why only the linear carbonates are wrong |
| agrees | either | pair energies do not explain the excess cohesion; look at many-body effects and structure |

A fixed-charge model should overbind gas-phase pairs somewhat in its Coulomb part, because its charges include the liquid's
average polarization (D3 §4). So a Coulomb excess alone proves nothing; only the difference between DMC and EC does.

`report` is D3's `report`, imported unchanged.

## 6. Running

    ucmd-analysis/.venv/bin/python studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py pick --root ROOT --out OUT
    tools/oracle/.venv/bin/python studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py ff --root ROOT --out OUT
    ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-22_m1-dmc-ec-pairs

`ROOT` is the checkout that holds the runs; `OUT` the run folder. Both steps take seconds to minutes.

**QM (F4): queued on 2026-12-22, 48 jobs, each starting only after D3's last pair.** One pair per queue job, through `qm --limit 1`, which computes at most
one pair not yet in `--out` (the same option as D3's `pairs_qm.py qm --limit`). This study's `qm` builds the geometry from the
stored xyz text and records its hash. The pairs are copied into `out/` of this study first, because `qm` reads them inside
the Psi4 image, where the checkout is mounted at `/work`.

**The queue commands** (from the main checkout, where queue commands run; this worktree is
`../UnitcellMD-wtsetb`). Per solvent and level, the same line 12 times, each job one pair:

    python3 tools/queue/ucmd_queue.py submit command --needs cpu --as SESSION --title "set B SAPT0 dmc" -- \
        bash ../UnitcellMD-wtsetb/tools/qm/run_psi4.sh studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py qm \
        --pairs studies/2026-12-22_m1-dmc-ec-pairs/out/pairs_dmc.json --level sapt0 --threads 12 --memory "12 GB" \
        --out studies/2026-12-22_m1-dmc-ec-pairs/out/qm_sapt0_dmc.json --limit 1

and the same with `pairs_ec.json` / `qm_sapt0_ec.json`, and with `--level sapt2+ --memory "16 GB"` /
`qm_sapt2+_{dmc,ec}.json` (D3's settings). Jobs of one output file must not run at the same time (they would take the
same pair): chain them with `--after`, or rely on the single `cpu` worker.

**Reports (2026-12-22, #105).** `report` per output file, D3's `report` as on main: the reading appears only for
SAPT2+/aug-cc-pVDZ on all 12 pairs. Queued as `cpu` jobs of seconds, each after its file's 12 QM jobs and after D3's
report `j20261222-111518-a1e7` (so D3 is read first); outputs in the run folder:

| job | `--ff` | `--qm` | output |
|---|---|---|---|
| `j20261222-111534-3778` | `ff_dmc.json` | `qm_sapt2+_dmc.json` | `result_sapt2+_dmc.json` (§5 reading, DMC) |
| `j20261222-111534-99ca` | `ff_ec.json` (M1's EC) | `qm_sapt2+_ec.json` | `result_sapt2+_ec.json` (§5 reading, EC) |
| `j20261222-111534-cfcc` | `ff_ec_m0.json` (M0's EC) | `qm_sapt2+_ec.json` | `result_sapt2+_ec_m0.json` (record, §4) |
| `j20261222-111534-d085` | `ff_dmc.json` | `qm_sapt0_dmc.json` | `result_sapt0_dmc.json` (record, no reading) |
| `j20261222-111534-b78f` | `ff_ec.json` | `qm_sapt0_ec.json` | `result_sapt0_ec.json` (record, no reading) |

**§5's table** (`table`, added after those jobs were queued, so it runs once this code is on the checkout the queue runs
from):

    python3 studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py table --dmc OUT/result_sapt2+_dmc.json \
        --ec OUT/result_sapt2+_ec.json --out OUT/h3.json

It writes the row of §5's table that the two readings fall into, with its meaning for H3, and per solvent and part the
sum ratio and M1 − SAPT per pair (mean, SE, share of the total difference). It reads no energy itself. It chooses no row
when a reading is missing, when the two readings are not a row of the table (DMC underbinds; DMC overbinds while EC
underbinds), and when DMC overbinds while EC agrees: §5 splits that case into "mainly in the LJ part" and "mainly in
the Coulomb part" without saying how "mainly" is decided, and D3 §4 reports the parts without a band. There it gives
both candidate rows and the numbers, and the author chooses.

## 7. Results (2026-12-22)

**Pairs** (`pick`, 0.5 s; a second run gave byte-identical files):
- DMC: frames 250–440 ps; closest heavy atoms 0.31–0.39 nm; centres of mass 0.41–0.68 nm.
- EC: frames 680–1996 ps; closest heavy atoms 0.29–0.39 nm; centres of mass 0.44–0.72 nm.
- Every pair: 24 atoms (DMC–DMC) or 20 atoms (EC–EC); `NBF` 828 / 736 at aug-cc-pVTZ, 384 / 348 at aug-cc-pVDZ.

**Model identity:** `model_sha256` of the DMC and the Caleman EC used here equals that of DMC and EC in M1's electrolyte
package (`2026-12-03_gruber-ecdmcemc-vc-25C/systems/gruber_vc_s1`): `676d13e7…` and `d5cf3096…`.

**M1 pair energies** (`ff`, 22 s), mean over the 12 pairs ± SE over the pairs, kJ/mol. No SAPT exists yet, so nothing is
read from these numbers.

| set | parameters | total | Coulomb | LJ |
|---|---|---|---|---|
| DMC–DMC | M1 (= M0) DMC, LigParGen | −9.82 ± 1.48 | −4.55 ± 1.46 | −5.27 ± 0.55 |
| EC–EC | **M1: Caleman 2012 EC** | −6.86 ± 2.01 | −3.08 ± 2.47 | −3.77 ± 0.95 |
| EC–EC | M0: LigParGen EC (the run's), for the record | −7.59 ± 2.51 | −4.58 ± 2.91 | −3.01 ± 1.23 |

- Range of the totals: DMC −20.1 to −3.4; EC (M1) −17.6 to +8.3. One EC pair (`ec-07`) is repulsive in M1 (Coulomb +13.0);
  it stays, because pairs are never chosen by energy.
- **Checks:** the bonded terms cancel (largest residual 4·10⁻¹⁴ kJ/mol). Spread over the valid atom maps: Caleman EC
  7·10⁻¹⁴ kJ/mol (its parameters are symmetric); LigParGen DMC and EC up to 3·10⁻⁴ kJ/mol, because LigParGen's charges of
  equivalent atoms differ in the sixth decimal. The values use the identity map for the run's own packages.
- Per-pair values: `ff_dmc.json`, `ff_ec.json`, `ff_ec_m0.json` in the run folder.

**Next (as of 2026-12-22):** the QM of §6, then `report` and `table`. Done 2026-12-23: §8.

## 8. Result, 2026-12-23: DMC and EC both agree within the band (§5, last row)

All 24 pairs at SAPT2+/aug-cc-pVDZ (queue, 12 threads; Psi4 1.9.1 in the approved image; every QM row's `xyz_sha256`
equals the hash `pick` stored). `result.json` here bundles the two `report` results, the `table` result (`h3_table`), the
records of §4 and the QM provenance. Mean over the 12 pairs, kJ/mol; ± is the SE from the per-pair differences.

| | M1 total | SAPT2+ total | M1 − SAPT2+ | ρ | SE of ρ | band | reading | M1 the stronger in |
|---|---|---|---|---|---|---|---|---|
| DMC–DMC | −9.82 | −8.27 | −1.55 ± 0.82 | 1.188 | 0.099 | 0.197 | **agrees within the band** | 8 of 12 |
| EC–EC (M1: Caleman EC) | −6.86 | −8.54 | +1.68 ± 1.03 | 0.803 | 0.120 | 0.241 | **agrees within the band** | 3 of 12 |
| *for comparison, D3: EMC–EMC* | −10.51 | −9.11 | −1.40 ± 0.47 | 1.154 | 0.052 | 0.103 | overbinds | 10 of 12 |

Parts (reported without a band, §5):

| | M1 Coulomb | SAPT elst + ind | M1 − SAPT | sum ratio | M1 LJ | SAPT exch + disp | M1 − SAPT |
|---|---|---|---|---|---|---|---|
| DMC | −4.55 | −7.07 (elst −5.46, ind −1.61) | +2.52 ± 0.75 | 0.64 | −5.27 | −1.20 (exch +7.46, disp −8.66) | −4.07 ± 0.68 |
| EC | −3.08 | −10.71 (elst −7.56, ind −3.15) | +7.63 ± 1.84 | 0.29 | −3.77 | +2.18 (exch +11.72, disp −9.54) | −5.95 ± 1.17 |
| *EMC (D3)* | −2.84 | −8.34 | +5.50 ± 0.94 | 0.34 | −7.67 | −0.77 | −6.90 ± 1.05 |

- **Reading (§5):** DMC ρ − 1 = 0.188 < max(2 SE, 0.10) = 0.197, and EC 1 − ρ = 0.197 < 0.241. Both agree within the band.
  `table` puts this in §5's last row: **"pair energies do not explain the excess cohesion; look at many-body effects and
  structure."**
- **What the reading does not say.** "Agrees within the band" is not "agrees". DMC's point estimate (ρ = 1.19) is larger
  than EMC's (1.15), but its pairs scatter twice as much (SE 0.099 against 0.052), so 12 pairs cannot tell an overbinding
  of 19 % from none at 2 SE. The QM level itself underbinds by up to about 8 % (D3 §4), so M1's own share would be about
  1.10–1.19 for DMC and 0.74–0.80 for EC.
- **Linear against cyclic, for the record.** No rule was fixed for this comparison, so it is not a reading: the two linear
  carbonates lie on the overbinding side (EMC 1.15 ± 0.05, DMC 1.19 ± 0.10), EC on the underbinding side (0.80 ± 0.12;
  ρ_DMC − ρ_EC = 0.38 ± 0.16). EC's deficit comes from its closest, most polar contacts: in `ec-03`, `ec-05` and `ec-12`
  (closest heavy atoms 0.29–0.33 nm) SAPT's elst + ind is −22 to −41 kJ/mol, M1's Coulomb −11 to −16.
- **The parts are generic.** All three carbonates show D3's pattern: the point charges give 29–64 % of elst + ind, and the
  LJ is 4–7 kJ/mol more attractive than exch + disp. EC, the control, shows it most strongly. So D3 §6's first case holds:
  the pattern of parts belongs to fixed-charge models at contact (charge penetration carried by the LJ) and does not name
  a faulty term. What differs is the balance: in DMC and EMC the LJ excess outweighs the missing polar attraction, in EC it
  does not.
- **Against the liquid:** ΔH_vap of DMC and EMC is 31–35 % too high, EC's about +1.7 % (ADR 0014). Even the point
  estimates of the pairs explain at most about half of the linear carbonates' excess, and M1 gets EC's liquid right while
  underbinding its pairs. Both point to cohesion beyond the pair sum, as the last row says.
- **Records (no reading):** EC with M0's LigParGen EC: ρ = 0.89 ± 0.11, Coulomb sum ratio 0.43. SAPT0/jun-cc-pVDZ:
  DMC ρ = 1.50, EC ρ = 0.97 (SAPT0 misses dispersion most, §4 of D3).
- **Cost:** SAPT2+/aDZ 2230–2430 s per DMC pair (7.7 h for 12), 1280–1490 s per EC pair (4.6 h); SAPT0 about 40 s per pair.
- **Code provenance:** QM with `pairs_setb.py` as in commit 705d4d8 (worktree of PR #131); `report` and `table` as on main
  after #139 (D3's `report` with the level check); `table` run 2026-12-23 at c626c53.

**What this changes.** H3's question (why only the linear carbonates are too cohesive) is not answered by the pair
energies at this precision. By §5 the next place to look is many-body effects and structure, which is what D5 (R1, a
polarizable model, on neat EMC and DMC; F3 of #111, decided) tests. The LJ is not named as the faulty term.

**Open for the author:**
1. **More pairs?** 12 more DMC pairs at SAPT2+/aDZ would cost about 8 h on the workstation CPU (EC about 5 h) and would
   roughly halve the variance of DMC's ρ. That would be a new set with its own seed and rule, fixed before its QM; it is not
   queued.
2. **Cluster set B (LRZ-22):** the same 24 pairs at the cluster level would remove the level's bias, not the scatter that
   decides the reading here. Whether it keeps its place in the LRZ plan is the author's call.
