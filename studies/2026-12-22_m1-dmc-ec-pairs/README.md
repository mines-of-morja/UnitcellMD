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

**Seed: 20261222** — a proposal pending the author's confirmation (TODO.md says the seed is open). It follows D3's rule:
the study's date as the seed (D3: 2026-12-21 → 20261221). DMC and EC each get their own stream,
`numpy.random.default_rng([20261222, k])` with k = 0 for DMC and 1 for EC, so either set can be repeated alone. The same
number is also set A's seed (PLAN.md §7, LRZ-13); the streams draw different things from different data, so this
coincidence does not couple them.

**Outputs** (under the run folder `~/ucmd-runs/2026-12-22_m1-dmc-ec-pairs/`, and copied to `out/` here, which git ignores):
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

**QM, after D3 is read (F4): prepared, not submitted.** One pair per queue job, through `qm --limit 1`, which computes at most
one pair not yet in `--out` (the same option as D3's `pairs_qm.py qm --limit`). This study's `qm` builds the geometry from the
stored xyz text and records its hash. The pairs are copied into `out/` of this study first, because `qm` reads them inside
the Psi4 image, where the checkout is mounted at `/work`.

## 7. Results

*(filled in after `pick` and `ff`)*
