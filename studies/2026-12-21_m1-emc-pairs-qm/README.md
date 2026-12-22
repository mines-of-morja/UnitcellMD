# 2026-12-21 — D3: M1's EMC–EMC pair energies against SAPT

Diagnostic D3 of [forcefield-diagnosis-2026-12-21.md](../../docs/research/forcefield-diagnosis-2026-12-21.md) (#105),
on the author's "rather make more first principle computations" (2026-12-21). This README and `pairs_qm.py` were
written before any QM energy of these pairs was read. A timing run on pair 1 had started, but its number was not looked
at before this file was committed.

## 1. Question

Does M1 bind EMC contact pairs more strongly than quantum chemistry does? And in which part: the Coulomb part, or the
LJ part?

D2 (`../2026-12-21_m1-emc-cohesion-terms`) found that M1's EMC cohesion is mostly LJ (about −37 kJ/mol per molecule)
and less Coulomb (about −15 kJ/mol). Even removing the 1.14 charge factor entirely would remove only about 3.4 of the
12.7 kJ/mol excess. So the LJ part is the main suspect. Nothing here is fitted (ADR 0027).

## 2. Pairs

`pick` takes 12 contact pairs, one each from 12 distinct D2 frames (V-1's EMC liquid at 298 K; seed 20261221).
- Each pair is a random molecule and a random partner whose closest heavy atom lies within 0.40 nm (minimum image).
- The 0.40 nm cut is a sampling choice: it takes partners from the first shell. It is not a parameter of anything.
- The monomers are taken as they are in the liquid: rigid, in M1's own conformations.

The 12 pairs:
- closest heavy atoms 0.30–0.39 nm;
- centres of mass 0.45–0.70 nm apart;
- M1 pair energies −2.0 to −18.9 kJ/mol.

The geometries are in `pairs.json`, under the run directory.

## 3. Energies

**M1** (`ff`, oracle venv): the isolated dimer minus both molecules alone. No box and no cutoff; Coulomb and LJ
separately. The bonded terms cancel (largest residual 2·10⁻¹⁴ kJ/mol).

**QM** (`qm`, Psi4 1.9.1 image):
- **Level:** SAPT2+/aug-cc-pVDZ with density fitting, through `tools/qm/ai1_ladder.sapt` (AI-1's settings), giving
  E_int and its components elst, exch, ind, disp.
- **Why this level:**
  - **Accuracy:** on AI-1's S66 systems it lies +0.9 to +8.1 % from our CCSD(T)/CBS. It underbinds every one of them,
    the dispersion-bound ethene–pentane included. It missed AI-1's gate 2 on one of them (S66-4: +0.57 kcal/mol, band
    0.5), so it is a diagnostic level here, not a fitting level.
  - **Against SAPT0/jun-cc-pVDZ:** SAPT0 is −5 to −10 % on the polar systems and +45 % on ethene–pentane, too rough
    for a question about the dispersion part. It also runs on the same pairs (as `qm_sapt0.json`), for the record only.
  - **Against the decided fitting level, SAPT2+(3)δMP2/aug-cc-pVTZ:** it does not fit this workstation for 30-atom
    pairs (HPC-0: EC–EC took about 48 core-h and 12.9 GB).

## 4. Comparison and readings (fixed now)

**Totals**
- ρ = Σ E_M1 / Σ E_SAPT2+ over the pairs.
- SE from the per-pair differences, relative to the mean QM energy.

| Reading | Condition |
|---|---|
| **M1 overbinds the pairs** | ρ − 1 > max(2 SE, 0.10) |
| **M1 underbinds the pairs** | 1 − ρ > max(2 SE, 0.10) |
| **Agrees within the band** | otherwise |

The 0.10 is SAPT2+/aDZ's largest S66 deviation (8 %), rounded up. Because SAPT2+/aDZ underbinds systematically, an
apparent overbinding of M1 of up to about 8 % may be the level's error rather than M1's.

**Parts:** M1 Coulomb against elst + ind, and M1 LJ against exch + disp, as mean values and sum ratios.
- These are reported, not judged with a band: the parts of SAPT2+/aDZ were not benchmarked.
- The parts do not map one to one onto the force field's terms. In particular, the charge-penetration part of elst is
  short-ranged and appears in a fixed-charge model only through its LJ.

**Expectation, written down beforehand:** a fixed-charge model is an effective pair potential. It is built to absorb
the average many-body polarization of the liquid, so it should overbind gas-phase pairs somewhat in its polar part.
- An overbinding in the Coulomb part is therefore by design, up to roughly the factor 1.14² = 1.30.
- An overbinding in the LJ part is not by design. Exchange and dispersion are nearly pairwise additive, so it would
  point at the LJ parameters themselves.

## 5. Running

**Cost:** pair 1 took 3.9 h at SAPT2+/aug-cc-pVDZ (12 threads, nice 19, partly beside another CPU job) and 86 s at SAPT0.
The other 11 pairs need up to 43 h, so they are queue jobs (`cpu`), not runs by hand.

    python3 studies/2026-12-21_m1-emc-pairs-qm/pairs_qm.py pick --root ROOT --frames D2_FRAMES --out OUT/pairs.json
    tools/oracle/.venv/bin/python studies/2026-12-21_m1-emc-pairs-qm/pairs_qm.py ff --root ROOT --pairs OUT/pairs.json --out OUT/ff.json
    bash tools/qm/run_psi4.sh studies/2026-12-21_m1-emc-pairs-qm/pairs_qm.py qm --pairs studies/2026-12-21_m1-emc-pairs-qm/out/pairs.json \
        --level sapt2+ --threads 12 --memory "16 GB" --out studies/2026-12-21_m1-emc-pairs-qm/out/qm_sapt2+.json
    python3 studies/2026-12-21_m1-emc-pairs-qm/pairs_qm.py report --ff OUT/ff.json --qm OUT/qm_sapt2+.json --out OUT/result.json

`qm` reads the pairs inside the image, so they are copied into the study's `out/`, which git ignores.

**Measured cost in the queue (2026-12-22):** pairs 2–6 took 7150–7850 s each at SAPT2+/aug-cc-pVDZ (12 threads, one queue
job at a time on the CPU worker), about half the 3.9 h of pair 1.

**Report jobs, queued 2026-12-22** (#105; seconds each, `report` as on main, so the reading appears only when all 12
SAPT2+ pairs are in; outputs in the run folder):
- `j20261222-111518-a1e7`: `result.json` (SAPT2+/aug-cc-pVDZ, README §4), after the last six pair jobs.
- `j20261222-111534-90bb`: `result_sapt0.json` (SAPT0/jun-cc-pVDZ, for the record; no reading), after the same jobs.

## 6. Status

**Pair 1 of 12** (`emc_s2a_t550_m183_m275`), kJ/mol. One pair is not judged; the readings of §4 need all 12.

| | total | Coulomb / elst + ind | LJ / exch + disp |
|---|---|---|---|
| M1 | −18.9 | −5.5 | −13.4 |
| SAPT2+/aug-cc-pVDZ | −14.8 | −8.7 | −6.1 |
| SAPT0/jun-cc-pVDZ (for the record) | −9.6 | −7.0 | −2.6 |

**SAPT0/jun-cc-pVDZ, all 12 pairs** (job `j20261221-171358-ff6e`, 2026-12-21; mean over the pairs, kJ/mol). For the record
only: §3 calls this level too rough for the question, and it misses dispersion most. **No reading is taken from it.**

| | total | Coulomb / elst + ind | LJ / exch + disp |
|---|---|---|---|
| M1 | −10.5 | −2.8 | −7.7 |
| SAPT0/jun-cc-pVDZ | −5.8 | −7.2 | +1.5 |

**When running `report`:** since 2026-12-22 (#105) it gives the reading only for SAPT2+/aug-cc-pVDZ with all 12 pairs.
For another level, a mixed set or fewer pairs, `reading` is null and `reading_withheld` says why; the numbers are still
reported. Before that fix it printed a reading for any level and any number of pairs.
