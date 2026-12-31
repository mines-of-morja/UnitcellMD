# 2026-12-31 — BW-3: is M1's excess cohesion of DMC and EMC a pair term or a many-body term?

- **Label:** diagnostic, step 3 of [forcefield-iteration.md](../../docs/design/forcefield-iteration.md) §8, task BW-3. Nothing is fitted and no
  parameter is chosen (ADR 0027).
- **State (2026-12-31): part 1 is in the CPU queue** (48 DMC pairs, then 16 EMC pairs, one per job, low priority; first job
  `j20261231-095655-f290`). The size was approved before the first job
  ([decision](../../docs/decisions/author-2026-12-31.md)). **Part 2 (trimers) is not approved and not queued.** Written by Claude, for the author to check.
- **Fixed:** everything taken over from D3 and set B (§3, §4). **Proposals, the author's choice:** the sample sizes (§3) and, for the
  trimers, level, number and bands (§5 to §7). They are marked **PROPOSAL**. A choice is entered in `bw3.py` (`PLAN`, `TRIMERS`)
  before the first job.

## 1. Question

M1's liquid binds too strongly: ΔH_vap is 14.2 kJ/mol too high for EMC (54.56 against 40.35, derived) and 12.2 for DMC (50.23 against
38.02, measured; `../2026-12-23_cohesion-step0`). Is that because M1's **pair** energies are too strong, or because M1 lacks a **many-body**
energy that a real liquid has?

- **Part 1:** more contact pairs at the level of the earlier studies. Known, 12 pairs each at SAPT2+/aug-cc-pVDZ, ρ = Σ E_M1 / Σ E_QM:
  EMC 1.154 ± 0.052 ("overbinds", D3), DMC 1.188 ± 0.099 ("agrees within the band" of 0.197, a weak test, set B).
- **Part 2:** the three-body energy of contact trimers. A fixed-charge model has none, by construction.

## 2. What the pairs can explain at most

A molecule has 9.0 (DMC) and 8.7 (EMC) contact partners in the stored frames, so 4.5 and 4.4 contact pairs belong to each molecule. Times
the mean M1 − SAPT2+ of the old pairs (−1.55 ± 0.82 and −1.40 ± 0.47 kJ/mol) this is **7.0 ± 3.7 kJ/mol for DMC and 6.1 ± 2.1 for EMC**,
about half of the excess. If SAPT2+/aDZ underbinds by its full 8 % (D3 §4), about 3 kJ/mol of that is the level's. The rest of the excess is
in further shells, the liquid's structure, the gas phase or many-body terms. (Estimate: the pick weights pairs by 1/contacts, not equally.)

## 3. Part 1: how many pairs

**The rule is D3's, unchanged:** one pair per distinct frame, a random molecule and a random partner with closest heavy atoms within
0.40 nm, rigid monomers, never chosen by energy. Level SAPT2+/aug-cc-pVDZ. Estimator: ρ, with the SE of the per-pair differences over the
mean QM energy. "Overbinds" if ρ − 1 > max(2 SE, 0.10).

**Scatter of the old pairs** (`bw3.py design`, from the two committed `result.json`): per pair s = 0.342 (DMC) and 0.179 (EMC), SE = s/√n.
2 SE falls below 0.10 at **47 DMC pairs and 13 EMC pairs**. s itself comes from 12 pairs, so its 95 % range gives 24 to 135 (DMC) and 7 to 37
(EMC) pairs.

| new pairs | DMC: 2 SE | P(overbinds) if ρ = 1.19 | CPU h | EMC: 2 SE | P(overbinds) if ρ = 1.15 | CPU h |
|---|---|---|---|---|---|---|
| 12 | 0.197 | 46 % | 7.7 | 0.103 | 84 % | 23.7 |
| **16** | 0.171 | 58 % | 10.2 | **0.089** | **89 %** | **31.6** |
| 24 | 0.140 | 75 % | 15.4 | 0.073 | 93 % | 47.4 |
| 36 | 0.114 | 90 % | 23.0 | 0.060 | 96 % | 71.1 |
| **48** | **0.099** | **96 %** | **30.7** | 0.052 | 98 % | 94.7 |

CPU h: wall hours of the workstation's CPU worker (12 threads), from the measured means of 2304 s per DMC pair and 7106 s per EMC pair (D3's
first pair, 14 200 s beside another job, left out). If the true ratio is 1.10, no size decides: the band sits there.

**Approved 2026-12-31: 48 new DMC pairs and 16 new EMC pairs, 62 h.** DMC is the open question and needs the pairs. EMC has its reading;
16 pairs repeat it independently. Cheaper: 36 DMC and 12 EMC (47 h), with 2 SE = 0.114 and 0.103.

**No look before the end.** The size is fixed before the first job. `report-pairs` gives a reading only when exactly the planned pairs are in.

**The old 12 pairs are kept apart.** The reading comes from the new pairs alone; old and new together are reported as the best estimate,
without a reading. Reason: the old result is known and is why more pairs are computed. For DMC, pooling would start from 1.19. If M1 were
exactly right (ρ = 1), 36 new pairs pooled with the old 12 would still read "overbinds" with 11 % probability, against 2.3 % for the new pairs
alone (`design`, `p_overbinds_pooled_if_1`). Keeping them apart costs 12 pairs.

**Seed 20261231** (the studies' rule: the date).
- **DMC:** set B's run has only 26 frames in its window, so 48 distinct frames need a second run: the rerun of the same `run.toml` and package
  in `2026-11-29_engine-rerun`. It is an independent sample: atoms are 0.64 nm (rms) apart after 10 ps; the mean box volume in the window is the
  same (68.83 nm³). 24 pairs from each run, streams `[20261231, 0]` and `[20261231, 1]`, listed alternately.
- **EMC:** D3's `pick`, unchanged, on D2's 33 frames. 24 are picked, so that the author can choose more than 16. More than 33 would need new
  frames.
- The lists are in random order, so the first n are a valid sample of n. Frames used by the old studies may occur again; an old pair may not
  (checked, none does).

## 4. Part 1: readings (fixed now)

| new DMC pairs | new EMC pairs | meaning |
|---|---|---|
| overbinds | overbinds | a pair term, shared by the linear carbonates |
| agrees | overbinds | shown for EMC only; DMC's excess is not shown to be a pair term at this size |
| overbinds | agrees | the reverse; EMC's earlier reading is not repeated, and both EMC values are reported |
| agrees | agrees | pair energies do not explain the excess at this precision |

"Underbinds" in either is reported as such, and no row is chosen. Reported without a band: the parts (as in D3), the pooled estimate, and the
contact shell's share of the excess (§2). An overbinding of up to about 8 % may be the level's (D3 §4).

## 5. Part 2: what a three-body energy can and cannot say

E3 = E(ABC) − E(AB) − E(AC) − E(BC) + E(A) + E(B) + E(C). M1 has E3 = 0 (checked: below 2·10⁻¹² kJ/mol).

**Sign.** Only a **positive** (repulsive) E3 can explain an M1 that binds too strongly: the real liquid would then lose cohesion that M1 does
not lose. A negative E3 makes the gap at pair level larger.
- **Three-body dispersion** is mostly repulsive.
- **Three-body induction** has either sign in a disordered liquid: attractive when the fields of two neighbours add at the third,
  repulsive when they oppose.
- **Effective charges.** M1's charges (1.14·CM1A) are meant to absorb the average polarization of the liquid. If the liquid's many-body
  polarization is attractive, M1's pairs should overbind gas-phase pairs by about that much, and this is no error. So pairs and trimers are read
  together (§7).

**Size expected, before any QM.** Polar molecular crystals: three-body sums of +2.9 (formamide), +0.6 (acetic acid) and −4.9 kJ/mol
(imidazole) per molecule [1]. The models available here give about +1 to +2 kJ/mol (§6), against an excess of 12 to 14. **So the expected
result is that the three-body term does not carry the excess.** The trimers test this with a method that does not depend on the models.

**Reference method. PROPOSAL (recommended): MP2/aug-cc-pVDZ plus damped ATM.** All seven energies in the trimer's basis (counterpoise),
density fitting, frozen core, SCF to 10⁻¹⁰ hartree (AI-1's settings, `tools/qm/ai1_ladder.py`).
- **MP2** describes many-body polarization well and contains exactly no three-body dispersion [2, 3]. That part is added as the
  Axilrod–Teller–Muto energy with Tang–Toennies damping, with the published damping of [2] (no number is fitted here).
- **Evidence:** against CCSD(T), MP2 + ATM(TT) misses the three-body lattice energy by 0.05, 0.36 and 0.81 kJ/mol per molecule in the three polar
  crystals of [1], better than MP2.5 in two of them. Per trimer of the 3B-69 set its residual scatter is 0.020 [2] (kcal/mol by the figure's
  axis, kJ/mol by its caption; the larger, 0.084 kJ/mol, is used here).
- **Basis:** for three-body MP2, aug-cc-pVDZ is stated to reach the basis-set limit [2]. Checked here on two trimers (§7).
- **Deviation from the sources:** C6 from D3 (`s-dftd3`, in the image `ucmd-psi4:1.9.1-d3`); [1] used D4 and [2] computed C9. C9 = √(C6·C6·C6) as
  in [1].

| alternative | why not first |
|---|---|
| MP2.5/aug-cc-pVDZ | has its own three-body dispersion, but MP3 costs far more for 36 to 45 atoms; used as the check on two trimers |
| ωB97M-V or another functional | many functionals miss CCSD(T) three-body energies, through delocalization and exchange errors that a dispersion term does not repair [2]; no three-body benchmark of ωB97M-V was found |
| CCSD(T) | about 13 times the time of MP2/CBS already for imidazole trimers (27 atoms) [1] |

**Sources.** Read: [1] Nelson and Sherrill, J. Chem. Phys. 161 (2024), [10.1063/5.0234883](https://doi.org/10.1063/5.0234883), accepted manuscript.
[2] Huang's thesis (UC Riverside 2015), chapter 4, the basis of Huang and Beran, J. Chem. Phys. 143 (2015),
[10.1063/1.4927304](https://doi.org/10.1063/1.4927304); the article itself was not read. [3] Gonthier and Head-Gordon, J. Chem. Theory Comput. 15 (2019),
[10.1021/acs.jctc.9b00050](https://doi.org/10.1021/acs.jctc.9b00050), abstract and section 2. Not read, cited through [1, 2]: the 3B-69 benchmark (Řezáč et
al. 2015, [10.1021/acs.jctc.5b00281](https://doi.org/10.1021/acs.jctc.5b00281)) and the damping radii (von Lilienfeld and Tkatchenko 2010,
[10.1063/1.3432765](https://doi.org/10.1063/1.3432765)). None is in the ledger yet.

## 6. Part 2: trimers and the models

**Pick** (`pick`; no energy read): D3's contact cut. In a frame, every set of three molecules joined by contacts is listed: **compact** (all three
touch) or **open** (one touches the other two, which do not touch). One trimer of the wanted class is drawn with equal chance, one per distinct
frame. A class mean times the number of such trimers per molecule is then that class's energy per molecule:

| trimers per molecule | compact | open | frames counted |
|---|---|---|---|
| DMC | 3.56 | 26.5 | 52 |
| EMC | 3.20 | 25.2 | 33 |

**PROPOSAL (recommended): 12 compact and 12 open trimers per solvent** (picked, streams `[20261231, 2]` and `[20261231, 3]`).

**How that number was chosen** (`pick --sizing`, `sizing`): 96 other trimers per solvent from the same frames, none in the study, evaluated with R0 and
R1 as recorded in cohesion step 0 (Drude particles relaxed in every subset) and with ATM. Mean ± standard deviation per trimer; per molecule ±
SE; kJ/mol:

| | compact | open | per molecule |
|---|---|---|---|
| DMC R0 | −0.018 ± 0.246 | +0.014 ± 0.119 | +0.30 ± 0.47 |
| DMC R1 | −0.015 ± 0.186 | +0.009 ± 0.088 | +0.19 ± 0.35 |
| DMC ATM(TT) | +0.146 ± 0.052 | +0.015 ± 0.040 | +0.92 ± 0.16 |
| EMC R0 | +0.009 ± 0.205 | +0.010 ± 0.081 | +0.27 ± 0.31 |
| EMC R1 | +0.004 ± 0.144 | +0.008 ± 0.060 | +0.22 ± 0.23 |
| EMC ATM(TT) | +0.185 ± 0.085 | +0.029 ± 0.051 | +1.32 ± 0.19 |

If QM scatters like R0 plus ATM, 12 + 12 trimers give 2 SE = 2.2 (DMC) and 1.7 kJ/mol (EMC) per molecule, enough for the reading of §7. 6 + 6 give
3.0 and 2.3; 12 + 24 give 1.6 and 1.2, but 36 exceed EMC's 33 frames.

**Beyond contact trimers** (`many-body`, one frame per solvent, R1): u_ind of the whole liquid minus the sum of the pair inductions is **+0.08 to +0.16
(DMC) and +0.13 to +0.23 kJ/mol (EMC) per molecule**, for pair sums cut at 0.8 to 1.4 nm. So in R1 the positive u_ind of cohesion step 0 (+2.05 and
+1.69 in these frames) is over 86 % a **pair** effect. Pairs, not trimers, test it against QM.

**R0 and R1 on the study's trimers:** `model-e3`. A Drude model has only an induction E3, so it is compared with MP2 without ATM.

## 7. Part 2: readings (PROPOSAL, to be fixed before the first trimer job)

e3 = contact-trimer E3 per molecule (MP2 + ATM), SE from the two classes. Margin m = 2 SE + 0.81 kJ/mol; 0.81 is the largest error of the
method in [1].

| condition | reading |
|---|---|
| e3 − m ≥ half of the excess (EMC 7.1, DMC 6.1 kJ/mol) | the three-body term carries at least half |
| e3 + m ≤ half of the excess | it carries less than half |
| otherwise | not decided |

- **"Half" is a choice, not a measurement:** the smallest share that could be called the main cause.
- **R0, R1 against MP2:** "agrees" if the difference per molecule is within max(2 SE, 0.81 kJ/mol). With the scatter above this is a weak test: the
  models' own values are smaller than the band. It can show a wrong model, not confirm a right one.
- **Level check first**, on the first two compact DMC trimers: MP2/aug-cc-pVTZ against aug-cc-pVDZ, and MP2.5/aug-cc-pVDZ against MP2 + ATM, each
  within 0.084 kJ/mol per trimer. If one fails, stop and report before the other trimers.

**Both parts together** (the question of BW-3):

| pairs (§4) | trimers | answer |
|---|---|---|
| overbind | less than half | a pair term; a better pair potential can repair a part of the size of §2 |
| agree | at least half | a many-body term; parameters from gas-phase pairs cannot repair a fixed-charge model |
| overbind | at least half | both |
| agree | less than half | neither, at contact: look at further shells, the liquid's structure and the gas phase |

## 8. Running

`ROOT` is the checkout with the runs and the queue, `WT` this branch's worktree, `S` = `studies/2026-12-31_bw3-pairs-trimers`. Queue commands run
from `ROOT`; `out/` is ignored by git.

**Geometries** (done; the files in `geometries/` repeat exactly):

    ucmd-analysis/.venv/bin/python $S/bw3.py pick --root ROOT --frames D2_FRAMES

**Part 1, QM** (set B's `qm`, unchanged; one pair per job, taken in list order):

    for i in $(seq 48); do python3 tools/queue/ucmd_queue.py submit command --needs cpu --as SESSION \
        --title "BW-3 SAPT2+ dmc $i/48 (about 40 min)" -- bash $WT/tools/qm/run_psi4_capped.sh 16 8 \
        studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py qm --pairs $S/geometries/pairs_dmc.json --level sapt2+ --threads 12 \
        --out $S/out/qm_sapt2+_dmc.json --limit 1; done

and for EMC `seq 16`, `(about 2 h)`, `pairs_emc.json`, `qm_sapt2+_emc.json`. `run_psi4_capped.sh 16 8` gives Psi4 the earlier 16 GB, or what is
free, but at least 8 GB (Psi4's estimate for SAPT2+ was 5.7 GB for EMC and 3.0 GB for DMC); the limit changes the time, not the result. Two jobs of one output file must not run at the same time: this
relies on the single `cpu` worker. A failed job leaves its pair to the next one; submit one more job per failure. The log prints each pair's
energy; nobody reads it before the set is complete.

**M1's energies and the report** (seconds, oracle and analysis venv):

    tools/oracle/.venv/bin/python $S/bw3.py ff --root ROOT --out $S/out
    ucmd-analysis/.venv/bin/python $S/bw3.py report-pairs --solvent dmc --ff $S/out/ff_dmc.json --qm $S/out/qm_sapt2+_dmc.json --out $S/out/result_dmc.json

**Part 2, only after the author's choice.** One trimer per job; it is saved after every energy and carries on after a stop:

    bash $WT/tools/qm/run_psi4_capped.sh 16 8 $S/bw3.py qm3 --trimers $S/geometries/trimers_dmc.json --level mp2-adz --threads 12 \
        --out $S/out/qm3_mp2-adz_dmc.json --limit 1            # check: --level mp2-atz and mp3-adz with --limit 2
    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash $WT/tools/qm/run_psi4.sh $S/bw3.py atm --trimers $S/geometries/trimers_dmc.json --out $S/out/atm_dmc.json
    tools/oracle/.venv/bin/python $S/bw3.py model-e3 --root ROOT --models PACKAGES --out $S/out
    ucmd-analysis/.venv/bin/python $S/bw3.py report-trimers --solvent dmc --qm $S/out/qm3_mp2-adz_dmc.json --atm $S/out/atm_dmc.json \
        --model $S/out/model_e3_dmc.json --out $S/out/result_trimers_dmc.json

`PACKAGES` are R0 and R1 as cohesion step 0 builds them (its `run.sh`, steps 1 and 2). Rebuilt here, they have the same model hash as the ones its
job used.

**Tests:** `python -m pytest studies/2026-12-31_bw3-pairs-trimers`, in the analysis venv and in the oracle venv (the Drude trimer needs OpenMM).

## 9. Cost

| | measured | estimate |
|---|---|---|
| Part 1, 48 DMC + 16 EMC pairs | 2304 and 7106 s per pair (12 threads) | **62 h** |
| Part 2, 24 + 24 trimers, MP2/aDZ | one DMC trimer, 4 threads, busy machine: ABC 190 s, AB 151 s, A 112 s, so 978 s for all seven | 6 to 14 h at 12 threads |
| Part 2, check on two DMC trimers | not timed | aTZ 2 to 8 h; MP2.5 a few hours |

The part 2 estimates assume that 12 threads are 1.5 to 3 times as fast as 4, and that time grows with the 3rd to 4th power of the basis (576
functions for DMC, 699 for EMC, 1242 for DMC in aTZ). The timing trimer is one of the sizing trimers; its E3 was not computed, since only
three of the seven energies were run.

**Check of `qm3`:** a water trimer (made-up geometry, aug-cc-pVDZ) gives the same pair and three-body energies as Psi4's own many-body driver with
counterpoise, to the 10⁻⁶ kcal/mol printed (HF −0.868023, MP2 −0.804927 kcal/mol).

## 10. Limits

- **Contact trimers only.** In polar crystals the three-body sum converges slowly with distance [1]. For induction, R1 says the rest is small here
  (§6); for dispersion it was not computed.
- **M1's structure.** All geometries come from M1's liquid, which is too cohesive itself. A term that changes the structure is not seen.
- **Monomers are rigid** in their liquid shape, so conformer energies are left out.
- **The two DMC runs** used the Nosé–Hoover chain at 1 fs; the temperature of the molecule centres was not measured (step 0, Caveats).

## 11. Questions for the author

**Answered 2026-12-31:** 1 (48 + 16) and 2 (yes, apart). Open: 3 to 5.

1. **Part 1 size:** 48 DMC + 16 EMC new pairs (62 h), or 36 + 12 (47 h)?
2. **Keep the old 12 pairs apart** from the reading, as proposed?
3. **Part 2 at all?** The models expect +1 to +2 of 12 to 14 kJ/mol. It would turn that into a QM number for about 1 day of CPU, after part 1.
4. **Part 2 choices:** the level (MP2/aDZ + ATM with D3's C6), 12 + 12 trimers, "half of the excess", the 0.81 kJ/mol floor and the level check.
5. **R0 and R1 on the pairs:** since R1's induction is a pair effect, its pair energies against SAPT2+ would test it at no QM cost. That is a new
   comparison and needs its rule first. Wanted?
