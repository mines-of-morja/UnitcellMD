Causes, written before any number of the diagnosis was computed (2026-12-31).

How a cause is judged (fixed now):
- refuted (as the sole cause): over its whole admissible range the band of design §6 stays missed.
- supported: its own prediction holds, with the number.
- untested: needs data that do not exist.

q' of EC and DMC (band: max |dq| <= 0.05 e and RMS <= 0.03 e against SI Table 7)
Q1 transcription or definition (labels, e, core/Drude split)      -> re-read Tables 7 and 9; sums; q' is before the split (SI Eq. 11)
Q2 restraint strength and form                                    -> scan a from 0 to 100x, one and two stages. Refuted if no a meets the band
Q3 ESP points (radii, shells)                                     -> MK / Mantina points, single shells. Refuted if none meets the band
Q4 equivalence and staging                                        -> one-stage with all equivalences; no equivalences, averaged afterwards
Q5 conformer (DMC only; EC has one)                               -> each minimum alone and jointly
Q6 functional (VWN)                                               -> done by the 2026-12-22 study: ESP changes by <= 0.1 %. Refuted before this note
Q7 the fit does not determine the charges                         -> eigenvectors of the ESP normal matrix; the ESP error of the printed q' against ours.
                                                                     Supported if the printed q' fit our ESP nearly as well (RMS within 1.5x);
                                                                     refuted if they cost much more: then the printed q' describe another ESP
Q8 the printed q' describe another ESP (geometry, medium, level)  -> dipole of the printed q' on our geometry against the QM dipole.
                                                                     Refuted if it agrees within 5 % and the ESP RMS is within 1.5x of ours
Q9 basis / functional of the ESP beyond Q6                        -> stored: dipole at B3LYP5/TZVP against M06-2X/aTZ only; the rest needs QM

alpha of the carbonyl (band: each lumped heavy atom within 10 %, RMS within 5 %)
A1 transcription, units, lumping of H                             -> re-read Table 9; sum = A; compare lumped values
A2 QM level (basis, functional, field step)                       -> A within 2 %; B3LYP5 against M06-2X. Refuted if the sum agrees while the split does not
A3 geometries / snapshot weights                                  -> per-snapshot alpha. Refuted if no snapshot reaches the band
A4 free-atom alpha                                                -> the ratio C:O that would be needed, against the spread of the field directions
A5 volumes and their scaling exponent                             -> w = a_free (V/V_free)^p, p scanned
A6 share given to H                                               -> H fixed at 0.134 A^3 as printed, rest split by alpha-V
A7 the split is not determined by observables                     -> Drude + Thole model (spec 5.4) against the stored QM tensors: singular values, profile of
                                                                     alpha_C at best other alphas. Supported if the printed and our split fit the tensors equally
                                                                     well or the profile is flat between them; refuted if the tensors pick one
A8 the printed split uses another definition (scheme not named)   -> looks for a rule: is the printed set transferable (same value per atom type)? A response
                                                                     partition needs new QM

Added after the stored-data tests of q' (EC's printed q' give an ESP 1.27 times ours) and before any new QM:
Q8b medium: the paper's ESP came from a density polarized by a continuum solvent -> EC and DMC (cis-cis), B3LYP5/def2-TZVP
    at the stored geometry with PCM (water, the upper end of any solvent), ESP on the stored MK points, our RESP.
    r = RMS(printed q') / RMS(our RESP), both on that ESP. EC in the gas phase: r = 3.1.
    supported if r <= 1.5 and the dipoles agree within 5 %; refuted if r > 2.5; else inconclusive.

Added after reading #188 and the stored-data test of A7 (the molecular tensors leave the C/O exchange nearly free), before
any new QM:
- #188 settles Q6 (B3LYP variant: charges move < 0.001 e) and shows that EMC misses the charge band too: EMC is included.
Q3b point density: ESP on 6 points per A^2 instead of 1, same wavefunction. Refuted if the charges move by < 0.01 e.
Q9b geometry without D3: EC optimized at B3LYP5/def2-SVP without D3, ESP and RESP as before. Refuted if the charges move by < 0.01 e.
A7b does the response to a nearby charge determine the split? A small form of the design's alpha-P (§2.3), EC only,
    B3LYP5/aug-cc-pVDZ: uniform fields +-0.002 a.u. along x, y, z and a point charge of +-0.5 e at three places at 1.4 x the
    MK radius (on the O=C axis beyond O; above the carbonyl C; beyond one ring O). Data: the induced ESP on the 672 stored
    MK points, (V(+) - V(-))/2. Model: Drude dipoles, Thole a = 2.6 on every pair (spec 5.4). Four alphas are fitted.
    determined at the band: the range of alpha(C carbonyl) and of alpha(O carbonyl) that keeps the RMS within 10 % of the
    best is narrower than +-10 %. The data pick one set: its RMS is at least 1.5 x smaller than the other's.
Budget for all new QM: 10 min at 4 threads. The probe positions are this note's, not the design's R1-M3 set.

Added 2026-12-31 after the last step, pcm_EMC (rule Q8b above, unchanged; it was written for EC and DMC and is applied to EMC as it stands):
- EMC, conformer cc-g alone, no weighting: r = 1.03; dipole of the printed q' 0.556 D, QM in water 0.644 D, 14 % apart -> inconclusive.
- For comparison: EC r = 1.03, dipoles 2 % apart -> supported. DMC (cis-cis) r = 1.03, dipoles 64 % apart -> inconclusive.
- EMC's charges in water miss the band: 0.074 / 0.033 e at 6 points per A^2, 0.221 / 0.084 e at 1 point.
- README §6 said before this run: "Not near [Table 7]: EMC has a second cause, first suspect its conformer". "Near" had no number; taken as the band,
  EMC is not near. The conformer cc-t was not run in water.
