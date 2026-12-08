# 2026-12-08 — Spectra segment of the Gruber electrolyte: VDOS and Li⁺-bound/free bands (1 M, 25 °C, GPU)

Planned 2026-12-08 00:25 by the overnight agent (author, 2026-12-07: "at best a raman spectrum"). This README and
`run.sh` were committed before the run.

## 1. Question

Does the model show the band shifts that Raman uses to count Li⁺-bound solvent, and how many molecules of each
solvent does it bind? The Raman route of the design (A10, per-molecule QM polarizability derivatives) needs Psi4 runs
that are not done; this segment gives what the force field alone gives:

1. the vibrational density of states (VDOS) of the carbonyl and ring modes of EC, DMC, EMC and VC and of PF₆⁻ ν₁,
   split into Li⁺-bound and free molecules, and the shift between them (Raman: EC 715 → 730 and 893 → 904 cm⁻¹; EMC
   928/937 → 946 cm⁻¹, `docs/research/li-shell-experiments.md`);
2. the Li⁺ solvation numbers per solvent, the quantity the Raman band areas are turned into (Uchida 2021, Morita 1998
   for EC/DMC; Su 2018 DOSY for EC:EMC:DMC).

A VDOS is not a Raman spectrum: it has no Raman intensities. Band positions are those of the fixed-charge force field
(OPLS-AA, harmonic bonds), not of DFT or experiment. The claim is the **shift** between bound and free and the counts.

## 2. Protocol

- Package: end of the 20 ns NVT run b1 of `2026-12-04_gruber-vc-nvt-25C-b` (`gruber_vc_s1`, batch b), constant volume
  146.75 nm³; velocities drawn (Maxwell–Boltzmann at the target).
- NVT 60 ps, 1 fs, Nosé–Hoover chain τ = 1 ps (weak coupling, design §4 allows NVT), target 294.633 K (ADR 0020);
  flexible X–H bonds; positions and velocities every 2 fs (Nyquist 8300 cm⁻¹), float32, about 9 GB.
- Analysis skips the first 10 ps.

## 3. Analysis (fixed now)

- VDOS per group from the mass-weighted velocity autocorrelation (windows of 5 ps, Hann window, averaged).
- Bound: a solvent molecule whose carbonyl O (EC, DMC, EMC, VC) is within the first-minimum cutoff of g(Li–O); PF₆⁻ is
  paired if a F is within the first minimum of g(Li–F). Classified per window: bound if bound in every frame of the
  window, free if in none; mixed windows are dropped.
- Shift: peak position of the band (parabola through the three highest points) bound minus free, per band window;
  error from the spread over windows.
- Solvation numbers from the same 50 ps and, with far better statistics, from the 120 ns of the transport segments
  (`ucmd-analyze shell`).

## 4. Result

Run b1 finished 60 000 steps (60 ps) on 2026-12-08 at about 00:42 (queue job j20261207-232112-ca7b). Analysis:
`analyze.py runs/b1 ../2026-12-04_gruber-vc-nvt-25C-b/result/structure_s1_b.json result/vdos.json`, then
`peaks.py result/vdos.json result/peaks.json` (both in `result/`).

**Deviations from §3, decided after the run started and before reading the spectra:** windows of 10 ps instead of
5 ps (resolution 3.3 cm⁻¹ before padding; five windows after the 10 ps skip); PF₆⁻ counts as bound by the Li–P
contact cutoff (0.4675 nm, the contact-pair definition of the pairing analysis), not by Li–F. **Deviation after
reading the spectra:** the band windows of `BANDS` were set from the experimental band positions, and several model
bands lie outside them (see below), so the window results are not readings of the intended modes. `peaks.py` lists
instead every local maximum of the free spectrum (≥ 15 % of the maximum) with the nearest bound maximum (≤ 15 cm⁻¹).
That table is post hoc and is labelled so wherever it is used.

Bound/free molecules per window (of 5): EC 45–61 bound / ≈ 275 free; DMC ≈ 177 / 158; EMC ≈ 119 / 150; VC 0–2 / 14;
PF₆⁻ 5–12 / ≈ 65.

| species | strongest model bands (free), cm⁻¹ | bound − free, cm⁻¹ | experiment (free → bound) |
|---|---|---|---|
| EC | 664, 871, 1040, 1222, 1612 | 0.0, 0.0, −0.5, 0.0, +3.8 | ring 715 → 730, 893 → 904 (Phelan 2025); 894 → 904 (Uchida 2021) |
| DMC | 886, 914, 1218, 1345, 1603 | −0.1, +0.2, −0.1, −1.2, +3.2 | O–CH₃ 916 → 934 (cc), 860 → 873 (ct) (Uchida 2021) |
| EMC | 734, 916, 1213, 1348, 1604 | +1.4, −1.3, −0.2, +0.5, +3.2 | 928/937 → 946 (Phelan 2025) |
| VC | 695, 1062, 1567, 1651 | +0.1, −4.3, +1.6, +3.1 | (VC is 0–2 bound molecules: not readable) |
| PF₆⁻ | 683, 1124 | +0.7, 0.0 | ν₁ 741 (Phelan 2025) |

Readings:

1. **No solvation shift.** Every strong band of every solvent moves by at most +4 cm⁻¹ on Li⁺ binding; the ring and
   O–CH₃ modes that Raman uses move by 0 ± 1 cm⁻¹. Experiment: +10 to +18 cm⁻¹. The force field (harmonic bonds and
   angles with fixed charges and no polarization) cannot make a bond stiffer when a Li⁺ sits next to it, except by
   weak mechanical coupling. So the model cannot be checked against Raman band positions or areas through its own
   vibrations; the counts (solvation numbers) are the only Raman-comparable output, and they come from the structure
   analysis, not from this spectrum.
2. **Band positions are off.** The EC ring modes sit at 664 and 871 cm⁻¹ (Raman 715 and 893), PF₆⁻ ν₁ at 683
   (741). The C=O stretches sit at 1603–1612 cm⁻¹, below the carbonyl region of organic carbonates (above
   1700 cm⁻¹; general knowledge, no ledger entry, so not used as a number). The assignment of model peaks to experimental modes
   is by position only; no normal-mode analysis of the force field was made.
3. The window table of `vdos.json` (e.g. "C=O shift −30.7 cm⁻¹" for EC) reads the edge of a window that does not
   contain the model's C=O peak; it is not a result.

Consequence for the Raman route B (A10, per-molecule ∂α/∂x from QM, `tools/qm/raman_alpha.py`): it would give Raman
intensities at the **force field's** frequencies, which are off by 20–60 cm⁻¹ where a ledger value exists and carry no solvation shift, so it
would not make the spectrum comparable with Uchida's. A Raman comparison needs vibrations from QM or a machine-learned
potential (ab initio MD or QM/MM sampling of shells), not a better intensity model.
