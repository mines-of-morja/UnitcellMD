# Decisions taken under the author's delegation, night of 2026-12-07/08 (open to overrule)

The author, 2026-12-07 late evening, before going to sleep: "Can we model this already properly? yes or no if we still
lack something, implement or run dynamics, afterwards craft the summary. This will be your task over night." The question
is whether the MD of LiPF₆ in EC:DMC:EMC (30:35:35 vol %) + 1.5 wt % VC reproduces Gruber et al. 2026 (density,
conductivity, viscosity, the parameters of their DCW and mass-action models), the Stefan–Maxwell set and, at best, Raman.
The agent was session `overnight-gruber`, and these decisions are for review. Nothing in this file chooses a force-field
parameter, changes `spec/`, or pushes.

## G1 — measure the model's viscosity (Green–Kubo, three 1 ns runs)

- **Why:** κ is 51 % low and the summary could not say why. η decides between "the solvent is too viscous" (V-1's finding
  for EC:EMC) and "the ions bind too strongly". It also gives the Yeh–Hummer correction with the model's own η.
- **How:** V-1's method and analysis unchanged (study `2026-12-08_gruber-vc-viscosity-gk`, README and `run.sh`
  committed before the run). There are three runs from the ends of the three 20 ns NVT runs, queued as six 130-minute
  jobs.
- **Procedural choices:** pressure tensor every 3 fs instead of 2. V-1's sampling check puts 3 fs within 0.68 % of
  1 fs, against its own 1 % criterion. Segments of 300 ps, integral to 120 ps.
- **What would change it:** the author wanting the GPU for SC-7 first (`ucmd_queue.py cancel` the queued s2/s3 jobs;
  s1 alone gives three segments).

## G2 — a 60 ps spectra segment instead of a Raman calculation

- **Why:** design A10's Raman route needs QM polarizability derivatives, which take CPU hours that are not free tonight.
  A VDOS of bound and free molecules shows, from the force field alone, whether it gives the band shift that Raman counts
  with.
- **Procedural choices:**
  - The README said windows of 5 ps; the analysis uses 10 ps windows, which gives 3.3 cm⁻¹ resolution and five windows.
  - PF₆⁻ counts as bound by the Li–P contact cutoff (the definition of the pairing analysis), not by Li–F.
- **After reading the spectra:** the band windows, fixed from the experimental positions, missed several model peaks.
  `peaks.py` lists every peak instead and is labelled post hoc in the README and the summary. The window table is
  declared "not a result".
- **Result:** no solvation shift. 43 of 44 bands move by ≤ 4 cm⁻¹ on binding, all by ≤ 6.6 cm⁻¹; Raman shows +10 to
  +18 cm⁻¹.

## G3 — the QM Raman intensities are not run

- **What exists:** `tools/qm/raman_alpha.py` (α and ∂α/∂x at ωB97X-D/aug-cc-pVDZ, decision D1 of 2026-12-03) is written
  and smoke-tested on PF₆⁻ with STO-3G. Its translation check is 7 × 10⁻⁴ au/bohr, against a maximum |∂α/∂x| of 6.6.
- **Why not run:** G2 shows that the force field's bands are at the wrong positions and do not shift. Intensities on
  these vibrations would not make the MD comparable with Raman.
- **Cost:** the STO-3G smoke test took 8 min for 7 atoms; aug-cc-pVDZ costs far more, so the production run was not
  estimated further.
- **What would change it:** a force field or a machine-learned potential whose vibrations respond to Li⁺. Then the
  script is the intensity half of route B.

## G4 — first-minimum search range for the Li⁺ contact cutoffs

- **The problem:** g(Li–P) has a small contact peak inside 0.47 nm. Its highest peak, near 0.71 nm, is the
  solvent-separated one (g ≈ 2.0). An unrestricted search for the first minimum, which starts from the highest peak,
  picked the minimum after the solvent-separated peak. Li–F had the same problem.
- **The fix:** the search is limited to r ≤ 0.55 nm (Li–P) and r ≤ 0.45 nm (Li–F, Li–O). It was fixed before any count
  was read. The contact pairs are then at 0.463–0.473 nm, and the solvent-separated pairs count as free, as in Gruber's
  mass-action picture of a contact-pair association.

## G5 — Stefan–Maxwell pooled at the level of the Onsager matrix

- **The problem:** mapping each 20 ns segment's L to Đ separately gives infinite or negative Đ wherever a friction is
  near zero, so averages over segments are meaningless.
- **The fix:** pool the six segments' L, map once, and bootstrap over segments (4000 resamples). The result is reported
  as the friction 1/Đ with its 16–84 % range, plus Đ only where the friction is resolved (lower bound > 0).

## G6 — the thermodynamic factor is not computed

The A1.7 design reports a carbonate thermodynamic factor only after the NaCl validation (target 2, on hold since the
2026-12-03 crash) passes. It estimates about 30 % error from 20 ns segments. So the summary lists it as missing, not
as a number.

## G7 — no runs on Gruber's (c, T) grid tonight

- **Why not:** the exponents α, γ and αW and Ka(c) need Gruber's calibration set, at least 0.25, 1.2 and 3.0 M at two or
  three temperatures. With the present force field each point would repeat the known faults: EC under-bound,
  pairing 4× too strong, κ low.
- **What comes first:** SC-7 (the EMC refit) is the approved next step and has the queue.
- **What would change it:** an accepted SC-7 model, or the author wanting the grid with M1 as a baseline anyway.
