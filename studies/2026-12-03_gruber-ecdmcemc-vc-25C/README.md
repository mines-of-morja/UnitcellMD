# EC:DMC:EMC 30:35:35 + 1.5 wt % VC, 1 M LiPF₆, 25 °C (planned 2026-12-03)

**Status: set up, not submitted.** Blocked on the VC force field (§4). Nothing here is a result.

## 1. Question
Transport and bulk properties of the electrolyte of the image the author sent on 2026-12-03
(LiPF₆ in EC:DMC:EMC 30:35:35 vol % with 1.5 wt % VC; the model of Gruber 2026, per
`docs/research/priorities-2026-11-28.md`): density, κ, Onsager coefficients and Stefan–Maxwell
diffusivities Đ_ij, t₊, self-diffusion, and a Raman spectrum, for the "usual summary" in
`docs/research/summary_260412/`. The author wants the timing visible: **all runs go through the queue.**

## 2. System (confirmed by the author 2026-12-03: VC wt % of the whole electrolyte, VC density 1.355 g/ml, folder name summary_260412, 2x box)
- 1 M, **25 °C** (298.15 K) first; more temperatures later (a new study each, rule 1 of studies/README).
- Counts from `composition.py` (volume fractions of the pure solvents before salt; VC 1.5 wt % of the
  whole electrolyte; ion count tuned to 1 M as Lehnert SI S1.1 does, then corrected from the NPT run):
  2x box, 1000 solvent molecules: **91 LiPF₆, 374 EC, 345 DMC, 281 EMC, 19 VC, 12 975 atoms, edge ≈ 5.3 nm.**
  Chosen over the 1x box (6.5k atoms) so that VC has 19 and not 9 molecules; V-2 (box size) is the evidence on size.
- Force field: working horse (ADR 0009/0014): EC Caleman 2012 (M1, local itp until transcribed), EMC and DMC
  LigParGen (library), Li⁺ JJ06, PF₆⁻ CL&P, ζ = 0.75, **VC: missing**.
- Open: do the 1.5 wt % refer to the electrolyte or to the solvent; the density input of VC (1.355 g/ml is
  from memory, [unverified]).

## 3. Protocol (proposal; physical settings follow ADR 0020 and the V-1/V-2 conventions)
1. Build 3 replicas (seeds), minimize.
2. NPT 3 ns at 25 °C, 1 bar → mean volume of the last 500 ps (density, ion-count check, Lehnert S1.1).
3. NVT production 20 ns × 3 replicas, 1 fs, Nosé–Hoover with the ADR 0020 lowered target, frame every 2 ps
   (as `2026-11-19_transport-pilot`) → `ucmd-analyze transport`.
4. Raman: separate short segment, see `docs/design/raman.md` (needs frames every 2 fs; not the 2 ps ones).
5. Queue: one study job per step, `--needs gpu-hip-mixed`, priority 10 (above the p0 backlog), `--after` chains.
   Wall-time estimate from the pilot's 2.3 s/atom/run·(20 ns) scale: ≈ 8 h per 20 ns run at 12.9k atoms
   [estimate, pad for the known GPU hangs]; the first NPT job gives the measured number.

## 4. Blockers
- **VC parameters** (author: "run LigParGen/OPLS for VC"): needs the LigParGen output (GROMACS .itp/.gro) for
  `O=C1OC=CO1`. Then: transcribe as `ucmd-builder/.../opls-aa-carbonates/VC.toml` with citation, as for DMC.
- **Polarizability:** none exists. See §5.

## 5. Polarizability check of the last run (done 2026-12-03)
The last run used the fixed-charge OPLS-AA set with ζ = 0.75 ion charge scaling (ECC-like mean-field screening).
A search of `spec/`, `ucmd-engine/crates`, `bridge/`, `ucmd-builder/src` and all study `run.toml`s finds no Drude,
induced-dipole or polarizable term; the only mentions are plans (`docs/research/ion-model/route-plan.md`, route C).
So the last run was **not** polarizable, and nothing could have been "implemented wrongly": it is absent. Anything
presented as polarization effects there is ζ.

## 6. Layout to fill when the runs finish
`systems/`, `runs/<system>/T25C/`, `result/` (transport.json, density.json, raman.npz) — local, per studies/README.
Summary: `docs/research/summary_260412/` (skeleton; built by the author's later call).

## 7. Result (2026-12-07)

The study is complete: NPT density (3 replicas), ΔT_half, the T_com check of all three packings, and six 20 ns NVT segments
(`2026-12-03_gruber-vc-nvt-25C` and `2026-12-04_gruber-vc-nvt-25C-b`). The analysis is `chain/analyze_prelim.sh` and
`chain/analyze_final.sh` (queue CPU jobs), and the summary is `docs/research/summary_260412/build.py`. The result files stay
local, because they carry machine paths. Formal charges, mean ± s.e. over the six segments:

| | model (M1 + VC, ζ = 0.75) | measured (Gruber 2026 SI1, 25 °C, 1 M) |
|---|---|---|
| ρ (NPT) | 1.2298 ± 0.0003 g/cm³ | 1.22916 (+0.05 %) |
| κ, Onsager | 0.545 ± 0.071 S/m (batch a 0.597, b 0.493) | 1.109 (−51 %) |
| κ, Nernst–Einstein | 0.673 ± 0.015 S/m | |
| D(Li⁺), D(PF₆⁻) | 0.673 ± 0.017, 1.068 ± 0.024 × 10⁻¹⁰ m²/s | |
| t₊ (COM frame) | 0.56 ± 0.19 (segment b3: 1.45, an outlier) | |
| Stefan–Maxwell 1/Đ (pseudo-ternary) | all three pairs within 2 s.e. of zero | |

- **Reading.** The density is right and κ is about half the measured value. The same force field's viscosity in EC:EMC is
  4.2× too high (V-1; T4: "the solvent is too viscous"), so the Yeh–Hummer correction with the measured η is an upper
  bound. The next step is SC-7, not more sampling of this model.
- **No velocities in the six NVT segments (#117):** the queue's `gpu-hip-mixed` bridge ignored `velocities = true`. T_com
  of all three packings comes from separate runs (`chain/tcom*`), which hold them.
- **No-VC probe** (`2026-12-03_gruber-novc-nvt-25C`, 10 ns, thermostat at 298.15 K, from before ADR 0020): D(Li⁺) 0.85 ± 0.06,
  κ 0.56 ± 0.14 S/m. The two effects (no VC, a warmer temperature) cannot be separated.
- Run log and decisions: `LOG.md`, `docs/decisions/delegated-2026-12-0{3,4,7}.md`.
