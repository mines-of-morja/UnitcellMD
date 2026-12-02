# Log
- 2026-12-03 ~00:40 CET: VC requested from the LigParGen service (jorgensenresearch.com/ligpargen, relay /api/lpg-run) by the
  agent at the author's request: SMILES O=C1OC=CO1, charge model 1.14*CM1A-LBCC (cm1a-lbcc), net charge 0, optimization rounds 0.
  Service versions: LigParGen 3.0.1, BOSS 5.1, RDKit 2023.03.3 (the same as the EC/EMC/DMC entries, ADR 0009).
  Saved external/VC.gmx.itp (sha256 b2ba64ac8f3e9005c38e58c0b9a19820176e9a6f5cc31e74b2598112969464d1) and VC.gmx.gro
  (77abc9ac8ce2ad3f33c3c4da7f9746712d2f06626b6967819a5afe51180e76c7). Next: the scheduled watcher transcribes and builds.
- 2026-12-03T00:47:19+01:00: VC transcribed (ucmd-builder branch vc-molecule 5439f16, 336 tests pass); recipes + study.toml written; NPT study submitted (job above).
- 2026-12-03T00:48:35+01:00: chain wired. Jobs: NPT study 3cac (p10) -> stage2.sh 3cbd (p10, gpu, --after 3cac): packages, dT_half (20 ps x3,
  chain/dthalf.py, checked on V-3's nhc-tau0p1 trajectory: 5.40 K vs V-3's 5.39 K), NVT study 2026-12-03_gruber-vc-nvt-25C
  (study.toml.in, T_set = 298.15 - (2/3) dT_half) submitted by stage2 at p10. The no-VC NVT probe was lowered to p5 so it does not
  go before the VC NVT. Not yet exercised end to end (needs the NPT output). Next: transport analysis, Raman (design only).
