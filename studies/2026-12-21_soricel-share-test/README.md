# Test of the read-only share (not a result)

- **Label:** exploration; a test of the remote-worker share, not physics.
- **Run:** `minimized/T25.01C`, the same plan as `2026-11-25_queue-client-test` (512 SPC/Fw water, 5 ps NVT, seed
  20261132), worker tag `cpu-soricel`.
- **Set-up:** the second computer mounts `studies/` read-only as `soricel`; the server shares only this study's
  `runs/`, `systems/` and `logs/` writable for the job; the worker runs with `write_index = false`.
- **Check:** the job ends `done`; nothing outside `runs/`, `systems/` and `logs/` changed; `thermo.tsv` has the SHA-256
  of 2026-11-25 (`cb64e0bd…a8210d6`) if the engine is c2cc427 or 2ea7e82.

## Result (2026-12-22): passed

- First attempt `j20261221-093113-a8ec` (2026-12-21) failed while copying the package: the driver's `shutil.copytree`
  also sets times and modes, which the NTFS share refuses to the worker's account. Fixed in #110 (`copy_package`).
- Second attempt `j20261221-203504-e571`: `done`, worker `soricel-pc`, engine `ucmd 0.0.0 (c2cc427e6a10)`, 5 min.
- `runs/minimized/T25.01C/out/thermo.tsv`: SHA-256 `cb64e0bd9f5cb04fc27ff76ef7a2a2a737cc744adefb5308d35c1cca6a8210d6`,
  the same as the 2026-11-25 run in `2026-11-25_queue-client-test`.
- `study.toml` and `README.md` have the same SHA-256 before and after; no `index.json`, `INDEX.md`, `views/` or
  `CATALOG.md` was written; only `runs/`, `systems/` and `logs/` changed.
