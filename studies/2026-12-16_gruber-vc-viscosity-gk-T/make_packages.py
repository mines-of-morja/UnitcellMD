"""Start packages of this study: 25 C copies of ../2026-12-08_gruber-vc-viscosity-gk/packages; 0 and 45 C from the frames at
10, 15 and 20 ns of the 20 ns NVT runs ../2026-12-13_gruber-vc-nvt-Tscan-M1 (constant volume, positions unchanged).
Also writes temperatures.json from the two transport studies.
Run from the UnitcellMD root: ucmd-analysis/.venv/bin/python studies/2026-12-16_gruber-vc-viscosity-gk-T/make_packages.py"""
import json, shutil
from pathlib import Path
import h5py, numpy as np
S = Path("studies"); HERE = S / "2026-12-16_gruber-vc-viscosity-gk-T"; OUT = HERE / "packages"
nvt = S / "2026-12-13_gruber-vc-nvt-Tscan-M1"
scan = {r["package"]: r for r in json.loads((nvt / "temperatures.json").read_text())}
temps = {"T25": {"T0_K": 298.15, "T_set_K": json.loads((S / "2026-12-03_gruber-vc-nvt-25C/temperatures.json").read_text())["T_set_K"]}}
for tag, t0 in (("T0", 273.15), ("T45", 318.15)):
    assert abs(scan[f"gruber_vc_{tag}"]["T0_K"] - t0) < 1e-9
    temps[tag] = {"T0_K": t0, "T_set_K": scan[f"gruber_vc_{tag}"]["T_set_K"]}
(HERE / "temperatures.json").write_text(json.dumps(temps, indent=1) + "\n"); print(temps)
for i in (1, 2, 3):
    shutil.copytree(S / f"2026-12-08_gruber-vc-viscosity-gk/packages/gruber_vc_s{i}_end.ucsys", OUT / f"T25_s{i}.ucsys")
for tag, run in (("T0", "T-3.25608C"), ("T45", "T41.2427C")):
    rel = f"runs/gruber_vc_{tag}/{run}/out/trajectory.h5"
    with h5py.File(nvt / rel, "r") as f:
        g = f["particles/all"]; t = g["position/time"][:]
        for i, ps in enumerate((10000.0, 15000.0, 20000.0), 1):
            k = int(np.argmin(abs(t - ps))); assert abs(t[k] - ps) < 0.6
            x = np.asarray(g["position/value"][k], dtype=np.float64); box = np.asarray(g["box/edges/value"][k], dtype=np.float64)
            out = OUT / f"{tag}_s{i}.ucsys"
            shutil.copytree(nvt / f"packages/gruber_vc_{tag}.ucsys", out)
            assert not (out / "velocities.npy").exists()
            doc = json.loads((out / "system.json").read_text())
            assert np.isfinite(x).all() and x.shape == (12975, 3) and np.allclose(box, doc["cell_nm"], atol=1e-5)
            np.save(out / "positions.npy", x)
            doc.setdefault("provenance", {})["notes"] = f"from {nvt / rel}, frame at {t[k]:.1f} ps, constant volume, not scaled"
            (out / "system.json").write_text(json.dumps(doc, indent=1)); print(out, round(abs(np.linalg.det(box)), 3), "nm3")
