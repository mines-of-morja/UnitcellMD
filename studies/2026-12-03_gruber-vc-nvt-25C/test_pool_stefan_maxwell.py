"""Round trip of pool_stefan_maxwell.py: known Đ → L files with noise → pooled Đ (ucmd-analysis venv)."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from ucmd_analysis import constants as c
from ucmd_analysis.stefan_maxwell import onsager_from_stefan_maxwell

HERE = Path(__file__).resolve().parent


def test_pooled_map_recovers_known_diffusivities(tmp_path):
    names, masses = ["Li", "PF6", "solvent"], np.array([6.941, 144.962, 93.13])
    counts, vol = np.array([91.0, 91.0, 1019.0]), 146.8
    conc = counts / (vol * c.NM_IN_M**3)
    kt = c.BOLTZMANN_J_PER_K * 298.15
    d = np.array([[np.nan, 3e-10, 0.6e-10], [3e-10, np.nan, 0.9e-10], [0.6e-10, 0.9e-10, np.nan]])
    lmat = onsager_from_stefan_maxwell(d, conc, masses, kt)
    rng = np.random.default_rng(3)
    files = []
    for k in range(6):  # six segments, symmetric noise of 1 % that averages out
        noise = 1 + 0.01 * rng.normal(size=(3, 3))
        lk = lmat * 0.5 * (noise + noise.T)
        doc = {"_meta": {"species": names, "masses_amu": masses.tolist(), "temperature_K": 298.15,
                         "merged": {"solvent": ["EC", "DMC", "EMC", "VC"]}}}  # fmt: skip
        for i in range(3):
            for j in range(i, 3):
                doc[f"L_{names[i]}_{names[j]}"] = {"mean": float(lk[i, j]), "sem": 0.0}
        f = tmp_path / f"s{k}.json"
        f.write_text(json.dumps(doc))
        files.append(str(f))
    out = tmp_path / "pooled.json"
    subprocess.run([sys.executable, str(HERE / "pool_stefan_maxwell.py"), str(out), *files,
                    "--volume-nm3", str(vol), "--n-boot", "200"], check=True)  # fmt: skip
    pairs = json.loads(out.read_text())["pairs"]
    for key, want in (("Li-solvent", 0.6e-10), ("PF6-solvent", 0.9e-10)):
        assert abs(pairs[key]["D_central_m2_per_s"] / want - 1) < 0.05
        lo, hi = pairs[key]["D_16_84_m2_per_s"]
        assert lo < want < hi or abs(pairs[key]["D_central_m2_per_s"] / want - 1) < 0.02
