"""Mean over the three NVT replicas of the preliminary transport analyses (std error over replicas, n = 3).

    python3 combine.py RESULT_DIR > combined.json
"""
import json
import statistics as st
import sys
from pathlib import Path

res = Path(sys.argv[1])
keys = ["D_Li_m2_per_s", "D_PF6_m2_per_s", "D_EC_m2_per_s", "D_DMC_m2_per_s", "D_EMC_m2_per_s", "D_VC_m2_per_s",
        "kappa_S_per_m", "kappa_NE_S_per_m", "ionicity", "t_plus_COM", "t_plus_SOL"]
out = {}
for ch in ("formal", "scaled"):
    docs = [json.loads((res / f"transport_s{k}_{ch}.txt").read_text()) for k in (1, 2, 3)]
    out[ch] = {}
    for key in keys:
        v = [d[key]["mean"] for d in docs]
        out[ch][key] = {"mean": st.mean(v), "sem_replicas": st.stdev(v) / len(v) ** 0.5, "per_replica": v}
    out[ch]["c_e_mol_per_L"] = [d["_meta"]["frames"]["c_e_mol_per_L"] for d in docs]
print(json.dumps(out, indent=1))
