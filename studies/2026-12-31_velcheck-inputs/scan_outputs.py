"""Requested against realized: does each recorded run show in its output what its run.toml asked for? (issue #117's class, from the output side)

    HDF5_USE_FILE_LOCKING=FALSE python3 -I scan_outputs.py ROOT [ROOT ...] > outputs.json     (h5py, numpy; read only)
Rules, fixed before the first run: last step = steps; time step from the time column within 1e-6; thermo and trajectory interval equal; asked
velocities, forces and pressure tensor present; mean temperature of the last part of the log within 1 K or 4 standard errors (10 blocks) of the
thermostat's, mean pressure within 4 standard errors or 5 bar of the barostat's. Everything else is listed.
"""

import collections
import json
import math
import os
import sys
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import h5py
import numpy as np

from scan_runs import label, walk


def thermo(path, tail=6_000_000):
    with open(path, "rb") as f:
        head = f.readline().decode().lstrip("# ").split()
        first = [f.readline().split() for _ in range(3)]
        f.seek(max(f.tell(), os.path.getsize(path) - tail))
        if f.tell() > 5000:
            f.readline()
        rows = [x.split() for x in f.read().decode().splitlines() if x[:1] != "#"]
    rows = np.array([r for r in rows if len(r) == len(head)], float)
    return (
        {
            h.rsplit("_", 1)[0] if h != "step" else h: rows[len(rows) // 3 :, i]
            for i, h in enumerate(head)
        },
        first,
        rows,
    )


def off(x, want, floor):
    b = [c.mean() for c in np.array_split(x, 10)]
    se = float(np.std(b, ddof=1) / math.sqrt(10))
    d = float(x.mean() - want)
    return (abs(d) > floor and abs(d) > 4 * se), round(d, 3), round(se, 3)


found, n, skipped = collections.defaultdict(list), collections.Counter(), []
seen = set()
for root in sys.argv[1:]:
    for t in walk(root):
        if t.resolve() in seen:
            continue
        seen.add(t.resolve())
        rel, r = label(t.parent), tomllib.loads(t.read_text())
        o = r.get("output", {})
        out = t.parent / o.get("directory", "out")
        log = "".join(
            p.read_text(errors="replace")
            for p in t.parent.glob("*.log")
            if p.stat().st_size < 5e6
        )
        eng = (
            "bridge"
            if "ucmd-openmm" in log or "backend openmm" in log
            else "own engine"
        )
        try:
            c, first, rows = thermo(out / o["thermo"]["file"])
            step, run = c["step"], r["run"]
            assert len(step) > 30
        except (OSError, KeyError, ValueError, AssertionError, IndexError) as e:
            skipped.append(f"{rel}: {type(e).__name__}")
            continue
        n[eng] += 1

        def add(what, v, eng=eng, rel=rel):
            found[f"{eng}: {what}"].append(f"{rel} {v}")

        if (
            run.get("steps")
            and step[-1] != run["steps"]
            and step[-1] + o["thermo"]["every"] <= run["steps"]
        ):
            add("ended early", f"{int(step[-1])}/{run['steps']}")
        dt = float(first[1][1]) / float(first[1][0]) * 1000
        if (
            abs(dt / run["timestep_fs"] - 1) > 1e-6
            and abs(c["time"][-1] / step[-1] * 1000 / run["timestep_fs"] - 1) > 1e-6
        ):
            add("time step", dt)
        if set(np.diff(step)) != {o["thermo"]["every"]}:
            add("thermo interval", sorted(set(np.diff(step)))[:4])
        if o["thermo"].get("pressure_tensor") and "pressure_xy" not in c:
            add("pressure tensor missing", "")
        if "thermostat" in r:
            bad, d, se = off(c["temperature"], r["thermostat"]["temperature_K"], 1.0)
            n[f"{eng}, temperature compared"] += 1
            if bad:
                add("mean temperature", f"{d:+} K, SE {se}")
        if "barostat" in r and "pressure" in c:
            bad, d, se = off(c["pressure"], r["barostat"]["pressure_bar"], 5.0)
            n[f"{eng}, pressure compared"] += 1
            if bad:
                add("mean pressure", f"{d:+} bar, SE {se}")
        tr = o.get("trajectory")
        if tr and tr["file"].endswith(".h5"):
            try:
                with h5py.File(out / tr["file"], "r") as h:
                    names = []
                    h.visit(names.append)
                    st = next(
                        np.asarray(h[x][:200])
                        for x in names
                        if x.endswith("position/step") and h[x].ndim == 1
                    )
                    n[f"{eng}, trajectory opened"] += 1
                    for key, ds in (("velocities", "velocity"), ("forces", "force")):
                        if tr.get(key) and not any(
                            x.endswith(f"/{ds}/value") for x in names
                        ):
                            add(f"{key} asked, not written", "")
                    if len(st) > 1 and set(np.diff(st)) != {tr["every"]}:
                        add(
                            "trajectory interval",
                            [int(x) for x in sorted(set(np.diff(st)))[:4]],
                        )
            except (OSError, StopIteration) as e:
                skipped.append(f"{rel} trajectory: {type(e).__name__}")
print(
    json.dumps(
        {
            "n": n,
            "found": {
                k: {"n": len(v), "runs": sorted(v)} for k, v in sorted(found.items())
            },
            "skipped": sorted(skipped),
        },
        indent=1,
    )
)
