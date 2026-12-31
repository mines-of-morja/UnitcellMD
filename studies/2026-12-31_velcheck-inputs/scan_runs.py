"""Which recorded runs meet the condition of each fixed bug? Reads run.toml, the package's system.json, run.log and engine_commits.txt.

python3 scan_runs.py ROOT [ROOT ...] > scan.json      (Python >= 3.11, standard library; read only)
"""

import collections
import json
import math
import sys
import tomllib
from pathlib import Path


def walk(root, depth=7):
    stack = [(Path(root), 0)]
    while stack:
        d, n = stack.pop()
        try:
            kids = list(d.iterdir())
        except OSError:
            continue
        for k in kids:
            if k.name == "run.toml":
                yield k
            elif (
                n < depth
                and not k.name.startswith((".venv", ".git"))
                and k.suffix not in (".ucsys", ".h5")
            ):
                try:
                    if k.is_dir():
                        stack.append((k, n + 1))
                except OSError:
                    pass


def label(d):
    """study/.../run without anything of this computer's folder layout"""
    p = d.parts
    i = next(
        (i for i, x in enumerate(p) if x.lstrip(".")[:2] == "20" and x.count("-") >= 3),
        len(p) - 2,
    )
    return "/".join(p[i:])


def finite(o):
    if isinstance(o, dict):
        return all(map(finite, o.values()))
    if isinstance(o, list):
        return all(map(finite, o))
    return not isinstance(o, float) or math.isfinite(o)


def main():
    flags, rows, errors, seen = collections.defaultdict(list), [], [], set()
    for root in sys.argv[1:]:
        for t in walk(root):
            real = t.resolve()
            if real in seen:
                continue
            seen.add(real)
            rel = label(t.parent)
            try:
                r = tomllib.loads(t.read_text())
                s = json.loads((t.parent / r["system"] / "system.json").read_text())
            except (OSError, KeyError, ValueError) as e:
                errors.append(f"{rel}: {type(e).__name__}")
                continue
            out = t.parent / r.get("output", {}).get("directory", "out")
            log = "".join(
                p.read_text(errors="replace")
                for p in t.parent.glob("*.log")
                if p.stat().st_size < 5e6
            )
            com = t.parent / "engine_commits.txt"
            pv = r.get("providers", [{}])
            cons = any(m.get("constraints") for m in s["molecule_types"].values())
            th = r.get("thermostat", {}).get("kind")
            cell = s.get("cell_nm")
            skew = bool(cell) and any(
                abs(cell[i][j]) > 1e-12 for i in range(3) for j in range(3) if i != j
            )
            bridge = "ucmd-openmm" in log or "backend openmm" in log
            has_v = (t.parent / r["system"] / "velocities.npy").exists()
            f = {
                "engine#13/#14 emergency checkpoint present": any(
                    out.glob("*emergency*")
                )
                if out.is_dir()
                else False,
                "engine#15 partially periodic": len(set(s.get("periodicity", [True])))
                > 1,
                "engine#16 ewald setting out of range": any(
                    p.get("ewald_alpha_per_nm", 1) <= 0
                    or p.get("ewald_tolerance", 1e-5) >= 0.5
                    for p in pv
                ),
                "engine#17 velocities from the package": "velocities" not in r
                and has_v,
                "engine#17 langevin without removal": th == "langevin"
                and not r.get("momentum", {}).get("remove_com_every"),
                "engine#18 NaN in the log": " nan" in log.lower(),
                "engine#19/#20 more than one provider": len(pv) > 1,
                "engine#21/#28 constraints": cons,
                "engine#28 constraints with NHC or CSVR": cons
                and th in ("nose-hoover-chain", "csvr"),
                "engine#22 ewald in a skewed cell": skew
                and any(p.get("coulomb") == "ewald" for p in pv),
                "engine#24 non-finite setting": not finite(r),
                "restarted (condition of #25, #27, analysis#26)": "(restart)" in log
                or "restart" in log.lower(),
                "barostat other than the one run (c-rescale on OpenMM)": bridge
                and "barostat" in r,
            }
            for k, v in f.items():
                if v:
                    flags[k].append(rel)
            rows.append(
                (
                    rel,
                    com.read_text().split()[0][:7]
                    if com.exists() and com.read_text().split()
                    else "?",
                    bridge,
                    th,
                )
            )
    print(
        json.dumps(
            {
                "n_runs": len(rows),
                "n_unreadable": len(errors),
                "unreadable": errors,
                "commits": collections.Counter(
                    f"{c} {'openmm' if b else 'other'}" for _, c, b, _ in rows
                ).most_common(),
                "flags": {
                    k: {"n": len(v), "runs": sorted(v)[:60]} for k, v in flags.items()
                },
            },
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
