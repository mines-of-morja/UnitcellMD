"""Cost of one dimer at a SAPT level: wall time and peak memory, for planning the dimer sets (AI-2 S2, HPC request).

Two steps:

    # host (numpy): contact dimers from a liquid package -> tools/qm/out/probe/<A>-<B>.xyz
    python3 tools/qm/sapt_cost_probe.py dimers PACKAGE.ucsys --pairs DMC-DMC EC-EC
    # Psi4 image (queue CPU job): one level on one dimer, appends to --out
    bash tools/qm/run_psi4.sh tools/qm/sapt_cost_probe.py run tools/qm/out/probe/DMC-DMC.xyz \
        --level sapt2+(3)dmp2 --threads 16 --memory "40 GB" --out tools/qm/results/sapt_cost_probe.json

Timing only: the geometry is one snapshot contact pair, not a point of a fitting set, and its energy fits nothing.
"""

import argparse
import json
import resource
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dimers(pkg: Path, pairs: list[str], out: Path) -> None:
    import numpy as np

    doc = json.loads((pkg / "system.json").read_text())
    x = np.load(pkg / "positions.npy")
    box = np.diag(np.array(doc["cell_nm"], dtype=float))
    mols, i = {}, 0                       # canonical order: components -> instances -> template atoms
    for comp in doc["components"]:
        atoms = doc["molecule_types"][comp["molecule_type"]]["atoms"]
        for _ in range(comp["count"]):
            r = x[i : i + len(atoms)].copy()
            r = r[0] + (r - r[0]) - box * np.round((r - r[0]) / box)   # whole molecule
            mols.setdefault(comp["molecule_type"], []).append((r, [a["element"] for a in atoms]))
            i += len(atoms)
    out.mkdir(parents=True, exist_ok=True)
    for pair in pairs:
        a, b = pair.split("-")
        best = None
        for ia, (ra, ea) in enumerate(mols[a]):
            ha = ra[[e != "H" for e in ea]]
            for ib, (rb, eb) in enumerate(mols[b]):
                if a == b and ib <= ia:
                    continue
                shift = box * np.round((rb[0] - ra[0]) / box)
                hb = (rb - shift)[[e != "H" for e in eb]]
                d = np.min(np.linalg.norm(ha[:, None] - hb[None], axis=-1))
                if best is None or d < best[0]:
                    best = (d, ra, ea, rb - shift, eb)
        d, ra, ea, rb, eb = best
        lines = ["0 1"] + [f"{e} {p[0]*10:.6f} {p[1]*10:.6f} {p[2]*10:.6f}" for e, p in zip(ea, ra)]
        lines += ["--", "0 1"] + [f"{e} {p[0]*10:.6f} {p[1]*10:.6f} {p[2]*10:.6f}" for e, p in zip(eb, rb)]
        f = out / f"{pair}.xyz"
        f.write_text("\n".join(lines) + "\n")
        print(f, f"closest heavy atoms {d*10:.2f} A, {len(ea)+len(eb)} atoms")


def run(xyz: Path, level: str, threads: int, memory: str, out: Path) -> None:
    sys.path.insert(0, str(HERE))
    import ai1_ladder as lad
    import psi4

    psi4.set_num_threads(threads)
    psi4.set_memory(memory)
    psi4.core.set_output_file(str(out.with_suffix("")) + f"_{xyz.stem}_{level}_{threads}t.out", False)
    dimer = psi4.geometry(xyz.read_text() + "units angstrom\nno_reorient\nno_com\n")
    t0 = time.time()
    res = lad.sapt(dimer, level)
    row = {"dimer": xyz.stem, "atoms": dimer.natom(), "level": level, "threads": threads, "memory_set": memory,
           "nbf": psi4.core.BasisSet.build(dimer, "ORBITAL", res["basis"]).nbf(),
           "wall_s": round(time.time() - t0, 1), "core_h": round((time.time() - t0) * threads / 3600, 2),
           "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2, 2),
           "e_int_kcalmol": res["e_int_kcalmol"], "psi4": psi4.__version__}
    rows = json.loads(out.read_text()) if out.exists() else []
    out.write_text(json.dumps(rows + [row], indent=1) + "\n")
    print(json.dumps(row))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dimers")
    d.add_argument("package", type=Path)
    d.add_argument("--pairs", nargs="+", default=["DMC-DMC", "EC-EC"])
    d.add_argument("--out", type=Path, default=HERE / "out" / "probe")
    r = sub.add_parser("run")
    r.add_argument("xyz", type=Path)
    r.add_argument("--level", default="sapt2+(3)dmp2")
    r.add_argument("--threads", type=int, default=16)
    r.add_argument("--memory", default="40 GB")
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if a.cmd == "dimers":
        dimers(a.package, a.pairs, a.out)
    else:
        run(a.xyz, a.level, a.threads, a.memory, a.out)


if __name__ == "__main__":
    main()
