"""E5: model modes against QM modes (same molecule, isolated), assigned by the overlap of the mass-weighted eigenvectors.

qm_compare.py b_modes.json a_modes.json QM_DIR OUT.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


def main() -> int:
    b = json.loads(Path(sys.argv[1]).read_text())["species"]
    a = json.loads(Path(sys.argv[2]).read_text())["molecules"]
    res = {}
    for f in sorted(Path(sys.argv[3]).glob("qm_*.json")):
        sp = f.stem[3:]
        q = json.loads(f.read_text())
        m = np.array(b[sp]["masses"])
        x, xq = np.array(a[sp]["x_A"]), np.array(q["x_A"])
        x, xq = x - m @ x / m.sum(), xq - m @ xq / m.sum()
        u, _, vt = np.linalg.svd((xq * m[:, None]).T @ x)
        r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
        vq = (np.array(q["q_mw"]).reshape(-1, len(m), 3) @ r).reshape(-1, 3 * len(m))
        vq /= np.linalg.norm(vq, axis=1)[:, None]
        nu, v = np.array(a[sp]["nu_cm1"])[6:], np.array(a[sp]["vectors"])[6:]
        o = (v @ vq.T) ** 2  # (model, QM)
        rows = []
        for k, n in enumerate(q["nu_cm1"]):
            j = int(o[:, k].argmax())
            mean = float((o[:, k] * nu**2).sum() ** 0.5)  # model frequency along the QM mode
            rows.append([round(n, 1), round(float(nu[j]), 1), round(float(o[j, k]), 2), round(mean, 1), round(mean / n, 3)])
        res[sp] = rows
        print(sp, "QM | closest model mode (overlap) | model along the QM mode, ratio")
        print("  ", "  ".join(f"{n:.0f}|{c:.0f}({w:.2f})|{p:.0f} {t:.2f}" for n, c, w, p, t in rows))
    Path(sys.argv[4]).write_text(json.dumps(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
