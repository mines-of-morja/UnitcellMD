"""Plot g(r) of the argon validation runs (ucmd vs OpenMM) with analyze.py's own rdf().

usage (from the workspace root, after ucmd-engine/validation/argon/run.sh):
    ucmd-builder/.venv/bin/python docs/img/argon_gr.py ucmd-engine/validation/argon docs/img/argon-gr.png
"""

import sys
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

argon = Path(sys.argv[1])
sys.path.insert(0, str(argon))
from analyze import rdf

out = argon / "out"
with h5py.File(out / "production" / "trajectory.h5", "r") as f:
    frames_u = f["particles/all/position/value"][()]
    box = float(f["particles/all/box/edges/value"][0, 0, 0])
frames_o = np.load(out / "openmm.npz")["frames"]
r, g_u = rdf(frames_u[::2], box)
_, g_o = rdf(frames_o[::2], box)
print("max|dg|", np.abs(g_u - g_o).max(), "peak", r[g_u.argmax()], r[g_o.argmax()])

BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.edgecolor": INK2,
        "axes.labelcolor": INK,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "text.color": INK,
    }
)
fig, (ax, axd) = plt.subplots(
    2, 1, figsize=(7, 4.6), sharex=True, gridspec_kw={"height_ratios": [3, 1], "hspace": 0.08}
)
ax.plot(r, g_u, color=BLUE, lw=2, label="ucmd")
ax.plot(r, g_o, color=ORANGE, lw=2, ls=(0, (4, 2)), label="OpenMM 8.6.1")
ax.set_ylabel("g(r)")
ax.legend(frameon=False, loc="upper right")
ax.annotate(
    "ucmd and OpenMM overlap",
    xy=(r[g_u.argmax()], g_u.max()),
    xytext=(0.47, 2.6),
    color=INK2,
    arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.8},
)
ax.set_title(
    "Liquid argon, 864 atoms, 94.4 K: 100 ps NVE from the same state",
    loc="left",
    fontsize=10.5,
    color=INK,
)
axd.plot(r, g_u - g_o, color=INK2, lw=1.2)
axd.axhline(0, color=INK2, lw=0.6)
axd.set_ylabel("Δg")
axd.set_xlabel("r (nm)")
for a in (ax, axd):
    a.grid(color=GRID, lw=0.6)
    a.spines[["top", "right"]].set_visible(False)
ax.set_xlim(0.25, r[-1])
fig.savefig(sys.argv[2], dpi=150, bbox_inches="tight", facecolor="white")
