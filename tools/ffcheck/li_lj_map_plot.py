"""Plot of the A0.1 Li⁺ (σ, ε) map written by li_lj_map.py (needs matplotlib, e.g. ucmd-builder/.venv).

    ucmd-builder/.venv/bin/python tools/ffcheck/li_lj_map_plot.py \\
        tools/ffcheck/results/li_lj_map_DATE.json tools/ffcheck/results/li_lj_map_DATE.png

One row per Li⁺ charge. Left: Li–O (EC, carbonyl) over the plane, with the band
1.76 ± 0.02 Å as contours and the two cited Li⁺ sets. Middle: E_bind(EC) − E_bind(EMC) over the
plane, the same band. Right: EC − EMC and EC − DMC along the band (at the σ where Li–O(EC) =
1.76 Å), against our MP2/aug-cc-pVTZ values (tools/ffcheck/README.md).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

# MP2/aug-cc-pVTZ, ours (tools/ffcheck/README.md, tools/qm): kcal/mol
QM_DIFF = {"EC-EMC": -6.24, "EC-DMC": -6.89}

INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
SERIES = {"EC-EMC": "#257de0", "EC-DMC": "#f47230"}  # categorical slots 1, 2
SEQ = LinearSegmentedColormap.from_list(
    "blue", ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
DIV = LinearSegmentedColormap.from_list(
    "blue-gray-red", ["#1757ac", "#6aabf1", "#efefef", "#f08d8e", "#b72a2b"])


def edges_lin(x: np.ndarray) -> np.ndarray:
    d = np.diff(x)
    return np.concatenate([[x[0] - d[0] / 2], x[:-1] + d / 2, [x[-1] + d[-1] / 2]])


def edges_log(x: np.ndarray) -> np.ndarray:
    return np.exp(edges_lin(np.log(x)))


def plane(points: list[dict], q: float, solvent: str, key: str, sig, eps) -> np.ndarray:
    z = np.full((len(eps), len(sig)), np.nan)
    for p in points:
        if p["q_li_e"] == q and p["solvent"] == solvent and p["sigma_nm"] is not None:
            z[eps.index(p["epsilon_kjmol"]), sig.index(p["sigma_nm"])] = p[key]
    return z


def style(ax) -> None:
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=8)


def main() -> None:
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    d = json.loads(src.read_text(encoding="utf-8"))
    cols = d["points"]["columns"]
    d["points"] = [dict(zip(cols, r, strict=True)) for r in d["points"]["rows"]]
    sig, eps = d["grid"]["sigma_nm"], d["grid"]["epsilon_kjmol"]
    cited = d["cited_li_lj"]
    target, half = d["target_li_o_nm"], d["band_half_width_nm"]
    sx, ex = edges_lin(np.array(sig)), edges_log(np.array(eps))
    S, E = np.meshgrid(sig, eps)
    qs = d["grid"]["q_li_e"]
    diffs = [plane(d["points"], q, "EC", "e_bind_kcalmol", sig, eps)
             - plane(d["points"], q, "EMC", "e_bind_kcalmol", sig, eps) for q in qs]
    lim = max(float(np.nanmax(np.abs(x))) for x in diffs)
    fig, axes = plt.subplots(len(qs), 3, figsize=(13.5, 4.1 * len(qs)), constrained_layout=True)
    for row, q in enumerate(qs):
        lio = plane(d["points"], q, "EC", "li_o_nm", sig, eps) * 10.0  # Å for display
        a, b, c = axes[row]
        m = a.pcolormesh(sx, ex, lio, cmap=SEQ, shading="flat")
        b_m = b.pcolormesh(sx, ex, diffs[row], cmap=DIV, shading="flat",
                           norm=TwoSlopeNorm(0.0, -lim, lim))
        for ax in (a, b):
            ax.contour(S, E, lio, levels=[10 * (target - half), 10 * target,
                                               10 * (target + half)],
                            colors=INK, linewidths=[0.8, 1.6, 0.8], linestyles=["--", "-", "--"])
            ax.set_yscale("log")
            ax.set_xlabel("Li⁺ σ (nm)", color=INK, fontsize=9)
            ax.set_ylabel("Li⁺ ε (kJ/mol)", color=INK, fontsize=9)
            for (name, v), marker in zip(cited.items(), ("o", "s"), strict=True):
                ax.plot(v["sigma_nm"], v["epsilon_kjmol"], marker, ms=8, mfc="white", mec=INK,
                        mew=1.5)
                ax.annotate(name.split(" (")[0], (v["sigma_nm"], v["epsilon_kjmol"]),
                            xytext=(6, 6), textcoords="offset points", fontsize=8, color=INK)
            style(ax)
        a.set_title(f"q_Li = {q}: Li–O (EC), Å; lines 1.74, 1.76, 1.78", fontsize=10, color=INK, loc="left")
        b.set_title(f"q_Li = {q}: EC − EMC, kcal/mol (< 0: EC binds more)",
                    fontsize=10, color=INK,
                    loc="left")
        fig.colorbar(m, ax=a, shrink=0.9).ax.tick_params(labelsize=8, colors=INK2)
        fig.colorbar(b_m, ax=b, shrink=0.9).ax.tick_params(labelsize=8, colors=INK2)
        band = [r for r in d["band"][str(q)] if r["sigma_at_target_nm"] is not None]
        x = [r["epsilon_kjmol"] for r in band]
        for key, color in SERIES.items():
            c.plot(x, [r["difference_kcalmol"][key] for r in band], "-o", color=color, lw=2,
                   ms=4, label=f"{key.replace('-', ' − ')}, force field on the band")
            c.axhline(QM_DIFF[key], color=color, lw=1.2, ls="--",
                      label=f"{key.replace('-', ' − ')}, MP2/aug-cc-pVTZ")
        c.axhline(0.0, color=INK2, lw=0.8)
        c.set_xscale("log")
        c.set_ylim(-7.5, 1.0)
        c.grid(axis="y", color=GRID, lw=0.6)
        c.set_xlabel("Li⁺ ε (kJ/mol), σ on the 1.76 Å line", color=INK, fontsize=9)
        c.set_ylabel("ΔE_bind (kcal/mol)", color=INK, fontsize=9)
        c.set_title(f"q_Li = {q}: along the 1.76 Å line", fontsize=10, color=INK,
                    loc="left")
        c.legend(fontsize=7, frameon=False, labelcolor=INK, loc="center right")
        style(c)
    fig.savefig(dst, dpi=110, facecolor="white")
    print(f"wrote {dst}", file=sys.stderr)


if __name__ == "__main__":
    main()
