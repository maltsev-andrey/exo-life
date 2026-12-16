#!/usr/bin/env python3
"""exo-life phase 4: figures from the Drake MC histograms."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"
FIGS = ROOT / "figures"

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
    "grid.color": GRID, "axes.axisbelow": True, "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})

d = np.load(DR25 / "drake_hist_seed42.npz")
res = json.loads((DR25 / "drake_result_seed42.json").read_text())
mids = 0.5 * (d["edges_n"][:-1] + d["edges_n"][1:])
dens = d["hist_n"] / d["hist_n"].sum() / np.diff(d["edges_n"])

# --- fig 1: distribution of N ------------------------------------------------
fig, ax = plt.subplots(figsize=(8.5, 4.8))
sel = (mids >= -36) & (mids <= 12)
ax.fill_between(mids[sel], dens[sel], color=BLUE, alpha=0.75, linewidth=0)
med = res["log10_N_quantiles_5_25_50_75_95"][2]
ax.axvline(med, color=ORANGE, lw=2)
ax.text(med - 0.8, dens[sel].max() * 0.93, f"median ~10$^{{{med:.0f}}}$",
        color=ORANGE, fontweight="bold", ha="right",
        bbox=dict(fc="white", ec="none", alpha=0.85, pad=2))
ax.axvline(0, color=INK, lw=1.2, ls="--")
ax.text(0.6, dens[sel].max() * 0.75, "N = 1\nP(N \u2265 1) = "
        f"{res['p_n_ge_1']:.2f}", color=INK, fontsize=9.5,
        bbox=dict(fc="white", ec="none", alpha=0.85, pad=2))
ax.set_title("Communicative civilizations in the galaxy: a distribution, "
             "not a number", loc="left", fontweight="bold")
ax.set_xlabel("log10 N")
ax.set_ylabel("Probability density")
fig.tight_layout()
fig.savefig(FIGS / "fig_drake_n.png", dpi=150)

# --- fig 2: variance decomposition -------------------------------------------
share = res["variance_share"]
names = {"f_l": "f_l  (life emerges)", "L": "L  (civilization lifetime)",
         "f_i": "f_i  (intelligence)", "f_c": "f_c  (communicates)",
         "R_star": "R*  (star formation)", "eta": "eta  (habitable planets,\nmeasured in phase 3)"}
order = sorted(share, key=share.get)
vals = [share[k] * 100 for k in order]
labels = [names[k] for k in order]
colors = [AQUA if k == "eta" else BLUE for k in order]

fig, ax = plt.subplots(figsize=(8.5, 4.2))
bars = ax.barh(labels, vals, color=colors, height=0.62)
for b, v in zip(bars, vals):
    ax.text(v + 1.2, b.get_y() + b.get_height() / 2, f"{v:.1f}%",
            va="center", color=INK, fontsize=10)
ax.set_title("Where the uncertainty lives: share of variance in log10 N",
             loc="left", fontweight="bold")
ax.set_xlabel("Share of total variance [%]")
ax.set_xlim(0, 100)
ax.grid(axis="y", visible=False)
fig.tight_layout()
fig.savefig(FIGS / "fig_drake_sensitivity.png", dpi=150)
print("figures written:", "fig_drake_n.png,", "fig_drake_sensitivity.png")
