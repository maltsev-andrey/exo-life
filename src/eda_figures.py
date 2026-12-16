#!/usr/bin/env python3
"""exo-life phase 1: EDA figures for README/report (light mode, static PNG)."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent.parent / "data" / "pscomppars_raw.csv"
FIGS = Path(__file__).resolve().parent.parent / "figures"
FIGS.mkdir(exist_ok=True)

# palette (validated defaults, light mode)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2 = "#191919", "#666666"
GRID, AXIS = "#e7e7e7", "#c2c2c2"

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.axisbelow": True, "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})

df = pd.read_csv(DATA)
method3 = df.discoverymethod.where(
    df.discoverymethod.isin(["Transit", "Radial Velocity"]), "Other")
COLORS = {"Transit": BLUE, "Radial Velocity": ORANGE, "Other": AQUA}

# --- fig 1: discoveries per year, stacked by method ---------------------------
fig, ax = plt.subplots(figsize=(8.5, 4.6))
years = np.arange(int(df.disc_year.min()), int(df.disc_year.max()) + 1)
bottom = np.zeros(len(years))
for m in ["Transit", "Radial Velocity", "Other"]:
    counts = (df[method3 == m].disc_year.value_counts()
              .reindex(years, fill_value=0).values)
    ax.bar(years, counts, bottom=bottom, color=COLORS[m], label=m,
           width=0.8, edgecolor="white", linewidth=1)
    bottom += counts
ax.set_title("Confirmed exoplanet discoveries per year, by method", loc="left",
             fontweight="bold")
ax.set_xlabel("Discovery year")
ax.set_ylabel("Planets")
ax.legend(frameon=False, loc="upper left")
ax.grid(axis="x", visible=False)
fig.tight_layout()
fig.savefig(FIGS / "fig_discoveries_per_year.png", dpi=150)

# --- fig 2: radius vs orbital period, by method -------------------------------
fig, ax = plt.subplots(figsize=(8.5, 5.2))
m2 = method3[df.pl_orbper.notna() & df.pl_rade.notna()]
d2 = df.loc[m2.index]
for m in ["Transit", "Radial Velocity", "Other"]:
    sel = d2[m2 == m]
    ax.scatter(sel.pl_orbper, sel.pl_rade, s=9, color=COLORS[m], label=m,
               alpha=0.45, linewidths=0)
ax.scatter([365.25], [1.0], marker="*", s=160, color=INK, zorder=5)
ax.annotate("Earth", (365.25, 1.0), textcoords="offset points",
            xytext=(8, -2), color=INK, fontweight="bold")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_title("The detected population is biased: large planets, short orbits",
             loc="left", fontweight="bold")
ax.set_xlabel("Orbital period [days], log")
ax.set_ylabel("Planet radius [R$_\\oplus$], log")
leg = ax.legend(frameon=False, loc="upper right", markerscale=2.5)
for h in leg.legend_handles:
    h.set_alpha(1)
fig.tight_layout()
fig.savefig(FIGS / "fig_radius_period.png", dpi=150)

# --- fig 3: insolation vs radius, HZ preview band -----------------------------
fig, ax = plt.subplots(figsize=(8.5, 5.2))
d3 = df[(df.pl_insol > 0) & df.pl_rade.notna()]
ax.scatter(d3.pl_insol, d3.pl_rade, s=9, color=BLUE, alpha=0.35, linewidths=0,
           label="Confirmed planets")
# Illustrative HZ band (optimistic, Sun-like; proper Kopparapu Teff-dependent
# boundaries come in phase 2)
ax.axvspan(0.25, 1.5, color=AQUA, alpha=0.12, zorder=0)
ax.axhline(1.8, color=INK2, linewidth=1, linestyle="--")
ax.text(0.985, 2.0, "rocky cutoff 1.8 R$_\\oplus$", color=INK2, fontsize=9,
        ha="right", transform=ax.get_yaxis_transform())
ax.text(0.62, 60, "HZ band\n(preview)", color="#00705a", fontsize=9,
        ha="center")
known = {"TRAPPIST-1 e": (8, -13), "Proxima Cen b": (8, 4),
         "Kepler-442 b": (6, 10), "Kepler-186 f": (8, 9), "TOI-700 d": (-80, -3)}
for name, off in known.items():
    row = df[df.pl_name == name].iloc[0]
    ax.scatter(row.pl_insol, row.pl_rade, s=28, color=ORANGE, zorder=5,
               edgecolors="white", linewidths=1)
    ax.annotate(name, (row.pl_insol, row.pl_rade), textcoords="offset points",
                xytext=off, color=INK, fontsize=8.5)
ax.scatter([1.0], [1.0], marker="*", s=160, color=INK, zorder=5)
ax.annotate("Earth", (1.0, 1.0), textcoords="offset points", xytext=(-44, -4),
            color=INK, fontweight="bold", fontsize=9)
ax.set_xscale("log")
ax.set_yscale("log")
ax.invert_xaxis()  # hot on the left, cold on the right
ax.set_title("Habitable-zone preview: small planets at Earth-like insolation",
             loc="left", fontweight="bold")
ax.set_xlabel("Insolation [S$_\\oplus$], log (hotter ← → colder)")
ax.set_ylabel("Planet radius [R$_\\oplus$], log")
fig.tight_layout()
fig.savefig(FIGS / "fig_insol_radius.png", dpi=150)

print("figures written:", *[p.name for p in sorted(FIGS.glob('*.png'))])
