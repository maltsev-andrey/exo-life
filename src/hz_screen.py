#!/usr/bin/env python3
"""exo-life phase 2: habitable zone screen + ESI.

HZ boundaries: Kopparapu et al. 2013/2014 analytic fits,
  S_eff = S_sun + a*T + b*T^2 + c*T^3 + d*T^4,  T = Teff - 5780 K
Coefficients verified against the author's reference implementation:
  https://personal.ems.psu.edu/~jfk4/ruk15/planets/hzcalc.py
Valid Teff range 2600-7200 K; cooler/hotter stars are clipped and flagged.

Output: data/hz_candidates.csv (rocky planets in the optimistic HZ, ESI-ranked)
        figures/fig_hz_screen.png
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "pscomppars_raw.csv"
OUT = ROOT / "data" / "hz_candidates.csv"
FIGS = ROOT / "figures"

ROCKY_RADE_MAX = 1.8   # R_Earth, radius cutoff for "rocky"
TEFF_LO, TEFF_HI = 2600.0, 7200.0

# limit: (S_effSun, a, b, c, d)  [Kopparapu 2013/2014, 1 M_Earth]
KOPPARAPU = {
    "recent_venus":      (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
    "runaway_greenhouse": (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
    "max_greenhouse":    (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
    "early_mars":        (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
}


def s_eff(limit: str, teff) -> np.ndarray:
    s0, a, b, c, d = KOPPARAPU[limit]
    t = np.asarray(teff, dtype=float) - 5780.0
    return s0 + a * t + b * t**2 + c * t**3 + d * t**4


def main() -> None:
    df = pd.read_csv(DATA)

    # insolation: archive value, else from luminosity + semi-major axis
    insol = df.pl_insol.where(df.pl_insol > 0)
    derived = 10.0 ** df.st_lum / df.pl_orbsmax**2
    df["insol_used"] = insol.fillna(derived)
    df["insol_source"] = np.where(insol.notna(), "archive",
                                  np.where(derived.notna(), "derived", "none"))

    # Teff clipped into the validity range of the Kopparapu fits
    df["teff_clipped"] = (df.st_teff < TEFF_LO) | (df.st_teff > TEFF_HI)
    teff = df.st_teff.clip(TEFF_LO, TEFF_HI)

    for lim in KOPPARAPU:
        df[f"s_{lim}"] = s_eff(lim, teff)

    s = df.insol_used
    ok = s.notna() & df.st_teff.notna()
    df["in_hz_conservative"] = ok & (s <= df.s_runaway_greenhouse) & (s >= df.s_max_greenhouse)
    df["in_hz_optimistic"] = ok & (s <= df.s_recent_venus) & (s >= df.s_early_mars)
    df["rocky"] = df.pl_rade <= ROCKY_RADE_MAX

    # simplified two-parameter ESI (radius + insolation), each term in [0,1]
    r = df.pl_rade
    df["esi"] = np.sqrt((1 - ((r - 1) / (r + 1)).abs())
                        * (1 - ((s - 1) / (s + 1)).abs()))

    print(f"screened: {ok.sum()} of {len(df)} planets "
          f"(no insolation or Teff: {(~ok).sum()})")
    print(f"teff clipped (outside {TEFF_LO:.0f}-{TEFF_HI:.0f} K): "
          f"{(df.teff_clipped & ok).sum()}")
    print(f"in HZ optimistic:              {df.in_hz_optimistic.sum()}")
    print(f"in HZ conservative:            {df.in_hz_conservative.sum()}")
    print(f"rocky (R <= {ROCKY_RADE_MAX}):            {df.rocky.sum()}")
    print(f"rocky & HZ optimistic:         {(df.rocky & df.in_hz_optimistic).sum()}")
    print(f"rocky & HZ conservative:       {(df.rocky & df.in_hz_conservative).sum()}")

    cand = (df[df.rocky & df.in_hz_optimistic]
            .sort_values("esi", ascending=False)
            [["pl_name", "hostname", "pl_rade", "pl_bmasse", "insol_used",
              "insol_source", "st_teff", "teff_clipped", "sy_dist",
              "in_hz_conservative", "esi", "discoverymethod", "disc_year"]])
    cand.to_csv(OUT, index=False)
    print(f"\nwrote {OUT} ({len(cand)} candidates)")

    print("\n--- top 15 by ESI ---")
    print(cand.head(15).to_string(index=False,
          formatters={"esi": "{:.3f}".format, "insol_used": "{:.2f}".format}))

    print("\n--- sanity: known HZ planets flagged? ---")
    for p in ["TRAPPIST-1 e", "Proxima Cen b", "Kepler-442 b",
              "Kepler-186 f", "TOI-700 d"]:
        row = df[df.pl_name == p]
        if len(row):
            r0 = row.iloc[0]
            print(f"{p:15s} opt={bool(r0.in_hz_optimistic)} "
                  f"cons={bool(r0.in_hz_conservative)} rocky={bool(r0.rocky)} "
                  f"esi={r0.esi:.3f} clipped={bool(r0.teff_clipped)}")
        else:
            print(f"{p:15s} NOT FOUND")

    make_figure(df)


def make_figure(df: pd.DataFrame) -> None:
    BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
    INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white",
        "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
        "xtick.color": INK2, "ytick.color": INK2,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
        "axes.axisbelow": True, "font.size": 11,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(figsize=(8.5, 5.6))
    tgrid = np.linspace(TEFF_LO, TEFF_HI, 200)
    rv, rg = s_eff("recent_venus", tgrid), s_eff("runaway_greenhouse", tgrid)
    mg, em = s_eff("max_greenhouse", tgrid), s_eff("early_mars", tgrid)
    from matplotlib.patches import Patch
    ax.fill_betweenx(tgrid, rv, em, color=AQUA, alpha=0.10, zorder=0)
    ax.fill_betweenx(tgrid, rg, mg, color=AQUA, alpha=0.18, zorder=0)
    band_handles = [Patch(facecolor=AQUA, alpha=0.28, label="Optimistic HZ"),
                    Patch(facecolor=AQUA, alpha=0.55, label="Conservative HZ")]

    rocky = df[df.rocky & df.insol_used.notna() & df.st_teff.notna()]
    cand = rocky[rocky.in_hz_optimistic]
    ax.scatter(rocky.insol_used, rocky.st_teff, s=8, color=BLUE, alpha=0.3,
               linewidths=0, label=f"Rocky (R ≤ 1.8 R$_\\oplus$), n={len(rocky)}")
    ax.scatter(cand.insol_used, cand.st_teff, s=26, color=ORANGE, zorder=5,
               edgecolors="white", linewidths=0.8,
               label=f"Rocky in optimistic HZ, n={len(cand)}")
    ax.scatter([1.0], [5780.0], marker="*", s=170, color=INK, zorder=6)
    ax.annotate("Earth", (1.0, 5780), textcoords="offset points",
                xytext=(7, 4), color=INK, fontweight="bold", fontsize=9)
    ax.set_xscale("log")
    ax.set_xlim(30, 0.03)  # hot on the left, cold on the right
    ax.set_ylim(2400, 7400)
    ax.set_title("Rocky planets against the Kopparapu habitable zone",
                 loc="left", fontweight="bold")
    ax.set_xlabel("Insolation [S$_\\oplus$], log (hotter ← → colder)")
    ax.set_ylabel("Host star T$_{eff}$ [K]")
    handles, _ = ax.get_legend_handles_labels()
    leg = ax.legend(handles=handles + band_handles, frameon=False,
                    loc="upper left")
    for h, lbl in zip(leg.legend_handles, [h.get_label() for h in handles]):
        h.set_alpha(1)
    fig.tight_layout()
    fig.savefig(FIGS / "fig_hz_screen.png", dpi=150)
    print("figure written: fig_hz_screen.png")


if __name__ == "__main__":
    main()
