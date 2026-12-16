#!/usr/bin/env python3
"""exo-life phase 3, step 2b: fit the detection-efficiency curve.

Model: P(det | MES) = c * GammaCDF(MES; alpha, scale=beta)
Fit: binomial maximum likelihood on the MES-binned INJ1 recovery counts
(bin centers), GK parent sample only.

Output: data/dr25/efficiency_params.json, figures/fig_det_efficiency.png
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import gamma as gamma_dist

ROOT = Path(__file__).resolve().parent.parent
bins = pd.read_csv(ROOT / "data" / "dr25" / "inj1_mes_bins.csv")
bins = bins[bins.n_inj > 0]
m = 0.5 * (bins.mes_lo + bins.mes_hi).values
n = bins.n_inj.values
k = bins.n_rec.values


def eff(mes, alpha, beta, c):
    return c * gamma_dist.cdf(mes, alpha, scale=beta)


def nll(theta):
    a, b, c = theta
    if a <= 0 or b <= 0 or not (0 < c <= 1):
        return 1e12
    p = np.clip(eff(m, a, b, c), 1e-9, 1 - 1e-9)
    return -(k * np.log(p) + (n - k) * np.log(1 - p)).sum()


best = None
for a0 in (10, 20, 30):
    for b0 in (0.3, 0.5, 1.0):
        r = minimize(nll, x0=[a0, b0, 0.9], method="Nelder-Mead",
                     options={"maxiter": 20000, "xatol": 1e-6, "fatol": 1e-6})
        if best is None or r.fun < best.fun:
            best = r
alpha, beta, c = best.x
print(f"alpha={alpha:.3f}  beta={beta:.4f}  c={c:.4f}  nll={best.fun:.1f}")
print(f"MES at 50% of plateau: {gamma_dist.ppf(0.5, alpha, scale=beta):.2f}")

with open(ROOT / "data" / "dr25" / "efficiency_params.json", "w") as fh:
    json.dump({"alpha": alpha, "beta": beta, "c": c,
               "form": "c * GammaCDF(mes; alpha, scale=beta)",
               "fit": "binomial MLE on INJ1 (GK sample), bins of 0.5 MES"}, fh,
              indent=2)

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
    "grid.color": GRID, "axes.axisbelow": True, "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})
fig, ax = plt.subplots(figsize=(8.5, 4.8))
frac = k / n
err = np.sqrt(frac * (1 - frac) / n)
ax.errorbar(m, frac, yerr=err, fmt="o", ms=4, color=BLUE, lw=0, elinewidth=1,
            label="INJ1 recovery fraction (GK sample)")
mm = np.linspace(0, 25, 400)
ax.plot(mm, eff(mm, alpha, beta, c), color=ORANGE, lw=2,
        label=f"fit: c·GammaCDF  (c={c:.2f}, MES50={gamma_dist.ppf(0.5, alpha, scale=beta):.1f})")
ax.axhline(c, color=INK2, lw=0.8, ls=":")
ax.set_title("Detection efficiency: fraction of injected transits recovered",
             loc="left", fontweight="bold")
ax.set_xlabel("Expected MES")
ax.set_ylabel("P(detected)")
ax.set_ylim(0, 1)
ax.legend(frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig(ROOT / "figures" / "fig_det_efficiency.png", dpi=150)
print("figure written")
