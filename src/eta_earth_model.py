#!/usr/bin/env python3
"""exo-life phase 3, step 4: hierarchical Bayesian occurrence model.

Likelihood per grid cell:  N_c ~ Poisson(f_c * eta_c)
  N_c   = planet candidates (koi_score >= 0.9) on the GK sample in the cell
  eta_c = effective star-trials from completeness.py
  f_c   = planets per star per cell (the occurrence rate we infer)

Partial pooling:  ln f_c ~ Normal(mu, sigma),
  mu ~ Normal(ln 0.03, 3), sigma ~ HalfNormal(2)

eta-Earth (this project's definition, grid-aligned):
  sum of f_c over R in [0.71, 1.41] R_E, P in [232, 500] d.
Cells with eta ~ 0 are prior-dominated; reported explicitly.

Output: data/dr25/eta_earth_posterior.csv, figures/fig_eta_earth.png
"""

from pathlib import Path

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymc as pm

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"
SCORE_MIN = 0.9

grid = pd.read_csv(DR25 / "completeness_grid.csv")
koi = pd.read_csv(DR25 / "koi_sample.csv")
koi = koi[koi.koi_score >= SCORE_MIN]

# bin candidates onto the grid
p_edges = np.r_[grid[grid.ir == 0].p_lo.values, grid.p_hi.max()]
r_edges = np.r_[grid[grid.ip == 0].r_lo.values, grid.r_hi.max()]
ipl = np.digitize(koi.koi_period, p_edges) - 1
irl = np.digitize(koi.koi_prad, r_edges) - 1
ok = (ipl >= 0) & (ipl < 6) & (irl >= 0) & (irl < 6)
counts = np.zeros((6, 6), dtype=int)
for i, r in zip(ipl[ok], irl[ok]):
    counts[r, i] += 1
grid["n_obs"] = [counts[r.ir, r.ip] for r in grid.itertuples()]
print(f"candidates binned: {counts.sum()} (score >= {SCORE_MIN})")
print("counts, rows=R (top=big), cols=P:")
print(np.flipud(counts))

eta = grid.eta.values
n_obs = grid.n_obs.values

with pm.Model() as model:
    mu = pm.Normal("mu", np.log(0.03), 3.0)
    sigma = pm.HalfNormal("sigma", 2.0)
    z = pm.Normal("z", 0.0, 1.0, shape=len(grid))
    ln_f = pm.Deterministic("ln_f", mu + sigma * z)
    f = pm.Deterministic("f", pm.math.exp(ln_f))
    pm.Poisson("N", f * eta + 1e-10, observed=n_obs)

    box = ((grid.r_lo.round(2).isin([0.71, 1.00]))
           & (grid.p_lo.round(0).isin([232, 341]))).values
    pm.Deterministic("eta_earth", pm.math.sum(f[box]))
    pm.Deterministic("f_total", pm.math.sum(f))

    idata = pm.sample(1500, tune=1500, chains=4, cores=2,
                      target_accept=0.97, random_seed=42,
                      progressbar=False)

_vars = ["mu", "sigma", "eta_earth", "f_total"]
try:
    summ = az.summary(idata, var_names=_vars, ci_prob=0.68)
except TypeError:  # older arviz spells it hdi_prob
    summ = az.summary(idata, var_names=_vars, hdi_prob=0.68)
print(summ.to_string())
rhat_max = float(az.summary(idata, var_names=["mu", "sigma", "ln_f"]).r_hat.max())
print(f"max R-hat (mu, sigma, ln_f): {rhat_max:.4f}")

ee = idata.posterior["eta_earth"].values.ravel()
ft = idata.posterior["f_total"].values.ravel()
q = np.percentile(ee, [16, 50, 84])
print(f"\neta-Earth (R 0.71-1.41 Re, P 232-500 d, GK dwarfs):")
print(f"  median {q[1]:.3f}, 68% CI [{q[0]:.3f}, {q[2]:.3f}] planets per star")
print(f"box cells (eta, n_obs): {[(round(e,1), int(n)) for e, n in zip(eta[box], n_obs[box])]}")
qt = np.percentile(ft, [16, 50, 84])
print(f"total occurrence P 50-500 d, R 0.5-4 Re: "
      f"{qt[1]:.2f} [{qt[0]:.2f}, {qt[2]:.2f}] planets per star")

pd.DataFrame({"eta_earth": ee, "f_total": ft}).to_csv(
    DR25 / "eta_earth_posterior.csv", index=False)

# figure: posterior of eta-Earth
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID_C, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
    "grid.color": GRID_C, "axes.axisbelow": True, "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})
fig, ax = plt.subplots(figsize=(8.5, 4.8))
ax.hist(ee, bins=80, range=(0, np.percentile(ee, 99.5)), color=BLUE,
        alpha=0.85, density=True)
ax.axvline(q[1], color=ORANGE, lw=2, label=f"median {q[1]:.2f}")
ax.axvspan(q[0], q[2], color=ORANGE, alpha=0.12,
           label=f"68% CI [{q[0]:.2f}, {q[2]:.2f}]")
ax.set_title("eta-Earth posterior: rocky planets per GK star "
             "(R 0.71-1.41 R$_\\oplus$, P 232-500 d)", loc="left",
             fontweight="bold")
ax.set_xlabel("Planets per star")
ax.set_ylabel("Posterior density")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(ROOT / "figures" / "fig_eta_earth.png", dpi=150)
print("figure written")
