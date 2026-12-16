#!/usr/bin/env python3
"""exo-life phase 3, step 3: per-cell search completeness for the GK sample.

For each grid cell (log P x log R, evaluated at cell centers) and each star:
  eta_cell = sum_stars  p_geo(star) * p_det(star)
where
  p_geo = R_star * R_sun / a            (circular orbits)
  p_det = eff(MES) if N_transit >= 3 else 0
  MES   = (depth / CDPP_dur) * sqrt(N_transit)
  depth = (Rp / R_star)^2               (no limb-darkening factor; documented)
  t_dur = 13 h * (P/yr)^(1/3) * rho^(-1/3), CDPP at nearest pulse duration
  N_tr  = dataspan * dutycycle / P

Simplifications (documented in the wiki): cell-center evaluation, no window
function beyond the N_tr >= 3 cut, no reliability correction (score cut
serves as proxy), circular orbits.

Output: data/dr25/completeness_grid.csv
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gamma as gamma_dist

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"

P_EDGES = np.geomspace(50.0, 500.0, 7)       # 6 log-P bins
R_EDGES = np.geomspace(0.5, 4.0, 7)          # 6 log-R bins (0.5 .. 4 R_E)
CDPP_DUR = np.array([1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0,
                     7.5, 9.0, 10.5, 12.0, 12.5, 15.0])
CDPP_COLS = ["rrmscdpp01p5", "rrmscdpp02p0", "rrmscdpp02p5", "rrmscdpp03p0",
             "rrmscdpp03p5", "rrmscdpp04p5", "rrmscdpp05p0", "rrmscdpp06p0",
             "rrmscdpp07p5", "rrmscdpp09p0", "rrmscdpp10p5", "rrmscdpp12p0",
             "rrmscdpp12p5", "rrmscdpp15p0"]
RSUN_AU = 0.00465047
RE_RSUN = 0.009168

par = json.loads((DR25 / "efficiency_params.json").read_text())
ALPHA, BETA, C = par["alpha"], par["beta"], par["c"]

gk = pd.read_parquet(DR25 / "stellar_gk.parquet")
gk = gk.dropna(subset=["mass", "radius", "dataspan", "dutycycle"])
gk = gk[(gk.mass > 0) & (gk.radius > 0)]
print(f"stars with full parameters: {len(gk)}")

mass = gk.mass.values
rstar = gk.radius.values
span = gk.dataspan.values
duty = gk.dutycycle.values
cdpp = gk[CDPP_COLS].values  # ppm, (n_star, 14)
rho = mass / rstar**3        # solar units

p_cent = np.sqrt(P_EDGES[:-1] * P_EDGES[1:])
r_cent = np.sqrt(R_EDGES[:-1] * R_EDGES[1:])

rows = []
for ip, P in enumerate(p_cent):
    a = (mass * (P / 365.25) ** 2) ** (1 / 3)          # AU
    p_geo = np.clip(rstar * RSUN_AU / a, 0, 1)
    n_tr = span * duty / P
    t_dur = 13.0 * (P / 365.25) ** (1 / 3) * rho ** (-1 / 3)  # hours
    idx = np.abs(CDPP_DUR[None, :] - t_dur[:, None]).argmin(axis=1)
    cdpp_dur = cdpp[np.arange(len(gk)), idx]
    for ir, R in enumerate(r_cent):
        depth_ppm = 1e6 * (R * RE_RSUN / rstar) ** 2
        mes = depth_ppm / cdpp_dur * np.sqrt(np.maximum(n_tr, 0))
        p_det = C * gamma_dist.cdf(mes, ALPHA, scale=BETA)
        p_det[n_tr < 3] = 0.0
        eta = float((p_geo * p_det).sum())
        rows.append({"ip": ip, "ir": ir,
                     "p_lo": P_EDGES[ip], "p_hi": P_EDGES[ip + 1],
                     "r_lo": R_EDGES[ir], "r_hi": R_EDGES[ir + 1],
                     "p_c": P, "r_c": R, "eta": eta})

grid = pd.DataFrame(rows)
grid.to_csv(DR25 / "completeness_grid.csv", index=False)
print("eta (effective star-trials) per cell, rows=R bins (top=big), cols=P bins:")
piv = grid.pivot(index="ir", columns="ip", values="eta").iloc[::-1]
piv.index = [f"{R_EDGES[i]:.2f}-{R_EDGES[i+1]:.2f}" for i in piv.index]
piv.columns = [f"{P_EDGES[i]:.0f}-{P_EDGES[i+1]:.0f}" for i in piv.columns]
print(piv.round(0).to_string())
