#!/usr/bin/env python3
"""exo-life v1.1: sensitivity of eta-Earth to modeling choices.

Variants over two axes the v1.0 result depends on:
  pooling:  partial (HalfNormal sigma prior), none (independent cells),
            strong (tight sigma prior)
  catalog:  score >= 0.9 (v1.0), score >= 0.5, all candidates,
            reliability-corrected (FP offset from INV/SCR; added when
            invscr_effectiveness.csv is present)

Output: data/dr25/sensitivity_results.json, console table.
Figure comes from src/sensitivity_figure.py once all variants are in.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pymc as pm

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"

grid = pd.read_csv(DR25 / "completeness_grid.csv")
koi = pd.read_csv(DR25 / "koi_sample.csv")
p_edges = np.r_[grid[grid.ir == 0].p_lo.values, grid.p_hi.max()]
r_edges = np.r_[grid[grid.ip == 0].r_lo.values, grid.r_hi.max()]
eta = grid.eta.values
box = ((grid.r_lo.round(2).isin([0.71, 1.00]))
       & (grid.p_lo.round(0).isin([232, 341]))).values


def bin_counts(score_min: float) -> np.ndarray:
    k = koi[koi.koi_score >= score_min] if score_min > 0 else koi
    ip = np.digitize(k.koi_period, p_edges) - 1
    ir = np.digitize(k.koi_prad, r_edges) - 1
    ok = (ip >= 0) & (ip < 6) & (ir >= 0) & (ir < 6)
    c = np.zeros((6, 6), dtype=int)
    for i, r in zip(ip[ok], ir[ok]):
        c[r, i] += 1
    return np.array([c[row.ir, row.ip] for row in grid.itertuples()])


def run(label, n_obs, sigma_prior=2.0, independent=False, fp_offset=None):
    with pm.Model():
        if independent:
            ln_f = pm.Normal("ln_f", np.log(0.03), 3.0, shape=len(grid))
        else:
            mu = pm.Normal("mu", np.log(0.03), 3.0)
            sigma = pm.HalfNormal("sigma", sigma_prior)
            z = pm.Normal("z", 0.0, 1.0, shape=len(grid))
            ln_f = pm.Deterministic("ln_f", mu + sigma * z)
        f = pm.math.exp(ln_f)
        rate = f * eta + 1e-10
        if fp_offset is not None:
            rate = rate + fp_offset
        pm.Poisson("N", rate, observed=n_obs)
        pm.Deterministic("eta_earth", pm.math.sum(f[box]))
        pm.Deterministic("f_total", pm.math.sum(f))
        idata = pm.sample(1500, tune=1500, chains=4, cores=2,
                          target_accept=0.97, random_seed=42,
                          progressbar=False)
    ee = idata.posterior["eta_earth"].values.ravel()
    ft = idata.posterior["f_total"].values.ravel()
    q = np.percentile(ee, [16, 50, 84])
    qt = np.percentile(ft, [16, 50, 84])
    res = {"label": label, "n_total": int(n_obs.sum()),
           "eta_earth": [round(float(x), 4) for x in q],
           "f_total": [round(float(x), 4) for x in qt]}
    print(f"{label:38s} n={res['n_total']:3d}  "
          f"eta {q[1]:.3f} [{q[0]:.3f},{q[2]:.3f}]  "
          f"total {qt[1]:.2f} [{qt[0]:.2f},{qt[2]:.2f}]")
    return res


def main() -> None:
    results = []
    c09, c05, call = bin_counts(0.9), bin_counts(0.5), bin_counts(0.0)
    results.append(run("A baseline: score>=0.9, pooling HN(2)", c09))
    results.append(run("B no pooling (independent cells)", c09, independent=True))
    results.append(run("C strong pooling HN(0.5)", c09, sigma_prior=0.5))
    results.append(run("D score>=0.5, pooling HN(2)", c05))
    results.append(run("E all candidates, pooling HN(2)", call))

    eff_path = DR25 / "invscr_effectiveness.csv"
    if eff_path.exists():
        eff = pd.read_csv(eff_path)
        tot = eff.groupby("run")[["n_tce", "n_fp"]].sum()
        E = float(tot.n_fp.sum() / tot.n_tce.sum())
        # observed FPs per cell from the full KOI table (needs dispositions)
        fp_file = DR25 / "koi_fp_counts.csv"
        if fp_file.exists():
            fp_counts = pd.read_csv(fp_file).n_fp.values.astype(float)
            fp_offset = fp_counts * (1.0 - E) / max(E, 1e-6)
            results.append(run(f"F all cand. + FP offset (E={E:.3f})",
                               call, fp_offset=fp_offset))
        else:
            print(f"[skip F] {fp_file} not found (run fp_counts step first)")
    else:
        print("[skip F] invscr_effectiveness.csv not found yet")

    (DR25 / "sensitivity_results.json").write_text(json.dumps(results, indent=2))
    print("wrote sensitivity_results.json")


if __name__ == "__main__":
    main()
