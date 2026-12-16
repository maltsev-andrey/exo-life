#!/usr/bin/env python3
"""exo-life phase 4: Drake-equation Monte Carlo with propagated uncertainty.

Approach in the spirit of Sandberg, Drexler & Ord 2018 (arXiv:1806.02404):
instead of point values, every factor carries a distribution spanning its
real uncertainty; the result is a distribution over N, not a number.

Our twist: n_e (habitable planets per star) is NOT a literature guess -- it is
resampled from our own phase 3 eta-Earth posterior (Kepler DR25, GK dwarfs),
with an inflation option reflecting the pooling caveat from chapter 3.

N = R_star * f_p_ne * f_l * f_i * f_c * L          (annual-rate form)
where f_p * n_e is merged into our empirical eta-Earth (planets per star
already includes "has planets").

Priors (v1, all configurable below; log10-uniform unless stated):
  R_star : log10-U[0, 2]        star formation rate, 1..100 / yr
  eta    : phase 3 posterior samples * LogNormal(0, ETA_INFLATE) inflation
  f_l    : log10-U[-30, 0]      life emerges on a habitable planet
  f_i    : log10-U[-3, 0]       intelligence given life
  f_c    : log10-U[-2, 0]       communicative civilization given intelligence
  L      : log10-U[2, 9]        civilization lifetime, years

Also computed, from the data-driven factors alone:
  N_hab = N_stars_MW * f_GK * eta   (habitable rocky planets around GK stars)
  N_stars_MW : log10-N(11.3, 0.15)  ~2e11 stars
  f_GK       : N(0.20, 0.03)        G+K fraction of the stellar population

Backend: CuPy on GPU if importable, else NumPy. Streaming histograms, so
sample count is limited by time, not memory.

Run: python src/drake_mc.py [n_samples] [seed]   (defaults 1e8, 42)
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

try:
    import cupy as xp
    GPU = True
except ImportError:  # CPU fallback
    xp = np
    GPU = False

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"

N_SAMPLES = int(float(sys.argv[1])) if len(sys.argv) > 1 else int(1e8)
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 42
BATCH = int(5e7) if GPU else int(1e7)
ETA_INFLATE = 0.5  # lognormal sigma (natural log) widening eta-Earth, ch.3 caveat

PRIORS_LOG10U = {          # name: (lo, hi) in log10
    "R_star": (0.0, 2.0),
    "f_l": (-30.0, 0.0),
    "f_i": (-3.0, 0.0),
    "f_c": (-2.0, 0.0),
    "L": (2.0, 9.0),
}

# histograms over log10(N) and log10(N_hab)
EDGES_N = np.linspace(-45.0, 15.0, 1201)
EDGES_H = np.linspace(4.0, 13.0, 901)

eta_post = pd.read_csv(DR25 / "eta_earth_posterior.csv").eta_earth.values
eta_pool = xp.asarray(eta_post)


def sample_log10(rng, n):
    """Return dict of log10-samples per factor + log10(eta), log10(N_hab)."""
    out = {}
    for name, (lo, hi) in PRIORS_LOG10U.items():
        out[name] = lo + (hi - lo) * rng.random(n)
    idx = rng.integers(0, len(eta_pool), size=n)
    eta = (xp.log10(eta_pool[idx])
           + ETA_INFLATE * rng.standard_normal(n) / np.log(10))
    out["eta"] = eta
    n_stars = 11.3 + 0.15 * rng.standard_normal(n)
    f_gk = xp.clip(0.20 + 0.03 * rng.standard_normal(n), 0.05, 0.4)
    out["_n_hab"] = n_stars + xp.log10(f_gk) + eta
    return out


def main() -> None:
    rng = xp.random.default_rng(SEED)
    hist_n = xp.zeros(len(EDGES_N) - 1)
    hist_h = xp.zeros(len(EDGES_H) - 1)
    edges_n = xp.asarray(EDGES_N)
    edges_h = xp.asarray(EDGES_H)
    sums = {k: 0.0 for k in list(PRIORS_LOG10U) + ["eta"]}
    sqs = {k: 0.0 for k in sums}
    n_ge1 = 0.0
    total = 0
    t0 = time.time()

    while total < N_SAMPLES:
        n = min(BATCH, N_SAMPLES - total)
        s = sample_log10(rng, n)
        log_n = sum(s[k] for k in PRIORS_LOG10U) + s["eta"]
        hist_n += xp.histogram(log_n, bins=edges_n)[0]
        hist_h += xp.histogram(s["_n_hab"], bins=edges_h)[0]
        n_ge1 += float((log_n >= 0).sum())
        for k in sums:
            sums[k] += float(s[k].sum())
            sqs[k] += float((s[k] ** 2).sum())
        total += n

    dt = time.time() - t0
    backend = "cupy/GPU" if GPU else "numpy/CPU"
    print(f"{backend}: {total:.2e} samples in {dt:.1f} s "
          f"({total/dt:.2e} samples/s), seed {SEED}")

    hist_n = np.asarray(hist_n.get() if GPU else hist_n)
    hist_h = np.asarray(hist_h.get() if GPU else hist_h)

    def quantiles(hist, edges, qs):
        c = np.cumsum(hist) / hist.sum()
        mids = 0.5 * (edges[:-1] + edges[1:])
        return [mids[np.searchsorted(c, q)] for q in qs]

    qn = quantiles(hist_n, EDGES_N, [0.05, 0.25, 0.5, 0.75, 0.95])
    qh = quantiles(hist_h, EDGES_H, [0.16, 0.5, 0.84])
    p_alone = hist_n[: np.searchsorted(EDGES_N, 0.0)].sum() / hist_n.sum()

    print("\n--- habitable rocky planets around GK stars in the Milky Way ---")
    print(f"log10 N_hab: median {qh[1]:.2f}, 68% CI [{qh[0]:.2f}, {qh[2]:.2f}]"
          f"  (~{10**qh[1]:.1e} planets)")

    print("\n--- communicative civilizations N (full Drake) ---")
    print(f"log10 N quantiles 5/25/50/75/95%: "
          + ", ".join(f"{q:+.1f}" for q in qn))
    print(f"P(N >= 1) = {n_ge1/total:.3f}")
    print(f"P(N < 1)  = {p_alone:.3f}   <- probability we are 'alone' "
          f"in the galaxy under these priors")

    print("\n--- variance decomposition of log10 N (independent factors) ---")
    shares = {}
    for k in sums:
        mean = sums[k] / total
        var = sqs[k] / total - mean ** 2
        shares[k] = var
    tot_var = sum(shares.values())
    for k, v in sorted(shares.items(), key=lambda kv: -kv[1]):
        print(f"  {k:7s} {v/tot_var*100:5.1f}%  (var {v:.2f} dex^2)")

    out = {"backend": backend, "n_samples": total, "seed": SEED,
           "eta_inflate": ETA_INFLATE,
           "p_n_ge_1": n_ge1 / total, "p_alone": float(p_alone),
           "log10_N_quantiles_5_25_50_75_95": [float(q) for q in qn],
           "log10_Nhab_quantiles_16_50_84": [float(q) for q in qh],
           "variance_share": {k: float(v / tot_var) for k, v in shares.items()},
           "priors_log10U": PRIORS_LOG10U}
    (DR25 / f"drake_result_seed{SEED}.json").write_text(json.dumps(out, indent=2))
    np.savez(DR25 / f"drake_hist_seed{SEED}.npz",
             hist_n=hist_n, edges_n=EDGES_N, hist_h=hist_h, edges_h=EDGES_H)
    print(f"\nwrote drake_result_seed{SEED}.json + drake_hist_seed{SEED}.npz")


if __name__ == "__main__":
    main()
