# Chapter 4 — Drake Monte Carlo on the GPU

**Goal:** propagate every factor's real uncertainty through the Drake equation,
with our phase 3 eta-Earth posterior replacing the literature guess for the
planetary factor — and identify which unknown actually dominates the answer.

## Method

Following the spirit of Sandberg, Drexler & Ord 2018
([arXiv:1806.02404](https://arxiv.org/abs/1806.02404)): factors are distributions,
not numbers, and the output is a distribution over N.

| Factor | Prior (v1) | Source |
|---|---|---|
| R* (star formation, /yr) | log10-U[0, 2] | broad literature range |
| eta (habitable rocky planets per star) | **phase 3 posterior samples** x LogNormal(0, 0.5) inflation | our Kepler DR25 measurement; inflation reflects the ch. 3 pooling caveat |
| f_l (life emerges) | log10-U[-30, 0] | unconstrained by any data |
| f_i (intelligence) | log10-U[-3, 0] | unconstrained |
| f_c (communicative) | log10-U[-2, 0] | unconstrained |
| L (lifetime, yr) | log10-U[2, 9] | unconstrained |

Side computation from the data-driven factors alone:
N_hab = N_stars_MW x f_GK x eta, with N_stars_MW ~ log10-N(11.3, 0.15) and
f_GK ~ N(0.20, 0.03).

Implementation: CuPy on the V100 (NumPy fallback for CPU), streaming histograms
over log10 N so sample count is memory-free; variance decomposition is exact
(log N is a sum of independent log-factors).

## Results (2026-12-16, 3 x 1e9 samples, seeds 42/123/7)

All three seeds agree to printed precision — stable.

| Quantity | Value |
|---|---|
| Habitable rocky planets around GK stars in the Milky Way | ~3.4e9 (68% CI 1.8e9 - 6.3e9) |
| log10 N, quantiles 5/25/50/75/95% | -26.1 / -19.6 / -12.1 / -4.6 / +2.0 |
| P(N >= 1) | 0.10 |
| P(N < 1) ("alone in the galaxy") | 0.90 |
| Performance (V100, after JIT warmup) | 8.1e8 samples/s; 1e9 samples in 1.2 s |

Variance decomposition of log10 N:

| Factor | Share of variance |
|---|---|
| f_l (life emerges) | **93.1%** |
| L (lifetime) | 5.1% |
| f_i | 0.9% |
| f_c | 0.4% |
| R* | 0.4% |
| **eta (our measured factor)** | **0.1%** |

## Figures

![Distribution of N](../figures/fig_drake_n.png)

*Figure 4.1 — `figures/fig_drake_n.png`: the distribution of communicative civilizations N over 10^9 samples. The support spans ~30 orders of magnitude; the dashed line marks N = 1, with P(N >= 1) = 0.10 under the v1 priors.*

![Variance decomposition](../figures/fig_drake_sensitivity.png)

*Figure 4.2 — `figures/fig_drake_sensitivity.png`: share of variance in log10 N per factor. f_l dominates with 93.1%; the measured astronomical factor eta contributes 0.1%.*

## The point of the whole project, in two lines

The astronomy is measured: ~3 billion habitable rocky planets around GK stars in
this galaxy, known to better than a factor of two. The biology is not: f_l alone
carries 93% of the uncertainty in N, spanning 30 orders of magnitude, and no
amount of further astronomy fixes that. Any confident claim about alien life —
optimistic or pessimistic — is a claim about f_l, made without data.

## Caveats

- P(alone) = 0.90 is a statement about our priors, not about the galaxy. With an
  optimistic f_l prior (log10-U[-3, 0]) the same machinery gives P(N >= 1) near 1.
  The result that survives prior choice is the sensitivity ranking, not P(alone).
- Factors are treated as independent; correlations (e.g. L with f_c) are ignored.
- The eta inflation (LogNormal sigma 0.5) is a judgment call encoding the ch. 3
  pooling caveat; doubling it does not change the ranking (eta stays < 1%).

## Definition of done

- [x] Results stable across seeds (3 x 1e9, identical quantiles)
- [x] Dominant uncertainty factor identified (f_l, 93%)
- [x] Performance note recorded (8.1e8 samples/s on V100)
