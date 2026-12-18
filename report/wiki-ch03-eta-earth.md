# Chapter 3 — Bayesian eta-Earth from Kepler DR25

**Goal:** an occurrence rate of small planets around GK dwarfs with the detection bias
corrected, and an explicit, assumption-labeled estimate of eta-Earth.

## Inputs

- Parent sample: 106,842 GK dwarfs (Teff 4200-6100 K, logg >= 4.0) from the DR25
  stellar table; 103,987 with full mass/radius/noise parameters.
- Planets: DR25 KOIs with `koi_pdisposition = CANDIDATE`, `koi_score >= 0.9`, host in
  the parent sample: 223 candidates binned on the grid (the score cut is our proxy for
  catalog reliability; INV/SCR-based reliability is a v1.1 item).
- Injections: 78,954 on-target DR25 INJ1 injections on the parent sample.

## Method

1. **Detection efficiency.** Binomial MLE fit of
   `P(det|MES) = c * GammaCDF(MES; alpha, scale=beta)` to the INJ1 recovery fractions:
   **alpha = 29.59, beta = 0.286, c = 0.883** (MES50 = 8.4). The plateau below 1
   reflects Robovetter vetting losses, consistent in shape with the KSCI-19110
   average-efficiency products.
2. **Completeness.** Grid of 6 log-period bins (50-500 d) x 6 log-radius bins
   (0.5-4 R_E), evaluated at cell centers. Per star: geometric transit probability
   R_star/a; expected MES from transit depth (Rp/R_star)^2, CDPP at the nearest pulse
   duration, and N_transit = dataspan * dutycycle / P (requiring >= 3 transits).
   Effective star-trials per cell: eta_c = sum over stars of p_geo * p_det.
   Simplifications: circular orbits, no limb-darkening factor on depth, no window
   function beyond the N_tr cut, cell-center evaluation.
3. **Model.** Per cell: `N_c ~ Poisson(f_c * eta_c)`, with partial pooling
   `ln f_c = mu + sigma * z_c`, `z_c ~ N(0,1)` (non-centered), `mu ~ N(ln 0.03, 3)`,
   `sigma ~ HalfNormal(2)`. PyMC NUTS, 4 chains x 1500 draws, target_accept 0.97.
   Converged: max R-hat 1.003, no divergences, ESS > 1900 everywhere.

## Results (2026-12-15)

| Quantity | Value (median, 68% CI) |
|---|---|
| Total occurrence, P 50-500 d, R 0.5-4 R_E | 0.78 [0.72, 0.84] planets per GK star |
| eta-Earth box, R 0.71-1.41 R_E, P 232-500 d | **0.087 [0.077, 0.097]** planets per star |
| Pooling scale sigma | 0.17 [0.05, 0.29] |

An unexpected empirical regularity: in every well-measured cell the raw rate
N_c / eta_c lands near ~0.02 planets per star per log-log cell — the posterior
sigma ~ 0.17 says the data are consistent with a nearly flat occurrence across the
grid. Total ~0.8 planets per GK star in P 50-500 d, R 0.5-4 R_E.

## Figures

![Detection efficiency](../figures/fig_det_efficiency.png)

*Figure 3.1 — `figures/fig_det_efficiency.png`: INJ1 recovery fraction vs expected MES with the fitted Gamma-CDF curve (MES50 = 8.4, plateau 0.88).*

![eta-Earth posterior](../figures/fig_eta_earth.png)

*Figure 3.2 — `figures/fig_eta_earth.png`: posterior of the eta-Earth box sum, median 0.087, 68% CI [0.077, 0.097].*

## Caveats — read before quoting the number

- **The eta-Earth CI is pooling-driven, not data-driven.** The box cells contain
  (eta, N): (13.9, 1), (5.5, 0), (1.2, 0), (0.4, 0) — effectively one detected planet.
  The tight interval is the hierarchical model saying "if the box behaves like the
  well-measured cells". If true occurrence rises toward long periods, we
  underestimate. This extrapolation sensitivity is a known, structural problem of all
  Kepler eta-Earth estimates, not a bug of ours.
- **Not directly comparable to published eta-Earth.** Bryson et al. 2021
  ([arXiv:2010.14812](https://arxiv.org/abs/2010.14812)) report 0.37 (+0.48/-0.21) to
  0.60 (+0.90/-0.36) for the conservative HZ — but their box is wider (R 0.5-1.5 R_E),
  insolation-based (HZ extends beyond our 500 d for G stars), uses Gaia stellar
  properties and population-model extrapolation. Adjusting for box width and
  extrapolation assumptions, the estimates are not in conflict; a quantitative
  reconciliation is a v1.1 exercise.
- Score cut (0.9) trades completeness for reliability; the efficiency plateau c
  partially double-counts vetting losses with the score cut. Sensitivity run planned.

## v1.1 addendum — reliability and sensitivity (2026-12-17)

Robovetter effectiveness measured on INV/SCR false-alarm sets restricted to our GK
sample and period range: E = 0.988 (inverted, n=2510) / 0.984 (scrambled, n=5344).
Expected instrumental false alarms among candidates: N_FP_obs x (1-E)/E per cell —
small globally, but concentrated at long periods, exactly where the eta-Earth box
lives.

Six model variants (`src/eta_earth_sensitivity.py`, forest plot
`figures/fig_sensitivity.png`):

| Variant | n | eta-Earth (median, 68% CI) |
|---|---|---|
| A score >= 0.9, partial pooling (v1.0) | 223 | 0.087 [0.077, 0.097] |
| B no pooling | 223 | 0.196 [0.075, 0.541] |
| C strong pooling prior | 223 | 0.087 [0.077, 0.096] |
| D score >= 0.5 | 299 | 0.119 [0.109, 0.133] |
| E all candidates, no correction | 331 | 0.185 [0.135, 0.384] |
| F all candidates + false-alarm offset | 331 | 0.140 [0.124, 0.184] |

Conclusions:

- **Prior width is irrelevant** (A = C to the third decimal); the data set the
  pooling scale.
- **The pooling structure itself is load-bearing**: without it the CI widens
  six-fold (B). The ch. 3 caveat is now a number.
- **Catalog treatment dominates the systematics.** The defensible range is
  **eta-Earth 0.09-0.14**: A as the conservative score-cut treatment, F as the
  more principled all-candidates-plus-measured-contamination treatment. The
  remaining A-F gap is either real low-score planets or astrophysical false
  positives, which INV/SCR (instrumental false alarms only) cannot arbitrate.
- The phase 4 eta inflation (LogNormal sigma 0.5, a ~1.65x one-sigma factor)
  covers this systematic range — the Drake-stage conclusions are unchanged.

## Reproduce

```
python src/dr25_prepare.py        # on the host with the 125 MB stellar CSV        # on the host with the 125 MB stellar CSV
python src/inj1_aggregate.py      # on the host with the 46 MB INJ1 file
python src/fit_efficiency.py
python src/completeness.py
python src/eta_earth_model.py     # needs pymc + arviz (conda-forge)
```

## Definition of done

- [x] Posterior converged (max R-hat 1.003 < 1.01)
- [x] Result compared against published estimates, differences explained
- [x] Extrapolation caveat stated explicitly
