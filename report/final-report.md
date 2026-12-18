# exo-life — Final Report

**Life on Milky Way exoplanets: what public data can say, and where it goes silent.**

Project: `exo-life` v1.0 · Author: Andrey Maltsev · December 2026
Data: NASA Exoplanet Archive, Kepler DR25 · Compute: home HPC lab (CPU + Tesla V100)

## Executive summary

Starting from the question "how probable is life on other planets in our galaxy", this
project followed the data as far as it goes and stopped exactly where it ends:

1. **6,477 confirmed exoplanets** ingested live from the NASA Exoplanet Archive;
   detection biases mapped (transit surveys see big planets on short orbits — the
   median orbital period in the catalog is 10.7 days).
2. **43 rocky planets sit in their star's optimistic habitable zone** (28 in the
   conservative one), using Kopparapu et al. climate-model boundaries verified
   against the authors' reference code. All five canonical HZ planets are recovered.
3. **Corrected for detection bias**, GK dwarfs host **0.78 [0.72, 0.84] planets per
   star** in the range P 50–500 d, R 0.5–4 R⊕ (Bayesian occurrence model over Kepler
   DR25 with per-star completeness). The occurrence is nearly flat across the
   period–radius grid. The Earth-like corner gives eta-Earth = 0.087 [0.077, 0.097]
   per star — a pooling-driven extrapolation, as for every Kepler eta-Earth estimate.
4. Scaled to the galaxy, that is **~3.4 billion habitable rocky planets around GK
   stars** (68% CI 1.8–6.3 billion) — known to better than a factor of two.
5. **The probability of life on them is not a measurable quantity today.** A GPU
   Monte Carlo over the Drake equation (3 × 10⁹ samples, Tesla V100) with honest
   uncertainty on every factor shows the answer spans ~30 orders of magnitude, and
   **93% of that uncertainty comes from a single factor: f_l, the probability that
   life emerges on a habitable planet — for which zero empirical data exists.** Our
   measured astronomical factor contributes 0.1%.

The honest answer to the original question: the galaxy offers billions of seats, and
science currently has no way to count how many are taken. Anyone quoting a confident
probability of alien life — optimistic or pessimistic — is quoting an assumption
about f_l, not a measurement.

## 1. Question and framing

"Is there life on other planets?" is not answerable from data. The project therefore
decomposed it into three questions that are:

- RQ1 — which known planets are rocky and in the habitable zone? (a screen)
- RQ2 — how many such planets exist per star, correcting for what our telescopes
  cannot see? (an occurrence rate)
- RQ3 — propagating all uncertainties through the Drake equation, what dominates
  the answer? (a sensitivity analysis)

Confirmed detections of extraterrestrial life as of this report: zero. The biological
factor enters the analysis only as a sensitivity parameter, never as a result.

## 2. Data

All inputs are public, total footprint under 2 GB:

| Source | Content | Used in |
|---|---|---|
| NASA Exoplanet Archive `pscomppars` (TAP) | 6,477 confirmed planets + host stars | Phases 1–2 |
| Kepler DR25 KOI catalog (TAP) | 8,054 KOIs, 4,034 candidates | Phase 3 |
| Kepler DR25 stellar table (TAP) | 200,038 stars: CDPP noise, coverage | Phase 3 |
| Kepler DR25 INJ1 injections | 146,294 injected transits (recovery truth) | Phase 3 |

The 670 GB per-star completeness products were deliberately skipped: per-star CDPP
plus the injection-fitted detection efficiency reproduces the standard analytic
completeness at under 200 MB.

## 3. From catalog to candidates (phases 1–2)

The habitability screen applies Kopparapu et al. (2013, 2014) habitable-zone
boundaries (coefficients verified against the authors' `hzcalc.py` — exact match),
a rocky cut at R ≤ 1.8 R⊕, and a simplified two-parameter Earth Similarity Index
for ranking. Of 5,877 screenable planets: 43 rocky candidates in the optimistic HZ,
28 in the conservative. Top of the ESI ranking: Teegarden's Star b, TOI-700 d/e,
TRAPPIST-1 d, Kepler-1649 c, Proxima Cen b.

Caveat carried forward: nearly all candidates orbit M dwarfs — partly a real feature
of the stellar population, partly selection (HZ transits are far easier to catch
around small stars). Separating the two is exactly what phase 3 does.

Details: `report/wiki-ch01-ingest-eda.md`, `report/wiki-ch02-hz-screen.md`.

## 4. From candidates to population (phase 3)

The detected catalog is not the true population. The correction chain:

- **Detection efficiency** fitted on 78,954 DR25 on-target injections restricted to
  our GK parent sample (106,842 dwarfs, Teff 4200–6100 K, logg ≥ 4):
  P(det|MES) = 0.883 · GammaCDF(MES; 29.59, 0.286), MES₅₀ = 8.4.
- **Per-star completeness** over a 6×6 log grid (P 50–500 d, R 0.5–4 R⊕): geometric
  transit probability × detection probability from per-star CDPP, data span and duty
  cycle.
- **Hierarchical Poisson model** (PyMC, non-centered partial pooling) on 223
  high-reliability candidates (score ≥ 0.9). Converged cleanly: R-hat ≤ 1.003, no
  divergences, and independently replicated on a second host to the third decimal.

Results: total occurrence 0.78 [0.72, 0.84] planets per GK star in the grid; raw
cell rates are consistent with a flat ~0.02 planets per star per log-log cell
(pooling σ = 0.17). The eta-Earth box (R 0.71–1.41 R⊕, P 232–500 d) holds
effectively one detected planet, so its estimate 0.087 [0.077, 0.097] rests on the
pooling assumption — stated prominently, because the same structural extrapolation
underlies all published eta-Earth values. Published conservative-HZ estimates
(Bryson et al. 2021: 0.37–0.60 with wide errors, different box definition) are not
in conflict once box width and extrapolation models are accounted for.

v1.1 addendum: a six-variant sensitivity analysis (priors, pooling structure,
score threshold, and a false-alarm correction built on Robovetter effectiveness
E = 0.985 measured from the inverted/scrambled runs) brackets eta-Earth at
**0.09-0.14 per star**. The phase 4 uncertainty inflation already covers this
range, so downstream conclusions are unchanged.

Details: `report/wiki-ch03-eta-earth.md`.

## 5. From population to the Drake question (phase 4)

Following Sandberg, Drexler & Ord (2018), every Drake factor carries a distribution
spanning its real uncertainty; our phase 3 posterior replaces the literature guess
for the planetary factor. 3 × 10⁹ Monte Carlo samples on the Tesla V100
(0.8 × 10⁹ samples/s; identical results across three seeds).

- Habitable rocky planets around GK stars in the Milky Way: **~3.4 × 10⁹**
  (68% CI 1.8–6.3 × 10⁹). This is the data-driven part.
- Communicative civilizations N: median ~10⁻¹², 5–95% range 10⁻²⁶ to 10²;
  P(N ≥ 1) = 0.10 under these priors. This is prior-driven, and labeled as such.
- Variance decomposition of log N: **f_l 93.1%**, L 5.1%, f_i 0.9%, f_c 0.4%,
  R* 0.4%, **eta (measured) 0.1%**.

The sensitivity ranking is the result that survives any reasonable prior choice;
P(alone) is not.

Details: `report/wiki-ch04-drake-mc.md`.

## 6. What this project claims — and what it does not

Claims, with data behind them:

- Billions of habitable rocky planets exist around GK stars in this galaxy
  (~3.4 × 10⁹, factor-two confidence).
- Small-planet occurrence across P 50–500 d is high (~0.8 per GK star) and nearly
  flat in log period–radius.
- The uncertainty about alien life is overwhelmingly biological, not astronomical.

Explicitly not claimed:

- Any probability that life exists elsewhere. f_l is unconstrained by data; our
  P(alone) = 0.90 is a property of broad priors, not of the galaxy.
- Habitability of any individual candidate. HZ membership is necessary-ish, never
  sufficient (Venus sits at the Sun's optimistic inner edge).
- Anything about life with fundamentally different chemistry — it has no observable
  signature to model.

Method-level caveats (score-cut vs reliability products, pooling sensitivity, factor
independence in the Drake MC) are listed in chapters 3–4 and in the v1.1 backlog.

## 7. Reproducibility

Everything regenerates from the public sources with the scripts in `src/`, in order:
`ingest.py` → `eda_*.py` → `hz_screen.py` → `download_dr25.sh` → `dr25_prepare.py` →
`inj1_aggregate.py` → `fit_efficiency.py` → `completeness.py` → `eta_earth_model.py`
→ `drake_mc.py` → `drake_figures.py`. Environment: `environment.yml` (conda-forge);
the Drake MC additionally needs `cupy` on a CUDA host (NumPy fallback included).
Phase 3 was replicated end-to-end on independent hardware; phase 4 is seed-stable at
10⁹ samples. Runtimes: minutes on CPU for everything except the Drake MC, which is
1.2 s per 10⁹ samples on a V100.

## 8. Future work

- v1.1: INV/SCR-based catalog reliability instead of the score cut; sensitivity of
  eta-Earth to the pooling assumption and score threshold; Drake MC with correlated
  factors.
- Follow-up project (out of v1.0 scope by decision): JWST transmission spectra of
  selected candidates — the only currently feasible path from "habitable" toward
  "inhabited" runs through atmospheric biosignatures, and it deserves its own
  data-first treatment rather than a bolted-on chapter.

## References

- Kopparapu, R. K., et al. 2013, ApJ 765, 131 — arXiv:1301.6674
- Kopparapu, R. K., et al. 2014, ApJL 787, L29 — arXiv:1404.5292
- Bryson, S., et al. 2021, AJ 161, 36 — arXiv:2010.14812
- Sandberg, A., Drexler, E., Ord, T. 2018 — arXiv:1806.02404
- Christiansen, J. L. 2017, Kepler DR25 KSCI-19110 (detection efficiency products)
- NASA Exoplanet Archive — https://exoplanetarchive.ipac.caltech.edu/
