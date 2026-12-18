# exo-life

**How many potentially habitable planets does the Milky Way hold — and what would it take to claim any of them hosts life?**

![Python](https://img.shields.io/badge/python-3.11+-blue.svg)
![License](https://img.shields.io/badge/license-MIT-green.svg)
![Data](https://img.shields.io/badge/data-NASA%20Exoplanet%20Archive-orange.svg)
![Status](https://img.shields.io/badge/status-v1.0%20complete-success.svg)

![Habitable zone screen](figures/fig_hz_screen.png)

*Rocky planets (R ≤ 1.8 R⊕) against the Kopparapu habitable zone. Orange: the 43 candidates that survive the optimistic screen; 28 of them also pass the conservative one.*

## Highlights

| | |
|---|---|
| **Catalog** | 6477 confirmed exoplanets, pulled live from the NASA Exoplanet Archive (TAP API) |
| **HZ screen** | Kopparapu et al. 2013/2014 analytic boundaries, coefficients verified against the author's reference code |
| **Candidates** | 43 rocky planets in the optimistic HZ, 28 in the conservative HZ |
| **Top of the list** | Teegarden's Star b, TOI-700 d/e, TRAPPIST-1 d, Kepler-1649 c, Proxima Cen b |
| **Honesty first** | Confirmed detections of extraterrestrial life: zero. This project quantifies habitability and uncertainty, never "the probability of life is X" |

**The bottom line** (full story in the [final report](report/final-report.md)): the galaxy holds ~3.4 billion habitable rocky planets around GK stars — measured to better than a factor of two. Whether any hosts life is not a measurable quantity today: 93% of the uncertainty sits in a single factor, f_l, for which zero data exists.

## Table of contents

- [What this is](#what-this-is)
- [Data](#data)
- [Method](#method)
- [Results so far](#results-so-far)
- [Repository layout](#repository-layout)
- [Reproduce](#reproduce)
- [Roadmap](#roadmap)
- [References](#references)

## What this is

A reproducible research pipeline on public data, in five phases:

1. **Ingest + EDA** — pull the confirmed-planet catalog, sanity-check it, map its biases ✅
2. **Habitability screen** — Kopparapu HZ boundaries + rocky filter + Earth Similarity Index ✅
3. **eta-Earth** — hierarchical Bayesian occurrence rate on Kepler DR25 with completeness correction
4. **Drake Monte Carlo** — GPU Monte Carlo over Drake-equation factors with propagated uncertainty
5. **Report** — what the data supports, what it cannot support, and which unknown dominates

The non-goal matters as much as the goal: the probability that life emerges on a habitable
planet (f_l) has zero empirical constraint. It enters phase 4 only as a sensitivity
parameter. Any pipeline that outputs "the probability of alien life is X%" is overfitting
its own assumptions — this one shows instead how the answer moves when the assumptions do.

## Data

| Source | Content | Access |
|---|---|---|
| [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), `pscomppars` | 6477 confirmed planets, planet + host star parameters | TAP API, ADQL |
| Kepler DR25 occurrence rate products | Detection completeness and reliability (phase 3) | Bulk download |
| [Gaia DR3](https://gea.esac.esa.int/archive/) | Stellar parameters backfill (if needed) | TAP crossmatch |

## Method

**Insolation** comes from the archive where given (90.8% of planets), otherwise derived
from stellar luminosity and semi-major axis: S = 10^(log L/L⊙) / a².

**HZ boundaries** use the Kopparapu et al. 2013/2014 analytic fits

```
S_eff = S_sun + a·T + b·T² + c·T³ + d·T⁴,   T = T_eff − 5780 K
```

with the published coefficients for Recent Venus / Runaway Greenhouse / Maximum
Greenhouse / Early Mars (1 M⊕), verified against the [author's reference
implementation](https://personal.ems.psu.edu/~ruk15/planets). Valid for
T_eff 2600–7200 K; cooler stars (e.g. TRAPPIST-1, 2566 K) are clipped and flagged.

**Rocky filter:** R ≤ 1.8 R⊕ (the radius-valley cut). **ESI** is a simplified
two-parameter index over radius and insolation — a ranking aid, not a habitability claim.

## Results so far

![Discoveries per year](figures/fig_discoveries_per_year.png)

*Discovery history: the 2014/2016 spikes are Kepler batch validations. Transit dominates with 74% of the catalog.*

![Radius vs period](figures/fig_radius_period.png)

*The detected population is heavily biased toward large planets on short orbits — the median orbital period is 10.7 days. Earth sits in a nearly empty region of the diagram. This is why phase 3 must correct for detection completeness before saying anything about the true population.*

![Insolation vs radius](figures/fig_insol_radius.png)

*Small planets at Earth-like insolation. The horizontal band at ~12–13 R⊕ is an archive artifact: giant-planet radii estimated from mass–radius relations rather than measured.*

![Detection efficiency](figures/fig_det_efficiency.png)

*Phase 3: detection efficiency fitted on 79k DR25 pixel-level injections (GK sample): half of the expected-MES-8.4 signals survive the pipeline + Robovetter; the plateau at 0.88 is vetting losses.*

![eta-Earth posterior](figures/fig_eta_earth.png)

*Phase 3 headline: a hierarchical Poisson model over a 6x6 period-radius grid with per-star completeness gives a total occurrence of 0.78 [0.72, 0.84] planets per GK star (P 50-500 d, R 0.5-4 R⊕) and an eta-Earth-box estimate of 0.087 [0.077, 0.097] - the latter pooling-driven, since Kepler is nearly blind in that box (see chapter 3 caveats).*

![Sensitivity](figures/fig_sensitivity.png)

*v1.1: eta-Earth under six modeling variants. Robust to prior choices (A vs C), structurally dependent on pooling (B), and systematically bracketed by catalog treatment: 0.09 (strict score cut) to 0.14 (all candidates with measured false-alarm contamination, Robovetter effectiveness 0.985 from the inverted/scrambled runs).*

![Drake distribution](figures/fig_drake_n.png)

*Phase 4: the Drake equation with honest uncertainty, 10⁹ Monte Carlo samples on a Tesla V100 (0.8 × 10⁹ samples/s). The answer spans ~30 orders of magnitude; under these priors P(no other communicative civilization in the galaxy) ≈ 0.90. The number that IS well measured: ~3.4 billion habitable rocky planets around GK stars in the Milky Way, from our phase 3 posterior.*

![Drake sensitivity](figures/fig_drake_sensitivity.png)

*The project's punchline: the astronomical factor (eta, measured in phase 3 from Kepler data) contributes 0.1% of the uncertainty. The biological factor f_l — probability that life emerges on a habitable planet, for which zero data exists — contributes 93%. Any confident claim about alien life is a claim about f_l.*

The phase 2 screen yields **43 rocky optimistic-HZ candidates** (28 conservative) out of
5877 screenable planets. All five canonical HZ planets used as sanity targets
(TRAPPIST-1 e, Proxima Cen b, Kepler-442 b, Kepler-186 f, TOI-700 d) are recovered by
both criteria. Full ranked list: [`data/hz_candidates.csv`](data/hz_candidates.csv).

## Repository layout

```
exo-life/
  data/        # cached catalog + candidate list (small CSVs committed)
  src/         # ingest.py, eda_stats.py, eda_figures.py, hz_screen.py
  notebooks/   # exploratory notebooks
  figures/     # PNG exports used in this README and the report
  report/      # final write-up
  environment.yml
```

## Reproduce

```bash
conda env create -f environment.yml
conda activate exo-life
python src/ingest.py        # pulls the live catalog via TAP (~1 MB)
python src/eda_stats.py
python src/eda_figures.py
python src/hz_screen.py     # writes data/hz_candidates.csv + figure
```

## Roadmap

- [x] Phase 1 — ingest + EDA
- [x] Phase 2 — habitability screen + ESI
- [x] Phase 3 — Bayesian eta-Earth (Kepler DR25, PyMC)
- [x] Phase 4 — Drake Monte Carlo on GPU (CuPy/V100, 3×10⁹ samples)
- [x] Phase 5 — [final report](report/final-report.md) + wiki book

## References

- Kopparapu, R. K., et al. 2013, ApJ 765, 131 — [arXiv:1301.6674](https://arxiv.org/abs/1301.6674)
- Kopparapu, R. K., et al. 2014, ApJL 787, L29 — [arXiv:1404.5292](https://arxiv.org/abs/1404.5292)
- Sandberg, A., Drexler, E., Ord, T. 2018 — [arXiv:1806.02404](https://arxiv.org/abs/1806.02404) (phase 4)
- NASA Exoplanet Archive, DOI [10.26133/NEA13](https://exoplanetarchive.ipac.caltech.edu/)
