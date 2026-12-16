# Chapter 1 — Catalog ingest and EDA

**Goal:** a reproducible local copy of the confirmed-exoplanet catalog, with its biases
and gaps mapped before any science is built on it.

## Data source

- Table `pscomppars` of the NASA Exoplanet Archive: one row per confirmed planet,
  composite (best-available) parameters.
- Access: TAP API, synchronous ADQL over HTTPS, no registration.
- `src/ingest.py` pulls a 22-column subset (identity, planet physicals, host star,
  system) — the full table has ~600 columns we do not need.

## Run (2026-12-14)

```
archive reports 6477 confirmed planets
downloaded 6477 rows x 22 cols
wrote data/pscomppars_raw.csv (1.0 MB)
wrote data/pscomppars.parquet (0.5 MB)
```

The script cross-checks `count(*)` against the downloaded row count and fails loudly on
mismatch. Note: the archive front page advertises "6000+ planets" while `pscomppars`
holds 6477 — the front-page counter is the more conservative of the archive's own
counting conventions; `pscomppars` is the operational table and our single source.

## EDA findings

- **Completeness is good where it matters.** Radius present for 99.2%, mass estimate
  for 99.5%, host T_eff for 95.2%. Worst column: spectral type (62.5% missing) — not
  needed, we work from T_eff directly.
- **90% of the catalog is HZ-screenable.** Insolation is given directly for 90.8%;
  deriving it from st_lum + semi-major axis adds nothing beyond that set (the archive
  already computes it wherever possible). Gaia DR3 crossmatch deferred — not needed yet.
- **Selection bias dominates.** Median orbital period 10.7 days; 74% of planets found
  by transit, 19% by radial velocity. Earth-like (long-period, small) planets sit in a
  nearly empty region of the radius-period diagram. Any population statement requires
  the completeness correction of phase 3.
- **Artifact:** a horizontal band at ~12-13 R⊕ across all insolations — giant-planet
  radii estimated by the archive from mass-radius relations, not measured. Flag before
  using radii of RV-discovered giants.
- **Artifact:** a handful of rows have `pl_insol = 0` (pulsar planets and similar edge
  cases); treated as missing.
- **Sanity targets found:** TRAPPIST-1 e, Proxima Cen b, Kepler-442 b, Kepler-186 f,
  TOI-700 d all present with plausible parameters.

## Figures

- `figures/fig_discoveries_per_year.png` — discovery history by method; 2014/2016
  spikes are Kepler batch validations.
- `figures/fig_radius_period.png` — the bias map; Earth marked.
- `figures/fig_insol_radius.png` — insolation vs radius with an HZ preview band and the
  five sanity targets labeled.

## Definition of done

- [x] Re-runnable from scratch (`python src/ingest.py`)
- [x] Row count matches the archive counter
- [x] EDA documented, biases identified and fed into phase 2-3 design
