# Chapter 2 — Habitable zone screen and ESI

**Goal:** from 6477 confirmed planets, a ranked catalog of rocky planets inside their
star's habitable zone, with every modeling choice explicit.

## Method

### Habitable zone boundaries

Kopparapu et al. 2013/2014 analytic fits to 1-D radiative-convective climate models:

```
S_eff = S_sun + a·T + b·T² + c·T³ + d·T⁴,   T = T_eff − 5780 K
```

| Limit | S_sun | a | b | c | d |
|---|---|---|---|---|---|
| Recent Venus (optimistic inner) | 1.776 | 2.136e-4 | 2.533e-8 | -1.332e-11 | -3.097e-15 |
| Runaway Greenhouse (conservative inner) | 1.107 | 1.332e-4 | 1.580e-8 | -8.308e-12 | -1.931e-15 |
| Maximum Greenhouse (conservative outer) | 0.356 | 6.171e-5 | 1.698e-9 | -3.198e-12 | -5.575e-16 |
| Early Mars (optimistic outer) | 0.320 | 5.547e-5 | 1.526e-9 | -2.874e-12 | -5.011e-16 |

Coefficients verified against the author's reference implementation
(https://personal.ems.psu.edu/~ruk15/planets, `hzcalc.py`) — exact match. Fits are
valid for T_eff 2600-7200 K; 67 screened planets orbit stars outside the range and are
**clipped to the nearest valid T_eff and flagged** (`teff_clipped`). TRAPPIST-1
(2566 K) is the prominent case — its planets stay in the catalog with the flag set.

### Inputs and filters

- **Insolation:** archive `pl_insol` where positive, else `10^st_lum / a²`. Column
  `insol_source` records which route was used.
- **Rocky:** R ≤ 1.8 R⊕ (radius-valley cut). Decided during EDA; mass-based
  alternatives deferred since radius coverage is 99.2%.
- **ESI (simplified):** geometric mean of radius- and insolation-similarity,
  `ESI = sqrt[(1−|R−1|/(R+1)) · (1−|S−1|/(S+1))]`. A ranking aid only — it ignores
  atmosphere, tidal locking, stellar activity, and everything else that decides
  actual habitability.

## Results (2026-12-14)

```
screened: 5877 of 6477 planets (no insolation or Teff: 600)
teff clipped (outside 2600-7200 K): 67
in HZ optimistic:        286
in HZ conservative:      190
rocky (R <= 1.8):        1539
rocky & HZ optimistic:    43
rocky & HZ conservative:  28
```

Top of the ESI ranking: Teegarden's Star b (0.969), TOI-700 d (0.926), TOI-700 e
(0.919), TRAPPIST-1 d (0.913), Kepler-1649 c (0.912), then GJ 3378 b, LP 890-9 c,
Ross 128 b, K2-72 e, GJ 1002 b. Full list: `data/hz_candidates.csv`.

**Sanity check passed:** all five canonical HZ planets (TRAPPIST-1 e, Proxima Cen b,
Kepler-442 b, Kepler-186 f, TOI-700 d) are recovered by both the optimistic and the
conservative criterion.

## Caveats carried forward

- Nearly all candidates orbit M dwarfs (T_eff ~ 2600-4000 K) — partly real (M dwarfs
  dominate the stellar population), partly selection (HZ transits are far easier to
  catch around small stars). Phase 3 separates the two.
- Masses in the candidate list are best-available estimates; some (e.g. LP 890-9 c at
  25 M⊕) are limits or M-R-relation values, not measurements.
- HZ membership is a necessary-ish condition, not a habitability verdict — Venus
  sits at the Sun's optimistic inner edge.

## Definition of done

- [x] Known HZ planets appear in the output (5/5)
- [x] Coefficients verified against the reference implementation
- [x] Candidate catalog + figure published (`figures/fig_hz_screen.png`)
