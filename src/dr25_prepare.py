#!/usr/bin/env python3
"""exo-life phase 3, step 1: build the GK-dwarf parent sample and KOI subset.

Input:  data/dr25/q1_q17_dr25_ks.csv   (DR25 stellar, 200038 stars)
        data/dr25/q1_q17_dr25_koi.csv  (DR25 KOI, 8054 rows)
Output: data/dr25/stellar_gk.parquet   (parent sample, reduced columns)
        data/dr25/koi_sample.csv       (candidates on parent sample, in grid)
"""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"

# GK dwarfs: the standard eta-Earth parent population
TEFF_LO, TEFF_HI = 4200.0, 6100.0
LOGG_MIN = 4.0
# occurrence grid
P_LO, P_HI = 50.0, 500.0      # days
R_LO, R_HI = 0.5, 4.0         # R_Earth

CDPP_COLS = ["rrmscdpp01p5", "rrmscdpp02p0", "rrmscdpp02p5", "rrmscdpp03p0",
             "rrmscdpp03p5", "rrmscdpp04p5", "rrmscdpp05p0", "rrmscdpp06p0",
             "rrmscdpp07p5", "rrmscdpp09p0", "rrmscdpp10p5", "rrmscdpp12p0",
             "rrmscdpp12p5", "rrmscdpp15p0"]
KEEP = (["kepid", "teff", "logg", "mass", "radius", "kepmag",
         "dutycycle", "dataspan", "dutycycle_post", "dataspan_post",
         "timeoutsumry"] + CDPP_COLS)

ks = pd.read_csv(DR25 / "q1_q17_dr25_ks.csv", usecols=KEEP, low_memory=False)
print(f"stellar table: {len(ks)} stars")

cut_gk = ks.teff.between(TEFF_LO, TEFF_HI) & (ks.logg >= LOGG_MIN)
cut_obs = (ks.dataspan > 0) & (ks.dutycycle > 0) & ks.rrmscdpp04p5.notna()
gk = ks[cut_gk & cut_obs].copy()
print(f"GK dwarfs ({TEFF_LO:.0f}-{TEFF_HI:.0f} K, logg>={LOGG_MIN}): {cut_gk.sum()}")
print(f"  + valid dataspan/dutycycle/CDPP:                 {len(gk)}")
print(f"  median dataspan {gk.dataspan.median():.0f} d, "
      f"dutycycle {gk.dutycycle.median():.2f}, "
      f"CDPP(4.5h) {gk.rrmscdpp04p5.median():.0f} ppm")

gk.to_parquet(DR25 / "stellar_gk.parquet", index=False)
print(f"wrote {DR25/'stellar_gk.parquet'} "
      f"({(DR25/'stellar_gk.parquet').stat().st_size/1e6:.1f} MB)")

koi = pd.read_csv(DR25 / "q1_q17_dr25_koi.csv", low_memory=False)
pc = koi[(koi.koi_pdisposition == "CANDIDATE")
         & koi.kepid.isin(gk.kepid)
         & koi.koi_period.between(P_LO, P_HI)
         & koi.koi_prad.between(R_LO, R_HI)]
cols = ["kepid", "kepoi_name", "koi_score", "koi_period", "koi_prad",
        "koi_depth", "koi_duration", "koi_max_mult_ev", "koi_insol",
        "koi_steff", "koi_srad"]
pc[cols].to_csv(DR25 / "koi_sample.csv", index=False)
print(f"\ncandidates on GK sample in grid P {P_LO:.0f}-{P_HI:.0f} d, "
      f"R {R_LO}-{R_HI} Re: {len(pc)}")
print(f"  of them with score >= 0.9: {(pc.koi_score >= 0.9).sum()}")
print(f"wrote {DR25/'koi_sample.csv'}")
