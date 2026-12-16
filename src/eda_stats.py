#!/usr/bin/env python3
"""exo-life phase 1: EDA numbers (no figures here, see eda_figures.py)."""

from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parent.parent / "data" / "pscomppars_raw.csv"

df = pd.read_csv(DATA)
n = len(df)
print(f"rows: {n}, cols: {len(df.columns)}")
print(f"unique planets: {df.pl_name.nunique()}, unique hosts: {df.hostname.nunique()}")

print("\n--- missingness (% null per column) ---")
miss = df.isna().mean().mul(100).round(1).sort_values(ascending=False)
print(miss.to_string())

print("\n--- discovery method ---")
print(df.discoverymethod.value_counts().to_string())

print("\n--- discovery year range ---")
print(df.disc_year.describe().loc[["min", "25%", "50%", "75%", "max"]].to_string())

print("\n--- key physical params ---")
for col in ["pl_rade", "pl_bmasse", "pl_orbper", "pl_orbsmax", "pl_insol",
            "pl_eqt", "st_teff", "st_lum", "st_mass", "sy_dist"]:
    s = df[col].dropna()
    print(f"{col:12s} n={len(s):5d}  min={s.min():10.3g}  med={s.median():10.3g}  max={s.max():10.3g}")

print("\n--- phase 2 readiness: params needed for the HZ screen ---")
# Route A: insolation given directly
a = df.pl_insol.notna()
# Route B: compute insolation from st_lum + semi-major axis
b = df.st_lum.notna() & df.pl_orbsmax.notna()
# Route C: st_lum derivable from st_teff + st_rad (Stefan-Boltzmann), need sma
c = df.st_teff.notna() & df.st_rad.notna() & df.pl_orbsmax.notna()
rocky = df.pl_rade.notna()
hz_any = a | b | c
print(f"pl_insol direct:              {a.sum():5d} ({a.mean()*100:.1f}%)")
print(f"st_lum + sma:                 {b.sum():5d} ({b.mean()*100:.1f}%)")
print(f"teff + st_rad + sma:          {c.sum():5d} ({c.mean()*100:.1f}%)")
print(f"any insolation route:         {hz_any.sum():5d} ({hz_any.mean()*100:.1f}%)")
print(f"radius known (rocky filter):  {rocky.sum():5d} ({rocky.mean()*100:.1f}%)")
print(f"HZ-screenable (route+radius+teff): {(hz_any & rocky & df.st_teff.notna()).sum():5d}")

print("\n--- sanity: known HZ planets present? ---")
for p in ["TRAPPIST-1 e", "Proxima Cen b", "Kepler-442 b", "Kepler-186 f", "TOI-700 d"]:
    row = df[df.pl_name == p]
    if len(row):
        r = row.iloc[0]
        print(f"{p:15s} found: rade={r.pl_rade}, insol={r.pl_insol}, teff={r.st_teff}")
    else:
        print(f"{p:15s} NOT FOUND")

print("\n--- multiplicity ---")
print(df.sy_pnum.value_counts().sort_index().to_string())
