#!/usr/bin/env python3
"""exo-life phase 1: pull confirmed planets from NASA Exoplanet Archive (TAP).

Table: pscomppars (one row per planet, composite parameters).
Output: data/pscomppars.parquet + data/pscomppars_raw.csv
Reproducible: re-run from scratch any time; the archive is the single source.
"""

import io
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"

# Column subset: planet + host star parameters needed for phases 2-3.
# Full pscomppars has ~600 columns; we take what the habitability screen uses.
COLUMNS = [
    # identity
    "pl_name", "hostname", "discoverymethod", "disc_year", "disc_facility",
    # planet
    "pl_rade",      # radius [R_Earth]
    "pl_bmasse",    # best mass estimate [M_Earth]
    "pl_orbper",    # orbital period [days]
    "pl_orbsmax",   # semi-major axis [AU]
    "pl_orbeccen",  # eccentricity
    "pl_eqt",       # equilibrium temperature [K]
    "pl_insol",     # insolation flux [S_Earth]
    # host star
    "st_teff",      # effective temperature [K]
    "st_rad",       # radius [R_Sun]
    "st_mass",      # mass [M_Sun]
    "st_lum",       # log10 luminosity [L_Sun]
    "st_logg",      # log surface gravity
    "st_spectype",  # spectral type
    "st_age",       # age [Gyr]
    # system
    "sy_dist",      # distance [pc]
    "sy_snum",      # number of stars
    "sy_pnum",      # number of planets
]

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def tap_query(adql: str, timeout: int = 300) -> pd.DataFrame:
    url = TAP_URL + "?" + urllib.parse.urlencode({"query": adql, "format": "csv"})
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        raw = resp.read().decode()
    return pd.read_csv(io.StringIO(raw))


def main() -> int:
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # Sanity reference: total row count straight from the archive
    n_archive = int(tap_query("select count(*) as n from pscomppars")["n"].iloc[0])
    print(f"archive reports {n_archive} confirmed planets")

    adql = f"select {', '.join(COLUMNS)} from pscomppars"
    df = tap_query(adql)
    print(f"downloaded {len(df)} rows x {len(df.columns)} cols")

    if len(df) != n_archive:
        print(f"WARNING: row count mismatch (got {len(df)}, archive says {n_archive})",
              file=sys.stderr)
        return 1

    csv_path = DATA_DIR / "pscomppars_raw.csv"
    pq_path = DATA_DIR / "pscomppars.parquet"
    df.to_csv(csv_path, index=False)
    df.to_parquet(pq_path, index=False)
    print(f"wrote {csv_path} ({csv_path.stat().st_size/1e6:.1f} MB)")
    print(f"wrote {pq_path} ({pq_path.stat().st_size/1e6:.1f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
