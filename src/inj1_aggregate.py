#!/usr/bin/env python3
"""exo-life phase 3, step 2a: aggregate DR25 on-target injections (INJ1)
into a MES-binned recovery curve for the detection-efficiency fit.

Input:  data/dr25/kplr_dr25_inj1_plti.txt  (IPAC table format)
Output: data/dr25/inj1_mes_bins.csv        (mes_lo, mes_hi, n_inj, n_rec)

The file is restricted to our GK parent sample (stellar_gk.parquet) so the
efficiency curve matches the population the model runs on.
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
INJ = ROOT / "data" / "dr25" / "kplr_dr25_inj1_plti.txt"
GK = ROOT / "data" / "dr25" / "stellar_gk.parquet"
OUT = ROOT / "data" / "dr25" / "inj1_mes_bins.csv"


def read_ipac(path: Path) -> pd.DataFrame:
    """Minimal IPAC table reader: \\-comment lines, |-delimited header."""
    header = None
    skip = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("\\"):
                skip += 1
                continue
            if line.startswith("|"):
                if header is None:
                    header = [c.strip() for c in line.strip().strip("|").split("|")]
                skip += 1
                continue
            break
    if header is None:
        raise RuntimeError("no |-header found, not an IPAC table?")
    df = pd.read_csv(path, sep=r"\s+", skiprows=skip, names=header,
                     na_values=["null", "NULL", ""])
    return df


def pick(df: pd.DataFrame, *needles: str) -> str:
    """Find the one column whose lowercase name contains all needles."""
    hits = [c for c in df.columns if all(n in c.lower() for n in needles)]
    if len(hits) != 1:
        raise RuntimeError(f"column lookup {needles} -> {hits}; "
                           f"all columns: {list(df.columns)}")
    return hits[0]


inj = read_ipac(INJ)
print(f"inj1: {len(inj)} injections, columns:")
print(" ", list(inj.columns))

kepid_col = pick(inj, "kic")
mes_col = pick(inj, "expect", "mes")
rec_col = pick(inj, "recover")
print(f"using: kepid={kepid_col}, mes={mes_col}, recovered={rec_col}")

gk = pd.read_parquet(GK)
on_gk = inj[inj[kepid_col].isin(gk.kepid)].copy()
print(f"injections on GK parent sample: {len(on_gk)}")

mes = on_gk[mes_col].astype(float)
rec = on_gk[rec_col].astype(float) > 0

edges = np.arange(0.0, 25.0 + 0.5, 0.5)
idx = np.digitize(mes, edges) - 1
rows = []
for i in range(len(edges) - 1):
    sel = idx == i
    rows.append({"mes_lo": edges[i], "mes_hi": edges[i + 1],
                 "n_inj": int(sel.sum()), "n_rec": int(rec[sel].sum())})
out = pd.DataFrame(rows)
out.to_csv(OUT, index=False)
print(f"wrote {OUT} ({len(out)} bins)")
print(out[out.n_inj > 0].head(12).to_string(index=False))
