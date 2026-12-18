#!/usr/bin/env python3
"""exo-life v1.1: aggregate inverted/scrambled Robovetter results.

Purpose: estimate Robovetter effectiveness E (fraction of known false alarms
correctly dispositioned FP) on our GK parent sample and period range. INV and
SCR1 runs contain no real planets, so every TCE there is a false alarm by
construction (v1.1 simplification: no cleaning cuts, documented).

Input:  data/dr25/kplr_dr25_inv_tces.txt, kplr_dr25_scr1_tces.txt (IPAC)
        data/dr25/stellar_gk.parquet
Output: data/dr25/invscr_effectiveness.csv (per period bin + total)
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DR25 = ROOT / "data" / "dr25"
P_EDGES = np.geomspace(50.0, 500.0, 7)


def read_ipac(path: Path) -> pd.DataFrame:
    header, skip = None, 0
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
    return pd.read_csv(path, sep=r"\s+", skiprows=skip, names=header,
                       na_values=["null", "NULL", ""])


def pick(df, *needles, exclude=()):
    hits = [c for c in df.columns
            if all(n in c.lower() for n in needles)
            and not any(e in c.lower() for e in exclude)]
    if len(hits) != 1:
        raise RuntimeError(f"lookup {needles} -> {hits}; columns: {list(df.columns)}")
    return hits[0]


gk = pd.read_parquet(DR25 / "stellar_gk.parquet")
rows = []
for run in ["inv", "scr1"]:
    df = read_ipac(DR25 / f"kplr_dr25_{run}_tces.txt")
    print(f"{run}: {len(df)} TCEs, columns:")
    print(" ", list(df.columns))
    kep = pick(df, "kic")
    per = pick(df, "period", exclude=("err", "frac"))
    disp = pick(df, "disp", exclude=("score",))
    sel = df[df[kep].isin(gk.kepid)
             & df[per].between(P_EDGES[0], P_EDGES[-1])].copy()
    is_fp = sel[disp].astype(str).str.upper().str.contains("FP|FALSE")
    print(f"  on GK sample in P 50-500 d: {len(sel)}, "
          f"vetted FP: {is_fp.sum()}, leaked as PC: {(~is_fp).sum()}")
    ip = np.digitize(sel[per], P_EDGES) - 1
    for i in range(6):
        m = ip == i
        rows.append({"run": run, "ip": i,
                     "p_lo": P_EDGES[i], "p_hi": P_EDGES[i + 1],
                     "n_tce": int(m.sum()), "n_fp": int(is_fp[m].sum())})

out = pd.DataFrame(rows)
out.to_csv(DR25 / "invscr_effectiveness.csv", index=False)
tot = out.groupby("run")[["n_tce", "n_fp"]].sum()
tot["effectiveness"] = (tot.n_fp / tot.n_tce).round(4)
print("\n--- totals (P 50-500 d, GK sample) ---")
print(tot.to_string())
print(f"\nwrote {DR25/'invscr_effectiveness.csv'}")
