#!/usr/bin/env bash
# exo-life phase 3: download Kepler DR25 occurrence-rate inputs.
# Total volume well under 1 GB -- we deliberately skip the 670 GB per-star
# window/depth function products; the model uses per-star CDPP from the
# stellar table + average detection efficiency from injection-recovery.
# Run from repo root: bash src/download_dr25.sh
set -euo pipefail

DEST="data/dr25"
mkdir -p "$DEST"

TAP="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
SIM="https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/Simulated"

echo "[1/4] DR25 KOI catalog (TAP)"
wget -c -O "$DEST/q1_q17_dr25_koi.csv" \
  "$TAP?query=select+*+from+q1_q17_dr25_koi&format=csv"

echo "[2/4] DR25 stellar table (TAP, ~200k stars, the big one)"
wget -c -O "$DEST/q1_q17_dr25_ks.csv" \
  "$TAP?query=select+*+from+q1_q17_dr25_ks&format=csv"

echo "[3/4] Injection-recovery, on-target set (detection efficiency)"
wget -c -P "$DEST" "$SIM/kplr_dr25_inj1_plti.txt"
wget -c -P "$DEST" "$SIM/kplr_dr25_inj1_tces.txt"

echo "[4/4] Inverted/scrambled Robovetter results (reliability, optional for v1)"
wget -c -P "$DEST" "$SIM/kplr_dr25_inv_tces.txt"
wget -c -P "$DEST" "$SIM/kplr_dr25_scr1_tces.txt"

echo "---"
ls -lh "$DEST"
echo "done"
