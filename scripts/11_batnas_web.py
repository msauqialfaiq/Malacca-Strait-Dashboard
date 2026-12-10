#!/usr/bin/env python3
"""
11_batnas_web.py - ospan-malaka-dashboard (Selat Malaka)

Menggabungkan tile BATNAS v1.5 (BIG, 6 detik busur, nilai = elevasi terhadap MSL, laut negatif)
lalu merata-rata blok 5x5 piksel menjadi grid 1/120 derajat (~0,9 km) untuk WebGIS:

  data/web/batnas.json   metadata grid + skala kuantisasi
  data/web/batnas.bin    kedalaman (m, positif ke bawah, int16 x skala); darat = -32768

Sel dihitung laut bila >= 50% piksel di dalamnya bernilai < 0. Kedalaman = rata-rata piksel laut.

Pemakaian:
  pip install numpy rasterio
  python scripts/11_batnas_web.py --batnas "C:/Users/MP2BP/OSPAN/Batnas" --out data/web
"""
import argparse
import glob
import json
import os

import numpy as np
import rasterio

BLK = 5   # 5 x 6" = 30" = 1/120 derajat


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batnas", required=True, help="folder berisi BATNAS_*_MSL_v1.5.tif")
    ap.add_argument("--out", default="data/web")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tiles = sorted(glob.glob(os.path.join(a.batnas, "BATNAS_*.tif")))
    if not tiles:
        raise SystemExit("tidak ada tile BATNAS")
    info = []
    for p in tiles:
        with rasterio.open(p) as r:
            info.append((p, r.bounds, r.res, r.width, r.height))
    res = info[0][2][0]
    W, S = min(i[1].left for i in info), min(i[1].bottom for i in info)
    E, N = max(i[1].right for i in info), max(i[1].top for i in info)
    nx, ny = int(round((E - W) / res)), int(round((N - S) / res))
    mos = np.full((ny, nx), np.nan, dtype="f4")          # baris 0 = utara
    for p, b, _, w, h in info:
        with rasterio.open(p) as r:
            z = r.read(1).astype("f4")
            if r.nodata is not None:
                z[z == r.nodata] = np.nan
        c0, r0 = int(round((b.left - W) / res)), int(round((N - b.top) / res))
        mos[r0:r0 + h, c0:c0 + w] = z
        print(f"  {os.path.basename(p)}: z {np.nanmin(z):.0f} .. {np.nanmax(z):.0f} m")
    sea = mos < 0
    dep = np.where(sea, -mos, 0.0)
    bx, by = nx // BLK, ny // BLK
    s4 = sea[:by * BLK, :bx * BLK].reshape(by, BLK, bx, BLK)
    d4 = dep[:by * BLK, :bx * BLK].reshape(by, BLK, bx, BLK)
    nsea = s4.sum(axis=(1, 3))
    with np.errstate(invalid="ignore", divide="ignore"):
        dmean = d4.sum(axis=(1, 3)) / nsea
    dmean = np.where(nsea >= 0.5 * BLK * BLK, dmean, np.nan)[::-1]   # baris 0 = selatan (sama dengan TPXO)
    sc = float(np.nanmax(dmean) / 32000.0)
    q = np.where(np.isfinite(dmean), np.round(dmean / sc), -32768).astype("<i2")
    q.tofile(os.path.join(a.out, "batnas.bin"))
    d = res * BLK
    meta = {"sumber": "BATNAS v1.5 (Badan Informasi Geospasial), " + ", ".join(os.path.basename(t) for t in tiles),
            "nx": bx, "ny": by, "lon0": W + d / 2, "lat0": S + d / 2, "dlon": d, "dlat": d, "scale": sc,
            "satuan": "m (kedalaman positif, rata-rata piksel laut dalam sel 1/120 derajat)",
            "urutan": "baris = lintang (selatan ke utara), kolom = bujur (barat ke timur)"}
    with open(os.path.join(a.out, "batnas.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(f"Selesai: grid {by} x {bx}, kedalaman maks {np.nanmax(dmean):.0f} m, "
          f"{os.path.getsize(os.path.join(a.out, 'batnas.bin'))/1e6:.1f} MB")


if __name__ == "__main__":
    main()
