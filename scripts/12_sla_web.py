#!/usr/bin/env python3
"""
12_sla_web.py - ospan-malaka-dashboard (Selat Malaka)

Mengolah SLA altimetri CMEMS DUACS MY (keluaran 01_unduh_data.py) untuk WebGIS dan analisis muka laut musiman:

  data/web/sla_bulanan.json / .bin  peta rata-rata bulanan SLA (m, int16), 2007-2012
  data/sla/sla_stasiun_bulanan.csv   SLA bulanan di sel altimetri valid terdekat tiap stasiun
  data/sla/siklus_tahunan_sla.csv    amplitudo & bulan puncak siklus tahunan (Sa) dan setengah tahunan (Ssa)
                                           dari fit harmonik ke SLA bulanan, sel terdekat tiap stasiun

Catatan: altimetri tidak valid di dekat pantai (piksel kosong). Jarak sel terdekat ikut dicatat.

Pemakaian:
  pip install numpy pandas xarray netCDF4
  python scripts/12_sla_web.py --sla "C:/Users/MP2BP/OSPAN/data_unduh/sla_duacs_my_2007-2012.nc" \
         --stasiun data/stasiun/stasiun.csv --web data/web --out data/sla
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import xarray as xr


def fit_tahunan(t_bulan, y):
    """Fit y = a0 + Sa + Ssa pada deret bulanan. Kembalikan amp (m) dan bulan puncak (1-12)."""
    ok = np.isfinite(y)
    w = 2 * np.pi * (t_bulan[ok] - 0.5) / 12.0          # pusat bulan
    X = np.column_stack([np.ones(ok.sum()), np.cos(w), np.sin(w), np.cos(2 * w), np.sin(2 * w)])
    c, *_ = np.linalg.lstsq(X, y[ok], rcond=None)
    a1, a2 = np.hypot(c[1], c[2]), np.hypot(c[3], c[4])
    pk1 = (np.degrees(np.arctan2(c[2], c[1])) % 360) / 30.0 + 0.5
    return a1, a2, int(np.round(pk1 - 1)) % 12 + 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sla", required=True)
    ap.add_argument("--stasiun", default="data/stasiun/stasiun.csv")
    ap.add_argument("--web", default="data/web")
    ap.add_argument("--out", default="data/sla")
    a = ap.parse_args()
    os.makedirs(a.web, exist_ok=True); os.makedirs(a.out, exist_ok=True)
    ds = xr.open_dataset(a.sla)
    sla = ds["sla"].sortby("latitude").sortby("longitude")
    mon = sla.resample(time="1MS").mean()
    lon, lat = mon.longitude.values, mon.latitude.values
    ny, nx, nt = len(lat), len(lon), mon.sizes["time"]
    arr = mon.values                                    # (t, lat, lon), baris 0 = selatan
    sc = float(np.nanmax(np.abs(arr)) / 32000.0)
    q = np.where(np.isfinite(arr), np.round(arr / sc), -32768).astype("<i2")
    q.tofile(os.path.join(a.web, "sla_bulanan.bin"))
    meta = {"sumber": "CMEMS SEALEVEL_GLO_PHY_L4_MY_008_047, cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D, rata-rata bulanan",
            "nx": nx, "ny": ny, "nt": nt, "lon0": float(lon[0]), "lat0": float(lat[0]),
            "dlon": float(np.mean(np.diff(lon))), "dlat": float(np.mean(np.diff(lat))), "scale": sc,
            "bulan": [str(t)[:7] for t in mon.time.values], "satuan": "m",
            "urutan": "t, lalu baris = lintang (selatan ke utara), kolom = bujur"}
    with open(os.path.join(a.web, "sla_bulanan.json"), "w") as f:
        json.dump(meta, f, indent=1)

    st = pd.read_csv(a.stasiun)
    valid = np.isfinite(arr).mean(axis=0) > 0.9
    LO, LA = np.meshgrid(lon, lat)
    rows, cyc = [], []
    tb = pd.to_datetime(mon.time.values).month.values.astype(float)
    for _, s in st.iterrows():
        d = np.hypot((LO - s.lon) * 111.32 * np.cos(np.radians(s.lat)), (LA - s.lat) * 110.57)
        d = np.where(valid, d, np.inf)
        j, i = np.unravel_index(np.argmin(d), d.shape)
        y = arr[:, j, i]
        for t, v in zip(meta["bulan"], y):
            rows.append(dict(stasiun=s.stasiun, bulan=t, sla_m=v))
        a1, a2, pk = fit_tahunan(tb, y)
        cyc.append(dict(stasiun=s.stasiun, lon_sel=lon[i], lat_sel=lat[j], jarak_sel_km=d[j, i],
                        amp_tahunan_Sa_sla_m=a1, amp_setengah_tahunan_Ssa_sla_m=a2, bulan_puncak_Sa_sla=pk))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "sla_stasiun_bulanan.csv"), index=False)
    pd.DataFrame(cyc).to_csv(os.path.join(a.out, "siklus_tahunan_sla.csv"), index=False)
    print(pd.DataFrame(cyc).round(3).to_string(index=False))
    print(f"Peta bulanan: {nt} bulan, grid {ny} x {nx}, {os.path.getsize(os.path.join(a.web, 'sla_bulanan.bin'))/1e6:.1f} MB")


if __name__ == "__main__":
    main()
