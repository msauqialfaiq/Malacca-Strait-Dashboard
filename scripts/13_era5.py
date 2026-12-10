#!/usr/bin/env python3
"""
13_era5.py - ospan-malaka-dashboard (Selat Malaka)

Mengolah ERA5 (keluaran 02_era5_arco.py, u10/v10/msl 6-jam) menjadi:

  data/web/era5_bulanan.json / .bin       peta rata-rata bulanan u10, v10 (m/s) dan msl (hPa) untuk WebGIS
  data/era5/era5_stasiun_harian.csv rata-rata harian di titik grid ERA5 terdekat tiap stasiun:
                                          angin sejajar selat (+ ke tenggara), angin melintang (+ ke timur laut), msl
  data/era5/residu_vs_era5.csv      per stasiun: korelasi residu harian dengan barometer terbalik (IB) dan
                                          angin sejajar selat, regresi berganda, dan varians residu yang dijelaskan

Barometer terbalik: eta_IB = -(p - p_rata) / (rho g)  ~ -1 cm per hPa  (rho = 1025 kg/m3).
Residu harian dari 20_stasiun.py (residu_harian.csv, setelah pasut dibuang, rata-rata tiap tahun = 0).
Arah sejajar selat = arah sumbu lokal (tx, ty) di titik sumbu terdekat tiap stasiun, dari data/sumbu/sumbu.csv (ke tenggara).

Pemakaian:
  pip install numpy pandas xarray netCDF4
  python scripts/13_era5.py --era5 "C:/Users/MP2BP/OSPAN/data_unduh/era5" --residu data/stasiun/residu_harian.csv \
         --stasiun data/stasiun/stasiun.csv --web data/web --out data/era5
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
import xarray as xr

RHO, G = 1025.0, 9.81
LAT0 = 3.5
KX, KY = 111.32 * np.cos(np.radians(LAT0)), 110.57


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--era5", required=True, help="folder era5_arco_YYYY-MM.nc")
    ap.add_argument("--residu", default="data/stasiun/residu_harian.csv")
    ap.add_argument("--stasiun", default="data/stasiun/stasiun.csv")
    ap.add_argument("--sumbu", default="data/sumbu/sumbu.csv")
    ap.add_argument("--web", default="data/web")
    ap.add_argument("--out", default="data/era5")
    a = ap.parse_args()
    os.makedirs(a.web, exist_ok=True); os.makedirs(a.out, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.era5, "era5_arco_*.nc")))
    ds = xr.open_mfdataset(files, combine="by_coords").sortby("latitude").load()
    ds["msl"] = ds["msl"] / 100.0                                   # Pa -> hPa
    print(f"ERA5: {len(files)} file, {str(ds.time.values[0])[:10]} .. {str(ds.time.values[-1])[:10]}, grid {ds.sizes['latitude']} x {ds.sizes['longitude']}")

    # ---- peta bulanan untuk web
    mon = ds.resample(time="1MS").mean()
    lat, lon = mon.latitude.values, mon.longitude.values
    blobs, scales = [], {}
    for v in ("u10", "v10", "msl"):
        x = mon[v].values.astype("f8")
        off = 1010.0 if v == "msl" else 0.0
        s = float(np.nanmax(np.abs(x - off)) / 32000.0)
        scales[v] = {"scale": s, "offset": off}
        blobs.append(np.round((x - off) / s).astype("<i2"))
    np.concatenate([b.ravel() for b in blobs]).tofile(os.path.join(a.web, "era5_bulanan.bin"))
    meta = {"sumber": "ERA5 via ARCO-ERA5 (gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3), rata-rata bulanan dari 00/06/12/18 UTC",
            "nx": len(lon), "ny": len(lat), "nt": mon.sizes["time"], "lon0": float(lon[0]), "lat0": float(lat[0]),
            "dlon": float(np.mean(np.diff(lon))), "dlat": float(np.mean(np.diff(lat))),
            "bulan": [str(t)[:7] for t in mon.time.values], "variabel": ["u10", "v10", "msl"], "skala": scales,
            "satuan": {"u10": "m/s", "v10": "m/s", "msl": "hPa"}, "urutan": "variabel, t, baris (selatan ke utara), kolom"}
    with open(os.path.join(a.web, "era5_bulanan.json"), "w") as f:
        json.dump(meta, f, indent=1)

    # ---- deret harian di stasiun & hubungan dengan residu
    day = ds.resample(time="1D").mean()
    st = pd.read_csv(a.stasiun)
    res = pd.read_csv(a.residu, index_col=0, parse_dates=True)
    res.index = res.index.tz_localize(None) if res.index.tz is not None else res.index
    sb = pd.read_csv(a.sumbu)
    rows, out = [], []
    for _, s in st.iterrows():
        k = np.hypot((sb.lon - s.lon) * KX, (sb.lat - s.lat) * KY).values.argmin()
        E_AL = np.array([sb.tx.iloc[k], sb.ty.iloc[k]])            # sejajar sumbu, ke tenggara
        E_CR = np.array([-E_AL[1], E_AL[0]])                        # melintang, ke kiri arah sumbu (timur laut)
        p = day.sel(latitude=s.lat, longitude=s.lon, method="nearest")
        u, v, pr = p.u10.values, p.v10.values, p.msl.values
        al, cr = u * E_AL[0] + v * E_AL[1], u * E_CR[0] + v * E_CR[1]
        t = pd.to_datetime(p.time.values)
        df = pd.DataFrame({"stasiun": s.stasiun, "tanggal": t.strftime("%Y-%m-%d"), "angin_sejajar_ms": al,
                           "angin_melintang_ms": cr, "msl_hPa": pr})
        rows.append(df)
        if s.stasiun not in res.columns:
            continue
        y = res[s.stasiun].reindex(t).values * 100.0                      # cm
        ib = -(pr - np.nanmean(pr)) * 100.0 / (RHO * G) * 100.0       # cm (hPa->Pa, m->cm)
        ok = np.isfinite(y) & np.isfinite(ib)
        if ok.sum() < 200:
            continue
        r_ib = np.corrcoef(y[ok], ib[ok])[0, 1]
        r_al = np.corrcoef(y[ok], al[ok])[0, 1]
        r_cr = np.corrcoef(y[ok], cr[ok])[0, 1]
        X = np.column_stack([np.ones(ok.sum()), ib[ok], al[ok], cr[ok]])
        b, *_ = np.linalg.lstsq(X, y[ok], rcond=None)
        r2 = 1 - np.var(y[ok] - X @ b) / np.var(y[ok])
        var_ib = 1 - np.var(y[ok] - ib[ok]) / np.var(y[ok])          # bila IB dikurangkan apa adanya (koef 1)
        ym = pd.Series(y, index=t).resample("MS").mean(); alm = pd.Series(al, index=t).resample("MS").mean()
        okm = ym.notna() & alm.notna()
        r_mon = np.corrcoef(ym[okm], alm[okm])[0, 1] if okm.sum() > 6 else np.nan
        crm = pd.Series(cr, index=t).resample("MS").mean()
        r_mon_cr = np.corrcoef(ym[okm], crm[okm])[0, 1] if okm.sum() > 6 else np.nan
        out.append(dict(stasiun=s.stasiun, arah_sumbu_deg=float(np.degrees(np.arctan2(E_AL[0], E_AL[1])) % 360), n_hari=int(ok.sum()), std_residu_cm=np.std(y[ok]),
                        r_residu_IB=r_ib, var_dijelaskan_IB=var_ib, r_residu_angin_sejajar=r_al, r_residu_angin_melintang=r_cr,
                        koef_IB=b[1], koef_angin_sejajar_cm_per_ms=b[2], koef_angin_melintang_cm_per_ms=b[3],
                        R2_regresi=r2, r_bulanan_residu_angin_sejajar=r_mon, r_bulanan_residu_angin_melintang=r_mon_cr))
    pd.concat(rows).to_csv(os.path.join(a.out, "era5_stasiun_harian.csv"), index=False, float_format="%.3f")
    o = pd.DataFrame(out)
    o.to_csv(os.path.join(a.out, "residu_vs_era5.csv"), index=False, float_format="%.4f")
    print(o.round(2).to_string(index=False))
    print(f"Peta bulanan: {meta['nt']} bulan, {os.path.getsize(os.path.join(a.web, 'era5_bulanan.bin'))/1e3:.0f} kB")


if __name__ == "__main__":
    main()
