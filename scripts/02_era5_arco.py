#!/usr/bin/env python3
"""
02_era5_arco.py - Kelompok 12 OSPAN (Selat Malaka)

ERA5 (u10, v10, msl) dari ARCO-ERA5 Google Cloud (Zarr publik, tanpa akun, tanpa antre CDS):
  gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3

PENTING soal kecepatan: chunk store ini {time: 1, latitude: 721, longitude: 1440}, jadi setiap jam
disimpan sebagai satu peta global. Memotong kotak kecil tetap menarik chunk global itu (beberapa MB
per jam per variabel). Karena itu skrip ini:
  - hanya mengambil jam yang diminta (bawaan 00, 06, 12, 18 UTC),
  - mengunduh paralel (--paralel, bawaan 16 koneksi),
  - menyimpan per bulan (era5_arco_YYYY-MM.nc) sehingga bisa dihentikan dan dilanjutkan,
  - mencetak perkiraan volume dan laju unduh.

Pemakaian:
  pip install "xarray>=2024.10" "zarr>=3" gcsfs dask netCDF4
  python 02_era5_arco.py --out "C:/Users/MP2BP/OSPAN/data_unduh/era5"
  python 02_era5_arco.py --out ... --mulai 2010-01 --akhir 2010-12 --jam 0,12   # uji cepat / lebih hemat
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
import xarray as xr
import dask

STORE = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
VARS = {"10m_u_component_of_wind": "u10", "10m_v_component_of_wind": "v10", "mean_sea_level_pressure": "msl"}
LON0, LON1, LAT0, LAT1 = 95.0, 106.0, -1.5, 8.5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--mulai", default="2007-01", help="bulan pertama, YYYY-MM")
    ap.add_argument("--akhir", default="2012-12", help="bulan terakhir, YYYY-MM")
    ap.add_argument("--jam", default="0,6,12,18", help="jam UTC yang diambil, dipisah koma")
    ap.add_argument("--paralel", type=int, default=16)
    ap.add_argument("--store", default=STORE)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jam = [int(x) for x in a.jam.split(",")]

    print("Membuka store (hanya metadata)...")
    ds = xr.open_zarr(a.store, chunks={"time": 1}, storage_options=dict(token="anon"))
    ds = ds[list(VARS)].rename(VARS)
    lat_desc = bool(ds.latitude[0] > ds.latitude[-1])
    ds = ds.sel(latitude=slice(LAT1, LAT0) if lat_desc else slice(LAT0, LAT1), longitude=slice(LON0, LON1))
    print(f"Kotak: {ds.sizes['latitude']} x {ds.sizes['longitude']} titik grid 0,25 derajat")

    bulan = pd.period_range(a.mulai, a.akhir, freq="M")
    n_jam = sum(int(((pd.date_range(m.start_time, m.end_time.floor("h"), freq="h").hour.isin(jam))).sum()) for m in bulan)
    print(f"{len(bulan)} bulan, {n_jam} langkah waktu x {len(VARS)} variabel = {n_jam*len(VARS)} chunk global "
          f"(perkiraan kasar {n_jam*len(VARS)*2.5/1024:.0f}-{n_jam*len(VARS)*4/1024:.0f} GB ditransfer).")

    t_all = time.time()
    with dask.config.set(scheduler="threads", num_workers=a.paralel):
        for i, m in enumerate(bulan, 1):
            fn = os.path.join(a.out, f"era5_arco_{m.strftime('%Y-%m')}.nc")
            if os.path.exists(fn):
                print(f"[{i}/{len(bulan)}] {m} sudah ada, dilewati"); continue
            t0 = time.time()
            sub = ds.sel(time=slice(str(m.start_time), str(m.end_time)))
            sub = sub.sel(time=sub.time.dt.hour.isin(jam)).load()
            sub.attrs.update(sumber=a.store, domain=f"{LON0}-{LON1}E {LAT0}-{LAT1}N",
                             diunduh=pd.Timestamp.now().strftime("%Y-%m-%d %H:%M"), jam_utc=a.jam)
            tmp = fn + ".tmp"
            sub.to_netcdf(tmp, encoding={v: {"zlib": True, "complevel": 4} for v in sub.data_vars})
            os.replace(tmp, fn)
            dt_ = time.time() - t0
            sisa = (time.time() - t_all) / i * (len(bulan) - i)
            print(f"[{i}/{len(bulan)}] {m}: {sub.sizes['time']} langkah, {dt_:.0f} s, perkiraan sisa {sisa/60:.0f} menit")
    print("Selesai.")


if __name__ == "__main__":
    main()
