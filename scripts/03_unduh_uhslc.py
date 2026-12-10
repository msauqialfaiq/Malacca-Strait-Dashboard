#!/usr/bin/env python3
"""
03_unduh_uhslc.py - ospan-malaka-dashboard

Mengunduh muka laut jam-an UHSLC Research Quality (dataset ERDDAP global_hourly_rqds) untuk stasiun
di sepanjang Selat Malaka, lengkap dengan nama dan koordinat dari server UHSLC sendiri.

  https://uhslc.soest.hawaii.edu/erddap/tabledap/global_hourly_rqds.csv?
      time,sea_level,quality,latitude,longitude,station_name,station_country,uhslc_id,version
      &uhslc_id=<id>&time>=...&time<=...

Keluaran: data/uhslc/uhslc_<id>.csv.gz (satu berkas per stasiun) dan data/uhslc/stasiun.csv (metadata).
sea_level dalam mm terhadap nol stasiun; jam kosong = NaN (atau -32767), dibuang saat analisis.

Pemakaian:
  python scripts/03_unduh_uhslc.py                       # 8 stasiun bawaan, 2007-2012
  python scripts/03_unduh_uhslc.py --id 148 142 --mulai 2007-01-01 --akhir 2012-12-31
"""
import argparse
import datetime as dt
import gzip
import io
import os
import time
import urllib.parse
import urllib.request

import pandas as pd

BASE = "https://uhslc.soest.hawaii.edu/erddap/tabledap/global_hourly_rqds.csv"
VARS = "time,sea_level,quality,latitude,longitude,station_name,station_country,uhslc_id,version"
ID_BAWAAN = [148, 142, 144, 143, 140, 141, 325, 699]     # Thailand, Malaysia, Singapura sepanjang selat


def unduh(uid, mulai, akhir, coba=3):
    q = f"{VARS}&uhslc_id={uid}&time>={mulai}T00:00:00Z&time<={akhir}T23:59:59Z"
    url = BASE + "?" + urllib.parse.quote(q, safe="=&,")
    for k in range(coba):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read().decode("utf-8")
        except Exception as e:                     # jaringan/server sibuk: tunggu lalu coba lagi
            print(f"  percobaan {k+1} gagal: {e}")
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"gagal mengunduh uhslc_id={uid}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--id", type=int, nargs="+", default=ID_BAWAAN)
    ap.add_argument("--mulai", default="2007-01-01")
    ap.add_argument("--akhir", default="2012-12-31")
    ap.add_argument("--out", default="data/uhslc")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    meta = []
    for uid in a.id:
        print(f"uhslc_id {uid} ...")
        txt = unduh(uid, a.mulai, a.akhir)
        df = pd.read_csv(io.StringIO(txt), skiprows=[1])          # baris ke-2 = satuan
        fn = os.path.join(a.out, f"uhslc_{uid}.csv.gz")
        with gzip.open(fn, "wt") as f:
            df.to_csv(f, index=False)
        ok = (df.sea_level.notna() & (df.sea_level != -32767)).sum()      # ERDDAP memberi NaN untuk jam kosong
        meta.append(dict(uhslc_id=uid, nama=df.station_name.iloc[0], negara=df.station_country.iloc[0],
                         lat=float(df.latitude.iloc[0]), lon=float(df.longitude.iloc[0]),
                         versi=",".join(sorted(df.version.astype(str).unique())), n_jam=len(df), n_valid=int(ok),
                         berkas=os.path.basename(fn)))
        print(f"  {meta[-1]['nama']} ({meta[-1]['lat']:.3f}, {meta[-1]['lon']:.3f}): {ok} jam valid dari {len(df)}")
    m = pd.DataFrame(meta)
    m["diunduh"] = dt.datetime.now().strftime("%Y-%m-%d %H:%M")
    m["periode"] = f"{a.mulai}..{a.akhir}"
    m.to_csv(os.path.join(a.out, "stasiun.csv"), index=False)
    print(m[["uhslc_id", "nama", "lat", "lon", "n_valid"]].to_string(index=False))


if __name__ == "__main__":
    main()
