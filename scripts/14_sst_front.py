#!/usr/bin/env python3
"""
14_sst_front.py - ospan-malaka-dashboard (Selat Malaka)

Front SST dari OSTIA reprocessed (keluaran 01_unduh_data.py) dan kaitannya dengan front pasut Simpson-Hunter.

Metode
  1. SST harian (C) diberi filter median 3x3, lalu |grad SST| (C/km) dihitung dengan beda tengah.
  2. Hari ber-front: |grad SST| > ambang. Bawaan ambang = persentil ke-90 |grad SST| seluruh domain dan periode
     (dihitung dari data, dicetak, dan disimpan). Frekuensi front = % hari ber-front.
  3. Frekuensi dihitung untuk semua hari, monsun timur laut (DJF) dan monsun barat daya (JJA).
  4. S = log10(h/U_hat^3) dari data/web/layers.bin (10_lapisan_web.py) diambil di sel TPXO terdekat tiap sel SST,
     lalu frekuensi front dirata-rata per kelas S. Bila front pasut berperan, frekuensi memuncak dekat S ~ 2,7.

Keluaran
  data/web/sst_bulanan.json/.bin      SST rata-rata bulanan (C), dirata-rata blok 2x2 (0,1 derajat)
  data/web/sst_front.json/.bin        frekuensi front (%) 0,05 derajat: semua, DJF, JJA
  data/sst/front_vs_S.csv       frekuensi front & |grad SST| per kelas S (sel laut dengan S valid)
  data/sst/front_sumbu.csv      sepanjang sumbu selat: SST DJF/JJA, |grad SST|, frekuensi front, S

Pemakaian:
  pip install numpy pandas xarray scipy netCDF4
  python scripts/14_sst_front.py --sst "C:/Users/MP2BP/OSPAN/data_unduh/sst_ostia_rep_2007-2012.nc" --web data/web --out data/sst
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import median_filter


def grad_mag(sst, lat, lon):
    dx = np.radians(np.mean(np.diff(lon))) * 6371.0 * np.cos(np.radians(lat))[:, None]
    dy = np.radians(np.mean(np.diff(lat))) * 6371.0
    m = np.isnan(sst)
    f = median_filter(np.where(m, np.nanmean(sst), sst), size=3)
    f[m] = np.nan
    gy, gx = np.gradient(f)
    return np.hypot(gx / dx, gy / dy)


def q16(arr, off=0.0):
    s = float(np.nanmax(np.abs(arr - off)) / 32000.0) or 1.0
    return np.where(np.isfinite(arr), np.round((arr - off) / s), -32768).astype("<i2"), s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sst", required=True)
    ap.add_argument("--web", default="data/web")
    ap.add_argument("--out", default="data/sst")
    ap.add_argument("--profil", default="data/sumbu/profil.csv")
    ap.add_argument("--ambang", type=float, default=None, help="ambang front (C/km); bawaan persentil ke-90")
    a = ap.parse_args()
    os.makedirs(a.web, exist_ok=True); os.makedirs(a.out, exist_ok=True)
    ds = xr.open_dataset(a.sst).sortby("latitude")
    lat, lon = ds.latitude.values, ds.longitude.values
    t = pd.to_datetime(ds.time.values)
    sst = ds["analysed_sst"].values - 273.15                     # (t, lat, lon) C
    print(f"SST: {len(t)} hari, grid {len(lat)} x {len(lon)}")

    G = np.stack([grad_mag(sst[k], lat, lon) for k in range(len(t))])
    thr = a.ambang if a.ambang else float(np.nanpercentile(G, 90))
    print(f"Ambang front: {thr:.4f} C/km" + ("" if a.ambang else " (persentil ke-90)"))
    valid = np.isfinite(G)
    hit = (G > thr) & valid
    mon = t.month.values
    def freq(sel):
        n = valid[sel].sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(n > 0, 100.0 * hit[sel].sum(axis=0) / n, np.nan)
    F_all, F_djf, F_jja = freq(slice(None)), freq(np.isin(mon, [12, 1, 2])), freq(np.isin(mon, [6, 7, 8]))
    Gm = np.nanmean(G, axis=0)

    # ---- web: frekuensi front
    blobs = [q16(x)[0] for x in (F_all, F_djf, F_jja)]
    np.concatenate([b.ravel() for b in blobs]).tofile(os.path.join(a.web, "sst_front.bin"))
    sc = [q16(x)[1] for x in (F_all, F_djf, F_jja)]
    json.dump({"sumber": "OSTIA reprocessed (SST_GLO_SST_L4_REP_OBSERVATIONS_010_011), 2007-2012",
               "metode": f"|grad SST| setelah filter median 3x3 > {thr:.4f} C/km", "ambang_C_per_km": thr,
               "nx": len(lon), "ny": len(lat), "lon0": float(lon[0]), "lat0": float(lat[0]),
               "dlon": float(np.mean(np.diff(lon))), "dlat": float(np.mean(np.diff(lat))),
               "variabel": ["frek_semua", "frek_DJF", "frek_JJA"], "skala": sc, "satuan": "% hari",
               "urutan": "variabel, baris (selatan ke utara), kolom"},
              open(os.path.join(a.web, "sst_front.json"), "w"), indent=1)

    # ---- web: SST bulanan 0,1 derajat
    da = xr.DataArray(sst, coords={"time": t, "lat": lat, "lon": lon}, dims=("time", "lat", "lon"))
    mm = da.resample(time="1MS").mean().coarsen(lat=2, lon=2, boundary="trim").mean()
    q, s = q16(mm.values, 28.0)
    q.tofile(os.path.join(a.web, "sst_bulanan.bin"))
    json.dump({"sumber": "OSTIA reprocessed, rata-rata bulanan, blok 2x2 (0,1 derajat)", "nx": mm.sizes["lon"], "ny": mm.sizes["lat"],
               "nt": mm.sizes["time"], "lon0": float(mm.lon[0]), "lat0": float(mm.lat[0]),
               "dlon": float(np.mean(np.diff(mm.lon))), "dlat": float(np.mean(np.diff(mm.lat))),
               "bulan": [str(x)[:7] for x in mm.time.values], "scale": s, "offset": 28.0, "satuan": "C",
               "urutan": "t, baris (selatan ke utara), kolom"},
              open(os.path.join(a.web, "sst_bulanan.json"), "w"), indent=1)

    # ---- S dari layer TPXO di sel terdekat
    gm = json.load(open(os.path.join(a.web, "grid.json")))
    N = gm["nx"] * gm["ny"]
    lay = np.fromfile(os.path.join(a.web, "layers.bin"), dtype="<i2")
    ids = [L["id"] for L in gm["layers"]]
    k = ids.index("S"); Sq = lay[k * N:(k + 1) * N].astype(float)
    S = np.where(Sq == -32768, np.nan, Sq * gm["layers"][k]["scale"]).reshape(gm["ny"], gm["nx"])
    LO, LA = np.meshgrid(lon, lat)
    ci = np.clip(np.round((LO - gm["lon0"]) / gm["dlon"]).astype(int), 0, gm["nx"] - 1)
    ri = np.clip(np.round((LA - gm["lat0"]) / gm["dlat"]).astype(int), 0, gm["ny"] - 1)
    S_on = S[ri, ci]
    ok = np.isfinite(S_on) & np.isfinite(F_all)
    bins = np.arange(1.0, 5.01, 0.25)
    cls = np.digitize(S_on[ok], bins)
    rows = []
    for b in range(1, len(bins)):
        m = cls == b
        if m.sum() < 20:
            continue
        rows.append(dict(S_bawah=bins[b - 1], S_atas=bins[b], n_sel=int(m.sum()),
                         frek_front_semua=np.nanmean(F_all[ok][m]), frek_front_DJF=np.nanmean(F_djf[ok][m]),
                         frek_front_JJA=np.nanmean(F_jja[ok][m]), gradSST_rata_C_per_km=np.nanmean(Gm[ok][m])))
    fv = pd.DataFrame(rows)
    fv.to_csv(os.path.join(a.out, "front_vs_S.csv"), index=False, float_format="%.4f")
    print(fv.round(3).to_string(index=False))

    # ---- sepanjang sumbu
    pr = pd.read_csv(a.profil); pr = pr[pr.con == "m2"]
    djf = np.nanmean(sst[np.isin(mon, [12, 1, 2])], axis=0); jja = np.nanmean(sst[np.isin(mon, [6, 7, 8])], axis=0)
    out = []
    for _, r in pr.iterrows():
        i, j = int(np.abs(lon - r.lon).argmin()), int(np.abs(lat - r.lat).argmin())
        sl = (slice(max(j - 1, 0), j + 2), slice(max(i - 1, 0), i + 2))       # rata-rata 3x3 sel (~15 km)
        U = r.Ua_amp_m2s / r.H_m
        out.append(dict(s_km=r.s_km, lon=r.lon, lat=r.lat, sst_DJF=np.nanmean(djf[sl]), sst_JJA=np.nanmean(jja[sl]),
                        gradSST_C_per_km=np.nanmean(Gm[sl]), frek_front_semua=np.nanmean(F_all[sl]),
                        frek_front_DJF=np.nanmean(F_djf[sl]), frek_front_JJA=np.nanmean(F_jja[sl]),
                        S_sumbu=np.log10(r.H_m / U ** 3), U_sumbu_ms=U))
    pd.DataFrame(out).to_csv(os.path.join(a.out, "front_sumbu.csv"), index=False, float_format="%.4f")
    print("Selesai.")


if __name__ == "__main__":
    main()
