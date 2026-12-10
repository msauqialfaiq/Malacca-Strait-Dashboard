#!/usr/bin/env python3
"""
20_stasiun.py - ospan-malaka-dashboard

Analisis muka laut jam-an UHSLC (keluaran 03_unduh_uhslc.py) per stasiun.

Langkah
  1. Baca jam-an, buang nilai isi -32767, bila ada beberapa versi pada jam yang sama ambil yang pertama.
  2. Analisis harmonik UTide per tahun kalender (>= MIN_HARI hari data), OLS, tanpa SA/SSA (siklus musiman
     dibiarkan di residu) dan trend=False (tren per tahun ikut menyerap siklus tahunan bila diaktifkan).
  3. Kendali mutu spike: residu > SPIKE_SIGMA x simpangan baku robust (MAD) dibuang, lalu UTide diulang.
  4. Konstanta tiap konstituen = rata-rata vektor antartahun; ketidakpastian = simpangan baku antartahun
     (amplitudo, m; fase, derajat) bila >= 2 tahun.
  5. Residu jam-an = observasi - rekonstruksi UTide tahun itu (rerata tiap tahun = 0); rata-rata harian bila >= 20 jam.
  6. Siklus musiman: fit residu harian = a0 + Sa (365,25 hari) + Ssa (182,625 hari); bulan puncak dari fase Sa.
  7. Lag-korelasi residu harian antarstasiun, lag -30..30 hari.
  8. Posisi stasiun pada sumbu selat (s_km, jarak ke sumbu) dari data/sumbu/sumbu.csv (21_sumbu.py).
  9. Bila --tpxo diberikan: konstanta TPXO10 di sel laut terdekat untuk validasi.

Keluaran (data/stasiun/): stasiun.csv, harmonik.csv, residu_harian.csv, siklus_tahunan.csv, lagkorelasi.csv,
                          banding_tpxo.csv (opsional)

Pemakaian:
  python scripts/20_stasiun.py --uhslc data/uhslc --sumbu data/sumbu --tpxo "C:/.../tpxo10_malaka_subset9.nc" --out data/stasiun
"""
import argparse
import os
import warnings

import numpy as np
import pandas as pd
import utide

warnings.filterwarnings("ignore")
MIN_HARI, SPIKE_SIGMA = 300, 5.0
KONST = ["M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1", "M4", "MS4"]
LAT0 = 3.5
KX, KY = 111.32 * np.cos(np.radians(LAT0)), 110.57


def baca(path):
    d = pd.read_csv(path, usecols=["time", "sea_level"])
    d = d[d.sea_level != -32767]
    t = pd.to_datetime(d.time, utc=True).dt.tz_localize(None)
    s = pd.Series(d.sea_level.values / 1000.0, index=t).groupby(level=0).first()
    return s.asfreq("h")


def utide_tahun(x, lat):
    kw = dict(lat=lat, method="ols", conf_int="linear", trend=False, verbose=False)
    ok = x.dropna()
    c = utide.solve(ok.index.values, ok.values, constit="auto", **kw)
    names = [n for n in c.name if n not in ("SA", "SSA")]
    return utide.solve(ok.index.values, ok.values, constit=names, **kw)


def analisis(s, lat):
    """UTide per tahun dengan satu putaran pembuangan spike. Kembalikan coefs, prediksi, jumlah spike."""
    coefs, preds, n_spike = {}, [], 0
    for th, x in s.groupby(s.index.year):
        if x.notna().sum() < 24 * MIN_HARI:
            continue
        c = utide_tahun(x, lat)
        p = pd.Series(utide.reconstruct(x.index.values, c, verbose=False).h, index=x.index)
        r = x - p
        mad = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
        bad = (r - np.nanmedian(r)).abs() > SPIKE_SIGMA * mad
        if bad.any():
            n_spike += int(bad.sum()); x = x.mask(bad); s.loc[x.index] = x
            c = utide_tahun(x, lat)
            p = pd.Series(utide.reconstruct(x.index.values, c, verbose=False).h, index=x.index)
        coefs[th] = c; preds.append(p)
    return coefs, pd.concat(preds).reindex(s.index), n_spike


def rata_vektor(coefs):
    out = []
    for k in KONST:
        z = [c.A[list(c.name).index(k)] * np.exp(-1j * np.radians(c.g[list(c.name).index(k)])) for c in coefs.values() if k in list(c.name)]
        if not z:
            continue
        z = np.array(z); zm = z.mean()
        dg = np.degrees(np.angle(z / zm))
        out.append(dict(konstituen=k, amp_m=abs(zm), fase_deg=np.mod(-np.degrees(np.angle(zm)), 360),
                        amp_ci_m=np.abs(z).std(ddof=1) if len(z) > 1 else np.nan,
                        fase_ci_deg=dg.std(ddof=1) if len(z) > 1 else np.nan, n_tahun=len(z)))
    return out


def siklus(y):
    y = y.dropna()
    t = (y.index - pd.Timestamp("2000-01-01")).days.values.astype(float)
    w1, w2 = 2 * np.pi / 365.25, 2 * np.pi / 182.625
    X = np.c_[np.ones_like(t), np.cos(w1 * t), np.sin(w1 * t), np.cos(w2 * t), np.sin(w2 * t)]
    b, *_ = np.linalg.lstsq(X, y.values, rcond=None)
    doy = (np.arctan2(b[2], b[1]) / w1) % 365.25                              # hari setelah 1 Januari 2000
    puncak = (pd.Timestamp("2000-01-01") + pd.Timedelta(days=float(doy))).month
    return dict(amp_Sa_m=np.hypot(b[1], b[2]), amp_Ssa_m=np.hypot(b[3], b[4]), bulan_puncak_Sa=puncak,
                var_dijelaskan=1 - np.var(y.values - X @ b) / np.var(y.values))


def proyeksi(lon, lat, sumbu):
    x, y = (sumbu.lon.values - lon) * KX, (sumbu.lat.values - lat) * KY
    d = np.hypot(x, y); k = d.argmin()
    return sumbu.s_km.iloc[k], d[k]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--uhslc", default="data/uhslc")
    ap.add_argument("--sumbu", default="data/sumbu")
    ap.add_argument("--tpxo", default=None)
    ap.add_argument("--mulai", default="2007-01-01")
    ap.add_argument("--akhir", default="2012-12-31 23:00")
    ap.add_argument("--out", default="data/stasiun")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    meta = pd.read_csv(os.path.join(a.uhslc, "stasiun.csv"))
    sumbu = pd.read_csv(os.path.join(a.sumbu, "sumbu.csv"))
    idx = pd.date_range(a.mulai, a.akhir, freq="h")
    st_rows, harm, res_d, cyc = [], [], {}, []
    for _, m in meta.iterrows():
        s = baca(os.path.join(a.uhslc, m.berkas)).reindex(idx)
        n_valid0 = int(s.notna().sum())
        coefs, pred, n_spike = analisis(s, m.lat)
        r = s - pred
        day = r.resample("1D").agg(["mean", "count"])
        res_d[m.nama] = day["mean"].where(day["count"] >= 20)
        sk, dk = proyeksi(m.lon, m.lat, sumbu)
        st_rows.append(dict(stasiun=m.nama, uhslc_id=m.uhslc_id, lat=m.lat, lon=m.lon, s_km=sk, jarak_ke_sumbu_km=dk,
                            gap_persen=100 * (1 - n_valid0 / len(idx)), spike=n_spike,
                            tahun=" ".join(str(y) for y in coefs), n_tahun=len(coefs)))
        for h in rata_vektor(coefs):
            harm.append(dict(stasiun=m.nama, **h))
        cyc.append(dict(stasiun=m.nama, **siklus(res_d[m.nama])))
        print(f"{m.nama:15s} s={sk:5.0f} km  tahun={len(coefs)}  spike={n_spike}  gap={st_rows[-1]['gap_persen']:.1f}%")
    st = pd.DataFrame(st_rows).sort_values("s_km")
    H = pd.DataFrame(harm)
    amp = H.pivot(index="stasiun", columns="konstituen", values="amp_m")
    st["formzahl_F"] = st.stasiun.map((amp.K1 + amp.O1) / (amp.M2 + amp.S2))
    st.to_csv(os.path.join(a.out, "stasiun.csv"), index=False, float_format="%.4f")
    H.to_csv(os.path.join(a.out, "harmonik.csv"), index=False, float_format="%.5f")
    R = pd.DataFrame(res_d)[st.stasiun.tolist()]; R.index.name = "tanggal"
    R.to_csv(os.path.join(a.out, "residu_harian.csv"), float_format="%.4f")
    pd.DataFrame(cyc).to_csv(os.path.join(a.out, "siklus_tahunan.csv"), index=False, float_format="%.4f")

    # ---- lag-korelasi (B tertinggal dari A sebesar lag hari bila lag > 0)
    lagrows, names = [], st.stasiun.tolist()
    for i, A in enumerate(names):
        for B in names[i + 1:]:
            best = (np.nan, 0)
            for L in range(-30, 31):
                x, y = R[A], R[B].shift(-L)
                ok = x.notna() & y.notna()
                if ok.sum() < 200:
                    continue
                c = np.corrcoef(x[ok], y[ok])[0, 1]
                if np.isnan(best[0]) or abs(c) > abs(best[0]):
                    best = (c, L)
            lagrows.append(dict(stasiun_A=A, stasiun_B=B, r_maks=best[0], lag_hari=best[1]))
    pd.DataFrame(lagrows).to_csv(os.path.join(a.out, "lagkorelasi.csv"), index=False, float_format="%.4f")

    # ---- validasi TPXO (opsional)
    if a.tpxo:
        import netCDF4
        n = netCDF4.Dataset(a.tpxo); lon, lat = n["lon"][:].data, n["lat"][:].data; hz = np.ma.filled(n["hz"][:], 0)
        LO, LA = np.meshgrid(lon, lat); wet = hz > 0
        rows = []
        for _, s in st.iterrows():
            d = np.where(wet, np.hypot((LO - s.lon) * KX, (LA - s.lat) * KY), np.inf); j, i = np.unravel_index(d.argmin(), d.shape)
            for k in ("M2", "S2", "K1", "O1"):
                o = H[(H.stasiun == s.stasiun) & (H.konstituen == k)]
                if o.empty or f"h_re_{k.lower()}" not in n.variables:
                    continue
                z = complex(n[f"h_re_{k.lower()}"][j, i], n[f"h_im_{k.lower()}"][j, i])
                At, Gt = abs(z), np.mod(np.degrees(np.arctan2(-z.imag, z.real)), 360)
                Ao, Go = o.amp_m.iloc[0], o.fase_deg.iloc[0]
                zo, zt = Ao * np.exp(-1j * np.radians(Go)), At * np.exp(-1j * np.radians(Gt))
                rows.append(dict(stasiun=s.stasiun, konstituen=k, amp_obs_m=Ao, amp_tpxo_m=At, rasio_amp=At / Ao,
                                 fase_obs_deg=Go, fase_tpxo_deg=Gt, beda_fase_deg=(Gt - Go + 180) % 360 - 180,
                                 beda_vektor_m=abs(zt - zo), jarak_sel_km=d[j, i]))
        pd.DataFrame(rows).to_csv(os.path.join(a.out, "banding_tpxo.csv"), index=False, float_format="%.4f")
        print(pd.DataFrame(rows).query("konstituen == 'M2'")[["stasiun", "amp_obs_m", "amp_tpxo_m", "beda_fase_deg"]].round(3).to_string(index=False))
    print(pd.DataFrame(cyc).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
