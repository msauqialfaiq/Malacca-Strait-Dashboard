#!/usr/bin/env python3
"""
21_sumbu.py - ospan-malaka-dashboard

Sumbu Selat Malaka, penampang melintang, dan profil pasut TPXO10 sepanjang sumbu.

1. Sumbu = garis tengah alur dari mulut utara (Laut Andaman) ke Selat Singapura, dari titik-titik WAYPOINT,
   diinterpolasi tiap DS km (jarak dihitung pada bidang lokal km).
2. Di tiap titik sumbu dibuat penampang tegak lurus sumbu, dicuplik tiap 1 km ke kedua sisi sampai sel darat
   pertama (hz <= 0) atau MAKS_SISI km. Sel laut di penampang dirata-rata:
     eta  = rata-rata elevasi kompleks h (m)
     Ua   = rata-rata transpor sejajar sumbu (U*tx + V*ty), m2/s, positif ke tenggara
     H    = rata-rata kedalaman hz (m)
3. Dekomposisi gelombang datang (+, ke tenggara) dan pantul (-):  eta_pm = (eta +- Ua / sqrt(gH)) / 2,
   r = |eta-| / |eta+|  (0 = progresif, 1 = berdiri). Beda fase elevasi-arus = G(Ua) - G(eta).
4. Fit dua gelombang: eta(x) = A exp(-ikx) + B exp(ikx), A dan B kompleks, lambda dicari pada grid 400-2500 km.
5. Ringkasan per zona (utara/tengah/selatan) dan titik sumbu terdekat Dumai.

Konvensi TPXO: eta(t) = Re[h exp(i w t)], fase lag G = atan2(-Im h, Re h).

Pemakaian:
  python scripts/21_sumbu.py --tpxo "C:/Users/MP2BP/OSPAN/tpxo_subset/tpxo10_malaka_subset9.nc" --out data/sumbu
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import netCDF4

G = 9.81
PER = {"m2": 12.4206012, "s2": 12.0, "n2": 12.65834824, "k2": 11.96723479,
       "k1": 23.93446966, "o1": 25.81934166, "p1": 24.06589016, "q1": 26.868350}
# garis tengah alur (lon, lat), dipilih dari peta kedalaman TPXO/BATNAS
WAYPOINT = [(97.80, 6.00), (98.70, 5.10), (99.60, 4.25), (100.30, 3.45), (100.95, 2.80), (101.60, 2.25),
            (102.30, 1.85), (102.90, 1.55), (103.45, 1.25), (103.85, 1.15), (104.25, 1.20)]
DS, MAKS_SISI = 3.0, 250.0
DUMAI = (101.45, 1.69)
ZONA = [("utara", 0, 300), ("tengah", 300, 600), ("selatan", 600, 1e9)]
LAT0 = 3.5                                     # lintang acuan bidang lokal km
KX, KY = 111.32 * np.cos(np.radians(LAT0)), 110.57


def lag(z):
    return np.mod(np.degrees(np.arctan2(-np.imag(z), np.real(z))), 360.0)


def wrap180(d):
    return (np.asarray(d) + 180.0) % 360.0 - 180.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tpxo", required=True)
    ap.add_argument("--out", default="data/sumbu")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    n = netCDF4.Dataset(a.tpxo)
    lon, lat = n["lon"][:].data, n["lat"][:].data
    hz = np.ma.filled(n["hz"][:], 0.0)
    cons = [c for c in PER if f"h_re_{c}" in n.variables]
    C = {c: {k: np.ma.filled(n[f"{k}_re_{c}"][:], 0.0) + 1j * np.ma.filled(n[f"{k}_im_{c}"][:], 0.0) for k in ("h", "U", "V")} for c in cons}
    dlon, dlat = np.mean(np.diff(lon)), np.mean(np.diff(lat))
    cell = lambda x, y: (int(round((y - lat[0]) / dlat)), int(round((x - lon[0]) / dlon)))

    # ---- sumbu: interpolasi tiap DS km
    W = np.array(WAYPOINT)
    X, Y = (W[:, 0] - W[0, 0]) * KX, (W[:, 1] - W[0, 1]) * KY
    seg = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Y)))]
    s = np.arange(0, seg[-1] + 1e-6, DS)
    xs, ys = np.interp(s, seg, X), np.interp(s, seg, Y)
    tx, ty = np.gradient(xs), np.gradient(ys)
    nrm = np.hypot(tx, ty); tx, ty = tx / nrm, ty / nrm          # arah sumbu (timur, utara), ke tenggara
    plon, plat = W[0, 0] + xs / KX, W[0, 1] + ys / KY

    rows, sec = [], []
    for i in range(len(s)):
        nx_, ny_ = -ty[i], tx[i]                                      # normal (kiri arah sumbu)
        pts = []
        for sign in (1, -1):
            for d in np.arange(0 if sign == 1 else 1, MAKS_SISI + 1, 1.0):
                x, y = xs[i] + sign * d * nx_, ys[i] + sign * d * ny_
                r_, c_ = cell(W[0, 0] + x / KX, W[0, 1] + y / KY)
                if not (0 <= r_ < len(lat) and 0 <= c_ < len(lon)) or hz[r_, c_] <= 0:
                    break
                pts.append((r_, c_))
        pts = list(dict.fromkeys(pts))                                # sel unik
        if not pts:
            continue
        rr, cc = np.array(pts).T
        H = hz[rr, cc].mean()
        sec.append(dict(s_km=s[i], lon=plon[i], lat=plat[i], tx=tx[i], ty=ty[i], lebar_km=len(pts) * 1.0 * 1, H_m=H, n_sel=len(pts)))
        for c in cons:
            eta = C[c]["h"][rr, cc].mean()
            Ua = (C[c]["U"][rr, cc] * tx[i] + C[c]["V"][rr, cc] * ty[i]).mean()
            c0 = np.sqrt(G * H)
            ep, em = 0.5 * (eta + Ua / c0), 0.5 * (eta - Ua / c0)
            d = wrap180(lag(Ua) - lag(eta))
            rows.append(dict(con=c, s_km=s[i], lon=plon[i], lat=plat[i], H_m=H, amp_m=abs(eta), pha_deg=lag(eta),
                             Ua_amp_m2s=abs(Ua), Ua_pha_deg=lag(Ua), U_ms=abs(Ua) / H, eta_plus=abs(ep), eta_minus=abs(em),
                             r=abs(em) / abs(ep), dphi_deg=float(d), dphi_lipat=float(min(abs(d), 180 - abs(d))), _eta=eta))
    sec = pd.DataFrame(sec)
    P = pd.DataFrame(rows)
    P["S"] = np.log10(P.H_m / P.U_ms ** 3)
    out_p, fits, curves = [], [], []
    for c, d in P.groupby("con", sort=False):
        d = d.sort_values("s_km").copy()
        d["pha_unwrap"] = np.degrees(np.unwrap(np.radians(d.pha_deg.values)))
        d["pha_unwrap"] -= d.pha_unwrap.iloc[0]
        x, eta = d.s_km.values, d._eta.values
        best = None
        for lam in np.arange(400, 2501, 10):
            k = 2 * np.pi / lam
            M = np.column_stack([np.exp(-1j * k * x), np.exp(1j * k * x)])
            coef, *_ = np.linalg.lstsq(M, eta, rcond=None)
            res = eta - M @ coef
            rms = np.sqrt(np.mean(np.abs(res) ** 2) / 2)              # rms elevasi dalam waktu
            if best is None or rms < best[0]:
                best = (rms, lam, coef, M @ coef)
        rms, lam, coef, fit = best
        fits.append(dict(con=c, lambda_km=lam, amp_dari_utara_m=abs(coef[0]), amp_dari_selatan_m=abs(coef[1]),
                         rasio_selatan_utara=abs(coef[1]) / abs(coef[0]), rms_m=rms, amp_rata_m=d.amp_m.mean()))
        fph = np.degrees(np.unwrap(np.radians(lag(fit)))); fph -= fph[0]
        curves.append(pd.DataFrame(dict(con=c, s_km=x, amp_tpxo_m=np.abs(eta), amp_fit_m=np.abs(fit),
                                        fase_tpxo_rel_deg=d.pha_unwrap.values, fase_fit_rel_deg=fph)))
        out_p.append(d.drop(columns="_eta"))
    P = pd.concat(out_p)
    P.to_csv(os.path.join(a.out, "profil.csv"), index=False, float_format="%.5f")
    sec.to_csv(os.path.join(a.out, "sumbu.csv"), index=False, float_format="%.5f")
    pd.DataFrame(fits).to_csv(os.path.join(a.out, "fit_dua_gelombang.csv"), index=False, float_format="%.4f")
    pd.concat(curves).to_csv(os.path.join(a.out, "kurva_fit.csv"), index=False, float_format="%.5f")

    # ---- zona & Dumai (M2)
    m2 = P[P.con == "m2"].copy()
    cm2 = pd.concat(curves).query("con == 'm2'")
    zs = []
    for nama, z0, z1 in ZONA:
        z = m2[(m2.s_km >= z0) & (m2.s_km < z1)]
        g = np.polyfit(z.s_km, z.pha_unwrap, 1)[0] * 100.0                    # derajat per 100 km
        Hm = z.H_m.mean()
        cz = cm2[(cm2.s_km >= z0) & (cm2.s_km < z1)]
        zs.append(dict(zona=nama, s_km=f"{int(z.s_km.min())}-{int(z.s_km.max())}", H_rata_m=Hm, gradien_fase_deg_per_100km=g,
                       lambda_semu_km=36000.0 / g, lambda_teori_km=np.sqrt(G * Hm) * PER["m2"] * 3.6,
                       r_median=z.r.median(), r_p90=z.r.quantile(0.9), dphi_median_deg=z.dphi_lipat.median(),
                       amp_rata_m=z.amp_m.mean(), amp_maks_m=z.amp_m.max(), U_maks_ms=z.U_ms.max(),
                       rms_salah_fit_m=np.sqrt(np.mean((cz.amp_tpxo_m - cz.amp_fit_m) ** 2))))
    zs.append(dict(zona="seluruh", s_km=f"0-{int(m2.s_km.max())}", H_rata_m=m2.H_m.mean(), r_median=m2.r.median(),
                   r_p90=m2.r.quantile(0.9), dphi_median_deg=m2.dphi_lipat.median(), amp_rata_m=m2.amp_m.mean(),
                   amp_maks_m=m2.amp_m.max(), U_maks_ms=m2.U_ms.max(),
                   rms_salah_fit_m=np.sqrt(np.mean((cm2.amp_tpxo_m - cm2.amp_fit_m) ** 2))))
    pd.DataFrame(zs).to_csv(os.path.join(a.out, "zona.csv"), index=False, float_format="%.4f")
    dd = np.hypot((m2.lon - DUMAI[0]) * KX, (m2.lat - DUMAI[1]) * KY)
    k = dd.values.argmin(); rD = m2.iloc[k]
    pd.DataFrame([dict(s_km=rD.s_km, lon=rD.lon, lat=rD.lat, jarak_ke_dumai_km=dd.values[k], r=rD.r, dphi_lipat_deg=rD.dphi_lipat,
                       amp_m=rD.amp_m, U_ms=rD.U_ms, H_m=rD.H_m)]).to_csv(os.path.join(a.out, "dumai.csv"), index=False, float_format="%.4f")
    json.dump({"waypoint": WAYPOINT, "ds_km": DS, "maks_sisi_km": MAKS_SISI, "panjang_km": float(s[-1]), "lat_acuan": LAT0},
              open(os.path.join(a.out, "sumbu_meta.json"), "w"), indent=1)
    print(pd.DataFrame(fits).round(3).to_string(index=False))
    print(pd.DataFrame(zs).round(3).to_string(index=False))
    print(f"Dumai: s = {rD.s_km:.0f} km, jarak {dd.values[k]:.0f} km, r = {rD.r:.2f}, dphi = {rD.dphi_lipat:.0f} deg")


if __name__ == "__main__":
    main()
