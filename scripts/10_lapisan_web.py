#!/usr/bin/env python3
"""
10_lapisan_web.py - ospan-malaka-dashboard (Selat Malaka)

Mengubah potongan TPXO10 (keluaran 00_potong_tpxo.py) menjadi berkas kecil yang dibaca WebGIS (index.html):

  data/web/grid.json        metadata grid, skala kuantisasi, daftar layer, konstanta astronomi + tabel koreksi nodal
  data/web/layers.bin       layer turunan (int16): kedalaman, amplitudo & fase M2/S2/K1/O1, U_hat M2,
                            S = log10(h/U_hat^3), Formzahl F, sumbu elips M2
  data/web/con_<c>.bin      per konstituen (int16): h_re, h_im (m), u_re, u_im, v_re, v_im (m/s, kecepatan rata-rata kedalaman)

Prediksi di peramban:  eta(t) = sum_c f_c(t) * Re[ h_c * exp(i*theta_c(t)) ],
theta_c(t) = omega_c * t + phase0_c + u_c(t)   (konvensi OTIS/TPXO, dihitung dengan pyTMD.constituents.arguments).

Pemakaian:
  pip install numpy netCDF4 pyTMD
  python scripts/10_lapisan_web.py --subset "C:/Users/MP2BP/OSPAN/tpxo_subset/tpxo10_malaka_subset9.nc" --out data/web
"""
import argparse
import datetime as dt
import json
import os

import numpy as np
import netCDF4
import pyTMD.constituents as pc

HMIN = 2.0   # m, sel lebih dangkal dianggap darat untuk kecepatan


def load(path):
    with netCDF4.Dataset(path) as n:
        lon, lat = n["lon"][:].data.astype(float), n["lat"][:].data.astype(float)
        hz = np.ma.filled(n["hz"][:], 0.0).astype(float)
        cons = sorted({k.split("_")[-1] for k in n.variables if k.startswith("h_re_")},
                      key=lambda c: ["m2", "s2", "n2", "k2", "k1", "o1", "p1", "q1", "m4"].index(c)
                      if c in ["m2", "s2", "n2", "k2", "k1", "o1", "p1", "q1", "m4"] else 99)
        d = {c: {k: np.ma.filled(n[f"{k}_re_{c}"][:], 0.0) + 1j * np.ma.filled(n[f"{k}_im_{c}"][:], 0.0)
                 for k in ("h", "U", "V")} for c in cons}
    return lon, lat, hz, cons, d


def amp_pha(z):
    return np.abs(z), np.mod(np.degrees(np.arctan2(-z.imag, z.real)), 360.0)


def ellipse(u, v):
    """Sumbu panjang, sumbu pendek (bertanda: + berlawanan jarum jam), inklinasi (deg dari timur)."""
    wp, wm = (u + 1j * v) / 2, (np.conj(u) + 1j * np.conj(v)) / 2
    a, b = np.abs(wp) + np.abs(wm), np.abs(wp) - np.abs(wm)
    inc = np.mod(np.degrees(0.5 * (np.angle(wp) + np.angle(wm))), 180.0)
    return a, b, inc


def q16(arr, wet):
    """Kuantisasi ke int16; NaN/darat = -32768. Kembalikan (int16, skala)."""
    x = np.where(wet & np.isfinite(arr), arr, np.nan)
    m = np.nanmax(np.abs(x)) if np.isfinite(x).any() else 1.0
    s = (m / 32000.0) if m > 0 else 1.0
    out = np.where(np.isfinite(x), np.round(x / s), -32768).astype("<i2")
    return out, float(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subset", required=True)
    ap.add_argument("--out", default="data/web")
    ap.add_argument("--mulai", default="2020-01-01")
    ap.add_argument("--akhir", default="2031-01-01")
    ap.add_argument("--batnas", default=None, help="folder berisi batnas.json/batnas.bin dari 11_batnas_web.py (opsional)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lon, lat, hz, cons, d = load(a.subset)
    wet = hz > 0
    wetu = hz > HMIN
    H = np.where(wetu, hz, np.nan)
    print(f"grid {hz.shape}, konstituen {cons}")

    # ---- layer turunan
    L = {"hz": np.where(wet, hz, np.nan)}
    for c in [c for c in ("m2", "s2", "k1", "o1") if c in d]:
        L[f"amp_{c}"], L[f"pha_{c}"] = amp_pha(d[c]["h"])
    um, vm = d["m2"]["U"] / H, d["m2"]["V"] / H
    ea, eb, ei = ellipse(um, vm)
    L["uhat_m2"], L["emin_m2"], L["einc_m2"] = ea, eb, ei
    with np.errstate(divide="ignore", invalid="ignore"):
        L["S"] = np.log10(hz / ea ** 3)
        if all(c in d for c in ("m2", "s2", "k1", "o1")):
            L["F"] = (L["amp_k1"] + L["amp_o1"]) / (L["amp_m2"] + L["amp_s2"])
    # ---- kedalaman BATNAS dirata-rata ke sel TPXO, dan S dengan h BATNAS (opsional)
    if a.batnas and os.path.exists(os.path.join(a.batnas, "batnas.json")):
        bm = json.load(open(os.path.join(a.batnas, "batnas.json")))
        bq = np.fromfile(os.path.join(a.batnas, "batnas.bin"), dtype="<i2").reshape(bm["ny"], bm["nx"])
        bd = np.where(bq == -32768, np.nan, bq * bm["scale"])
        hb = np.full(hz.shape, np.nan)
        LA, LO = np.meshgrid(lat, lon, indexing="ij")
        half = 0.5 * float(np.mean(np.diff(lon)))
        for r in range(len(lat)):
            for c in range(len(lon)):
                if not wet[r, c]:
                    continue
                i0 = int(np.ceil((LO[r, c] - half - bm["lon0"]) / bm["dlon"])); i1 = int(np.floor((LO[r, c] + half - bm["lon0"]) / bm["dlon"]))
                j0 = int(np.ceil((LA[r, c] - half - bm["lat0"]) / bm["dlat"])); j1 = int(np.floor((LA[r, c] + half - bm["lat0"]) / bm["dlat"]))
                if i1 < 0 or j1 < 0 or i0 >= bm["nx"] or j0 >= bm["ny"]:
                    continue
                blk = bd[max(j0, 0):j1 + 1, max(i0, 0):i1 + 1]
                if np.isfinite(blk).any():
                    hb[r, c] = np.nanmean(blk)
        L["hz_batnas"] = hb
        with np.errstate(divide="ignore", invalid="ignore"):
            L["S_batnas"] = np.log10(hb / ea ** 3)
        print(f"BATNAS dipakai: {np.isfinite(hb).sum()} sel")
    meta_layers, blob = [], []
    for k, v in L.items():
        q, s = q16(v, wet if k in ("hz", "hz_batnas") or k.startswith(("amp", "pha")) else wetu)
        meta_layers.append({"id": k, "scale": s}); blob.append(q)
    np.concatenate([b.ravel() for b in blob]).tofile(os.path.join(a.out, "layers.bin"))

    # ---- konstituen (kecepatan = transpor / kedalaman)
    cmeta = []
    for c in cons:
        u, v = d[c]["U"] / H, d[c]["V"] / H
        parts = {"h_re": d[c]["h"].real, "h_im": d[c]["h"].imag, "u_re": u.real, "u_im": u.imag, "v_re": v.real, "v_im": v.imag}
        sc, arrs = {}, []
        for k, x in parts.items():
            q, s = q16(x, wet if k.startswith("h") else wetu); sc[k] = s; arrs.append(q)
        np.concatenate([x.ravel() for x in arrs]).tofile(os.path.join(a.out, f"con_{c}.bin"))
        cmeta.append({"id": c, "scale": sc})

    # ---- astronomi (pyTMD, konvensi OTIS): theta = omega*t + phase0 + pu, t = hari sejak 1992-01-01
    _, phase0, omega, _, _ = pc._constituent_parameters(cons)
    d0 = dt.date(1992, 1, 1)
    t0 = (dt.date.fromisoformat(a.mulai) - d0).days
    t1 = (dt.date.fromisoformat(a.akhir) - d0).days
    tt = np.arange(t0, t1 + 1, 5.0)
    pu, pf, _ = pc.arguments(tt + 48622.0, cons, corrections="OTIS")
    meta = {
        "sumber": "TPXO10-atlas v2 1/30 deg (Egbert & Erofeeva, OSU), dipotong 00_potong_tpxo.py",
        "dibuat": dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "nx": len(lon), "ny": len(lat), "lon0": lon[0], "lat0": lat[0],
        "dlon": float(np.mean(np.diff(lon))), "dlat": float(np.mean(np.diff(lat))),
        "urutan": "baris = lintang (selatan ke utara), kolom = bujur (barat ke timur)",
        "layers": meta_layers, "konstituen": cmeta,
        "astro": {"epoch": "1992-01-01T00:00:00Z", "omega_rad_per_hari": (np.array(omega) * 86400).tolist(),
                  "phase0_rad": np.array(phase0).tolist(), "nodal_t0_hari": float(tt[0]), "nodal_dt_hari": 5.0,
                  "pu_rad": np.round(pu, 6).tolist(), "pf": np.round(pf, 6).tolist()},
        "hmin_kecepatan_m": HMIN,
    }
    with open(os.path.join(a.out, "grid.json"), "w") as f:
        json.dump(meta, f, separators=(",", ":"))
    tot = sum(os.path.getsize(os.path.join(a.out, x)) for x in os.listdir(a.out))
    print(f"Selesai: {a.out} ({tot/1e6:.1f} MB)")


if __name__ == "__main__":
    main()
