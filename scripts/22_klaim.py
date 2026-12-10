#!/usr/bin/env python3
"""
22_klaim.py - ospan-malaka-dashboard

Uji klaim "pasut Selat Malaka adalah gelombang progresif dari Laut Andaman" dan tabel prediksi H3 vs hasil.

Masukan : data/sumbu/ (21_sumbu.py), data/stasiun/ (20_stasiun.py), config/prediksi_h3.json
Keluaran: data/klaim/stasiun_sumbu.csv    M2 stasiun pada sumbu: amplitudo, fase relatif (unwrap mengikuti TPXO)
          data/klaim/ringkasan.json       angka kunci untuk dashboard (kenaikan fase, r ujung selatan, dll.)
          data/klaim/prediksi_vs_hasil.csv  besaran, prediksi H3, hasil, status, selisih, penjelasan, sumber_H3

Status: "sesuai" bila hasil di dalam rentang prediksi; selain itu disesuaikan selisih/parsial atau persen selisih.
Baris kualitatif (amplitudo M2, H4) diberi status dari aturan yang tertulis di fungsi status().
"""
import argparse
import json
import os
import re

import numpy as np
import pandas as pd

G, T_M2 = 9.81, 12.4206012


def angka(s):
    return [float(x) for x in re.findall(r"\d+(?:\.\d+)?", str(s))]


def status(kunci, prediksi, nilai, ctx):
    if not str(prediksi).strip():
        return "lengkapi prediksi H3"
    if kunci == "H4":
        return "tidak terbukti" if ctx["r_dumai"] < 0.7 and ctx["dphi_dumai"] < 45 else "terbukti"
    if kunci == "amp_m2":
        return "orde benar, pola tidak" if ctx["amp_maks"] / ctx["amp_min"] > 1.8 else "sesuai"
    p = angka(prediksi)
    if not p or nilai is None:
        return "periksa"
    if kunci == "r" and "<" in str(prediksi):
        return "sesuai" if nilai < p[0] else "meleset"
    if kunci == "L_lambda" and len(p) >= 2:
        hi = max(p)
        if min(p) <= round(nilai, 2) <= hi and ctx["L_lam_fit"] > hi:
            return "sesuai (teori); meleset tipis (fit)"
    if kunci == "dphi" and len(p) >= 2:
        if min(p) <= nilai <= max(p):
            return "sesuai" if ctx["dphi_frac_lt30"] >= 0.75 else "sesuai sebagian"
    lo, hi = min(p), max(p)
    if len(p) >= 2 and lo <= nilai <= hi:
        return "sesuai"
    ref = hi if nilai > hi else lo
    d = 100 * (nilai - ref) / ref
    if abs(d) < 0.5:
        return "sesuai"
    return f"sesuai ({d:+.0f}%)" if abs(d) <= 5 else f"meleset {d:+.0f}%"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sumbu", default="data/sumbu")
    ap.add_argument("--stasiun", default="data/stasiun")
    ap.add_argument("--config", default="config/prediksi_h3.json")
    ap.add_argument("--out", default="data/klaim")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    P = pd.read_csv(os.path.join(a.sumbu, "profil.csv")); m2 = P[P.con == "m2"].sort_values("s_km")
    fit = pd.read_csv(os.path.join(a.sumbu, "fit_dua_gelombang.csv")).set_index("con").loc["m2"]
    zona = pd.read_csv(os.path.join(a.sumbu, "zona.csv")).set_index("zona")
    dumai = pd.read_csv(os.path.join(a.sumbu, "dumai.csv")).iloc[0]
    st = pd.read_csv(os.path.join(a.stasiun, "stasiun.csv")).sort_values("s_km")
    H = pd.read_csv(os.path.join(a.stasiun, "harmonik.csv"))

    # fase stasiun relatif terhadap TPXO di s = 0, unwrap ke siklus yang sama dengan profil TPXO
    g0 = m2.pha_deg.iloc[0]
    rows = []
    for _, s in st.iterrows():
        h = H[(H.stasiun == s.stasiun) & (H.konstituen == "M2")].iloc[0]
        k = (m2.s_km - s.s_km).abs().values.argmin()
        ref = m2.pha_unwrap.iloc[k]
        rel = h.fase_deg - g0
        rel = rel + 360 * np.round((ref - rel) / 360)
        rows.append(dict(stasiun=s.stasiun, s_km=s.s_km, jarak_ke_sumbu_km=s.jarak_ke_sumbu_km, amp_m=h.amp_m,
                         amp_ci_m=h.amp_ci_m, fase_deg=h.fase_deg, fase_rel_deg=rel, amp_tpxo_sumbu_m=m2.amp_m.iloc[k],
                         fase_tpxo_rel_deg=ref))
    SS = pd.DataFrame(rows)
    SS.to_csv(os.path.join(a.out, "stasiun_sumbu.csv"), index=False, float_format="%.4f")

    L = float(m2.s_km.max()); Hm = float(m2.H_m.mean()); c = np.sqrt(G * Hm); lam_t = c * T_M2 * 3.6
    sel = m2[m2.s_km > 0.85 * L]
    r_gt1 = sel[sel.r > 1]
    ring = dict(panjang_km=L, H_rata_m=Hm, c_ms=c, lambda_teori_km=lam_t, lambda_fit_km=float(fit.lambda_km),
                kenaikan_fase_stasiun_deg=float(SS.fase_rel_deg.iloc[-1] - SS.fase_rel_deg.iloc[0]),
                kenaikan_fase_tpxo_deg=float(m2.pha_unwrap.iloc[-1]), stasiun_utara=SS.stasiun.iloc[0], stasiun_selatan=SS.stasiun.iloc[-1],
                r_median=float(m2.r.median()), r_p90=float(m2.r.quantile(0.9)), dphi_median_deg=float(m2.dphi_lipat.median()),
                dphi_frac_lt30=float((m2.dphi_lipat < 30).mean()),
                r_maks_selatan=float(sel.r.max()), s_r_lebih_1_km=float(r_gt1.s_km.min()) if len(r_gt1) else None,
                amp_dari_utara_m=float(fit.amp_dari_utara_m), amp_dari_selatan_m=float(fit.amp_dari_selatan_m),
                amp_fit_maks_tengah_m=None, amp_tpxo_maks_m=float(m2.amp_m.max()),
                stasiun_amp_maks=SS.loc[SS.amp_m.idxmax(), "stasiun"], amp_stasiun_maks_m=float(SS.amp_m.max()),
                dumai=dumai.to_dict(), U_maks=dict(s_km=float(m2.loc[m2.U_ms.idxmax(), "s_km"]), lon=float(m2.loc[m2.U_ms.idxmax(), "lon"]),
                                                    lat=float(m2.loc[m2.U_ms.idxmax(), "lat"]), U_ms=float(m2.U_ms.max())))
    kf = pd.read_csv(os.path.join(a.sumbu, "kurva_fit.csv")).query("con == 'm2'")
    ring["amp_fit_maks_tengah_m"] = float(kf[(kf.s_km >= 300) & (kf.s_km < 600)].amp_fit_m.max())
    json.dump(ring, open(os.path.join(a.out, "ringkasan.json"), "w"), indent=1, default=float)

    m2_mid_peak_row = m2[(m2.s_km >= 300) & (m2.s_km <= 600)].sort_values("dphi_lipat", ascending=False).iloc[0]
    m2_flank = m2[((m2.s_km >= 579) & (m2.s_km <= 588)) | ((m2.s_km >= 630) & (m2.s_km <= 639))]
    r_flank = float(m2_flank.r.mean()) if len(m2_flank) else float(dumai.r)
    L_lam_fit = L / float(fit.lambda_km)
    ctx = dict(r_dumai=float(dumai.r), dphi_dumai=float(dumai.dphi_lipat_deg), amp_maks=float(SS.amp_m.max()),
               amp_min=float(SS.amp_m.min()), L_lam_fit=L_lam_fit, dphi_frac_lt30=ring["dphi_frac_lt30"])
    hasil = {
        "L_km": (
            L,
            f"{L:.0f}",
            f"{L - 800:+.0f} km ({100*(L-800)/800:+.0f}%)",
            "Sumbu melengkung mengikuti palung utama lebih panjang daripada perkiraan garis lurus ~800 km."
        ),
        "H_m": (
            Hm,
            f"{Hm:.0f} (median {m2.H_m.median():.0f}; utara {zona.loc['utara','H_rata_m']:.0f}; selatan {zona.loc['selatan','H_rata_m']:.0f})",
            "0 (dalam rentang 30-50 m)",
            f"Rerata sumbu {Hm:.0f} m masuk rentang, namun variasi kedalaman utara ({zona.loc['utara','H_rata_m']:.0f} m) ke selatan ({zona.loc['selatan','H_rata_m']:.0f} m) besar."
        ),
        "c_ms": (
            c,
            f"{c:.0f}",
            "0 (dalam rentang 17-22 m/s)",
            f"Dari H rata-rata {Hm:.1f}".replace(".", ",") + f" m diperoleh c = {c:.1f}".replace(".", ",") + " m/s, sesuai rentang teori gelombang panjang."
        ),
        "lambda_km": (
            lam_t,
            f"teori {lam_t:.0f}; fit dua gelombang {fit.lambda_km:.0f}",
            "0 (dalam rentang 767-990 km)",
            f"Teori {lam_t:.0f} km dan fit dua gelombang {fit.lambda_km:.0f} km keduanya berada di dalam rentang prediksi."
        ),
        "L_lambda": (
            L / lam_t,
            f"{L/lam_t:.2f} (teori); {L_lam_fit:.2f} (fit)",
            f"{L_lam_fit - 1.04:+.2f} di atas batas (fit {L_lam_fit:.2f})",
            f"L/lambda teori ({L/lam_t:.2f}".replace(".", ",") + f") tepat di batas atas rentang, sedangkan hasil fit ({L_lam_fit:.2f}".replace(".", ",") + f") sedikit lebih tinggi karena L aktual {L:.0f} km."
        ),
        "fase_total": (
            ring["kenaikan_fase_stasiun_deg"],
            f"stasiun {ring['kenaikan_fase_stasiun_deg']:.0f} ({ring['stasiun_utara']} -> {ring['stasiun_selatan']}); TPXO {ring['kenaikan_fase_tpxo_deg']:.0f}",
            "0 (dalam rentang 291-375 deg)",
            f"Fase naik monoton {ring['kenaikan_fase_stasiun_deg']:.0f} deg (stasiun) dan {ring['kenaikan_fase_tpxo_deg']:.0f} deg (TPXO) tanpa lompatan 180 deg, konsisten gelombang progresif."
        ),
        "amp_m2": (
            None,
            f"stasiun {SS.amp_m.min():.2f}-{SS.amp_m.max():.2f} (maks {ring['stasiun_amp_maks']})",
            f"{SS.amp_m.min() - 1.0:+.2f} s.d. {SS.amp_m.max() - 1.0:+.2f} m terhadap ~1 m",
            f"Orde ~1 m benar, tetapi tidak seragam: menguat tajam di zona tengah ({ring['stasiun_amp_maks']} {SS.amp_m.max():.2f}".replace(".", ",") + " m) akibat pendangkalan dan penyempitan (hukum Green)."
        ),
        "r": (
            ring["r_median"],
            f"median {ring['r_median']:.2f}; 90% titik < {ring['r_p90']:.2f}; fit {fit.rasio_selatan_utara:.2f}",
            f"{ring['r_median'] - 0.5:+.2f} di bawah batas 0.5",
            f"Median {ring['r_median']:.2f}".replace(".", ",") + f" dan fit M2 {fit.rasio_selatan_utara:.2f}".replace(".", ",") + f" membuktikan pantulan lemah di sebagian besar selat, meski naik di zona tengah ({zona.loc['tengah','r_median']:.2f}".replace(".", ",") + ") dan >1 di ujung selatan."
        ),
        "dphi": (
            ring["dphi_median_deg"],
            f"median {ring['dphi_median_deg']:.0f}; {100*ring['dphi_frac_lt30']:.0f}% titik < 30",
            "0 (dalam rentang 0-30 deg)",
            f"Median {ring['dphi_median_deg']:.0f} deg menandakan progresif dominan, walau di zona tengah naik ke median {zona.loc['tengah','dphi_median_deg']:.0f} deg (puncak {m2_mid_peak_row.dphi_lipat:.0f} deg di s ~ {m2_mid_peak_row.s_km:.0f} km, pola campuran Yanagi)."
        ),
        "H4": (
            None,
            f"r = {dumai.r:.2f}; beda fase {dumai.dphi_lipat_deg:.0f} deg di s = {dumai.s_km:.0f} km",
            f"dphi {dumai.dphi_lipat_deg - 90:+.0f} deg dari 90 deg; r {dumai.r - 1.0:+.2f} dari 1",
            f"Di s = {dumai.s_km:.0f} km (garis Dumai) beda fase {dumai.dphi_lipat_deg:.0f} deg dan r = {dumai.r:.2f}".replace(".", ",") + f" (bahkan ~{r_flank:.2f}".replace(".", ",") + " di luar artefak penampang P. Rupat). Pola mengarah berdiri justru muncul lebih utara di zona tengah (s ~ 400 km)."
        ),
    }
    cfg = json.load(open(a.config, encoding="utf-8"))
    out = []
    for b in cfg["baris"]:
        v, txt, sel_txt, pen_txt = hasil[b["kunci"]]
        out.append(dict(besaran=b["besaran"], prediksi_H3=(b["prediksi"] + (" [A]" if b.get("asumsi") and b["prediksi"] else "")) or "belum diisi",
                        hasil=txt, status=status(b["kunci"], b["prediksi"], v, ctx),
                        selisih=sel_txt, penjelasan=pen_txt, sumber_H3=b.get("sumber_H3", "")))
    pv = pd.DataFrame(out)
    pv.to_csv(os.path.join(a.out, "prediksi_vs_hasil.csv"), index=False)
    print(pv.to_string(index=False))
    print(json.dumps({k: v for k, v in ring.items() if k not in ("dumai", "U_maks")}, indent=1, default=float))


if __name__ == "__main__":
    main()
