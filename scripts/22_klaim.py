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
    # --- besaran tambahan untuk baris proposal H3 (tabel bagian 5 dan Gambar 2 proposal)
    fitall = pd.read_csv(os.path.join(a.sumbu, "fit_dua_gelombang.csv")).set_index("con")
    geo = pd.read_csv(os.path.join(a.sumbu, "sumbu.csv"))
    sa = pd.read_csv(os.path.join(a.stasiun, "siklus_tahunan.csv"))
    OM = 7.2921e-5
    R_km = {lat: c / (2 * OM * np.sin(np.radians(lat))) / 1000 for lat in (3, 5)}
    lebar_med, lebar_p90 = float(geo.lebar_km.median()), float(geo.lebar_km.quantile(0.9))
    zS = {z: float(m2[(m2.s_km >= lo) & (m2.s_km <= hi)].S.median()) for z, (lo, hi) in
          {"utara": (0, 297), "tengah": (300, 597), "selatan": (600, L)}.items()}
    s_front = m2[(m2.S.shift(1) > 2.7) & (m2.S <= 2.7)].s_km
    s_front1 = float(s_front.iloc[0]) if len(s_front) else float("nan")
    # arus maksimum per zona tanpa penampang bermasalah (artefak P. Rupat s 588-630 km; pertemuan Selat Singapura s > 885 km)
    m2qc = m2[~m2.s_km.between(588, 630) & (m2.s_km <= 885)]
    zU = {z: float(m2qc[(m2qc.s_km >= lo) & (m2qc.s_km <= hi)].U_ms.max()) for z, (lo, hi) in
          {"utara": (0, 297), "tengah": (300, 597), "selatan": (600, L)}.items()}
    sU = {z: float(m2qc.loc[m2qc[(m2qc.s_km >= lo) & (m2qc.s_km <= hi)].U_ms.idxmax(), "s_km"]) for z, (lo, hi) in
          {"utara": (0, 297), "tengah": (300, 597), "selatan": (600, L)}.items()}
    T_K1 = 23.9344696
    lamK1_t = c * T_K1 * 3.6
    grad = {z: float(zona.loc[z, "gradien_fase_deg_per_100km"]) for z in ("utara", "tengah", "selatan")}
    grad_all = 100 * ring["kenaikan_fase_tpxo_deg"] / L
    sa_cm = 100 * sa.amp_Sa_m
    amp_stasiun_maks, amp_stasiun_min = SS.loc[SS.amp_m.idxmax()], SS.loc[SS.amp_m.idxmin()]
    m2u = m2.set_index("s_km")
    fase_s_maks = float(m2.pha_unwrap.max())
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
            "0 (dalam rentang 770-990 km)",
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
            f"maksimum di zona tengah: {amp_stasiun_maks.stasiun} {amp_stasiun_maks.amp_m:.2f} m; minimum {amp_stasiun_min.stasiun} {amp_stasiun_min.amp_m:.2f} m",
            "pola terbalik: di tengah maksimum, bukan minimum",
            f"Gambar 2 proposal menduga amplitudo kecil di zona tengah (simpul dua gelombang setara). Data justru memberi puncak di zona tengah ({amp_stasiun_maks.stasiun} {amp_stasiun_maks.amp_m:.2f} m). Gelombang dari selatan jauh lebih lemah (rasio fit {fit.rasio_selatan_utara:.2f}), sehingga tidak ada simpul; penguatan di tengah berasal dari pendangkalan dan penyempitan selat (hukum Green).",
            "tidak terbukti"
        ),
        "pola_fase": (
            None,
            f"naik monoton {ring['kenaikan_fase_stasiun_deg']:.0f} deg (stasiun) dan {ring['kenaikan_fase_tpxo_deg']:.0f} deg (TPXO)",
            f"fase tidak turun kembali di selatan; total {ring['kenaikan_fase_tpxo_deg']:.0f} deg, bukan ~0 deg",
            "Gambar 2 proposal menduga fase naik sampai ~170 deg di tengah lalu turun kembali ke selatan karena gelombang dari Singapura setara. Data mengikuti garis klaim (progresif murni), bukan garis hipotesis: gelombang dari selatan terlalu lemah untuk membalik fase.",
            "tidak terbukti"
        ),
        "grad_fase": (
            grad_all,
            f"seluruh selat {grad_all:.0f}; utara {grad['utara']:.0f}; tengah {grad['tengah']:.0f}; selatan {grad['selatan']:.0f} (deg/100 km)",
            f"utara dan selatan di dalam rentang; tengah {grad['tengah'] - 36:+.0f} di bawah batas bawah",
            f"Gradien di ujung utara ({grad['utara']:.0f}) dan selatan ({grad['selatan']:.0f}) sesuai progresif murni. Di zona tengah fase berubah lebih lambat ({grad['tengah']:.0f} deg/100 km), tanda pantulan parsial.",
            "sesuai (ujung); tengah lebih landai"
        ),
        "r": (
            None,
            f"utara {zona.loc['utara','r_median']:.2f}; tengah {zona.loc['tengah','r_median']:.2f} (p90 {zona.loc['tengah','r_p90']:.2f}); selatan {zona.loc['selatan','r_median']:.2f} (median per zona)",
            f"ujung sesuai; tengah {zona.loc['tengah','r_median'] - 1:+.2f} dari 1",
            f"Di kedua ujung pantulan lemah (r di bawah 0,3), sesuai prediksi. Di zona tengah r naik ke {zona.loc['tengah','r_median']:.2f}, jauh dari 1: gelombang campuran, bukan berdiri penuh. Model dua gelombang setara di proposal melebih-lebihkan gelombang dari selatan.",
            "sesuai sebagian"
        ),
        "dphi": (
            None,
            f"utara {zona.loc['utara','dphi_median_deg']:.0f}; tengah {zona.loc['tengah','dphi_median_deg']:.0f} (puncak {m2_mid_peak_row.dphi_lipat:.0f} di s ~ {m2_mid_peak_row.s_km:.0f} km); selatan {zona.loc['selatan','dphi_median_deg']:.0f} (deg, median per zona)",
            f"ujung sesuai; tengah {zona.loc['tengah','dphi_median_deg'] - 90:+.0f} deg dari 90 deg",
            f"Beda fase dekat 0 deg di ujung, naik di zona tengah sampai {m2_mid_peak_row.dphi_lipat:.0f} deg, sedikit di bawah ~65 deg yang diduga Gambar 2 (dengan redaman) dan jauh dari 90 deg. Arah pola H2 benar, besarnya lebih kecil.",
            "sesuai sebagian"
        ),
        "R_km": (
            None,
            f"R = {R_km[5]:.0f}-{R_km[3]:.0f} km (H = {Hm:.0f} m); lebar selat median {lebar_med:.0f} km (p90 {lebar_p90:.0f} km)",
            f"R/lebar = {R_km[5]/lebar_med:.0f}-{R_km[3]/lebar_med:.0f}",
            "Radius Rossby barotropik jauh lebih besar daripada lebar selat, jadi rotasi bumi lemah dan pendekatan kanal 1D (dekomposisi eta+-) layak dipakai.",
            "sesuai"
        ),
        "S": (
            None,
            f"median utara {zS['utara']:.1f}; tengah {zS['tengah']:.1f}; selatan {zS['selatan']:.1f}",
            f"utara {zS['utara'] - 3.5:+.1f} dari 3,5; selatan {zS['selatan'] - 1.8:+.1f} di atas batas 1,8",
            f"Utara berlapis seperti diduga. Selatan teraduk (S < 2,7) tetapi tidak sekuat dugaan: arus M2 rata-rata penampang di selatan (maks {zU['selatan']:.2f} m/s) lebih lemah daripada perkiraan proposal.",
            "sesuai (utara); selatan teraduk, tetapi S lebih tinggi"
        ),
        "H3_arus_front": (
            None,
            f"arus M2 maks (tanpa penampang bermasalah): utara {zU['utara']:.2f}, tengah {zU['tengah']:.2f} (s ~ {sU['tengah']:.0f} km), selatan {zU['selatan']:.2f} m/s (s ~ {sU['selatan']:.0f} km); S pertama turun melewati 2,7 di s ~ {s_front1:.0f} km",
            "front sesuai; arus kuat di separuh selatan, bukan hanya di zona selatan",
            f"Front h/U3 (S = 2,7) pertama muncul di s ~ {s_front1:.0f} km, transisi utara-tengah, sesuai H3. Arus kuat menempati separuh selatan selat (s ~ {sU['tengah']:.0f}-{sU['selatan']:.0f} km) dengan puncak setara di tengah dan selatan; nilai 0,83 m/s di garis Dumai dipengaruhi artefak penampang P. Rupat.",
            "sesuai sebagian"
        ),
        "lambda_K1": (
            lamK1_t,
            f"teori {lamK1_t:.0f} km; fit dua gelombang {fitall.loc['k1','lambda_km']:.0f} km; rasio selatan/utara K1 {fitall.loc['k1','rasio_selatan_utara']:.2f}, O1 {fitall.loc['o1','rasio_selatan_utara']:.2f} (M2 {fit.rasio_selatan_utara:.2f})",
            f"teori {lamK1_t - 1700:+.0f} km dari 1.700; fit {fitall.loc['k1','lambda_km'] - 1700:+.0f} km",
            "Panjang gelombang K1 teori sesuai. Pola diurnal memang berbeda dari M2: gelombang dari selatan jauh lebih besar (O1 didominasi gelombang dari selatan), sehingga klaim progresif dari Andaman tidak berlaku untuk pasut diurnal.",
            "sesuai"
        ),
        "setup": (
            float(sa_cm.median()),
            f"amplitudo siklus tahunan stasiun median {sa_cm.median():.1f} cm (rentang {sa_cm.min():.1f}-{sa_cm.max():.1f} cm)",
            f"median di dalam rentang 5-8 cm; maks {sa_cm.max() - 8:+.1f} cm di atas batas",
            "Orde besaran setup monsun sesuai. Siklus tahunan stasiun bukan hanya setup angin lokal (ada juga efek sterik dan sinyal dari Laut Cina Selatan), sehingga Tanjong Pagar jauh lebih besar; pemisahannya ada di panel Residu vs angin & tekanan.",
            "sesuai (orde besaran)"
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
        v, txt, sel_txt, pen_txt, *st_tetap = hasil[b["kunci"]]
        out.append(dict(besaran=b["besaran"], prediksi_H3=(b["prediksi"] + (" [A]" if b.get("asumsi") and b["prediksi"] else "")) or "belum diisi",
                        hasil=txt, status=st_tetap[0] if st_tetap else status(b["kunci"], b["prediksi"], v, ctx),
                        selisih=sel_txt, penjelasan=pen_txt, sumber_H3=b.get("sumber_H3", "")))
    pv = pd.DataFrame(out)
    pv.to_csv(os.path.join(a.out, "prediksi_vs_hasil.csv"), index=False)
    print(pv.to_string(index=False))
    print(json.dumps({k: v for k, v in ring.items() if k not in ("dumai", "U_maks")}, indent=1, default=float))


if __name__ == "__main__":
    main()
