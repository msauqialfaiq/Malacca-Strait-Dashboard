"""Compute Welch PSD spectra and hourly residual lag-correlations for UHSLC stations.

Lag-korelasi jam-an memakai residu yang disaring Godin (A24*A24*A25, low-pass ~40 jam).
Porsi varians residu jam-an di pita pasut (> 0,8 cpd) ditulis ke data/stasiun/residu_pasut_sisa.csv
sebagai bukti mengapa penyaringan diperlukan."""
import csv
import gzip
from datetime import datetime, timezone
import numpy as np
from scipy.signal import welch

T0 = datetime(2007, 1, 1, 0, 0, tzinfo=timezone.utc)
T1 = datetime(2012, 12, 31, 23, 0, tzinfo=timezone.utc)
N_HOURS = int((T1 - T0).total_seconds() // 3600) + 1
HOURS = np.arange(N_HOURS, dtype=np.float64)

# Exact constituent frequencies in cycles per day (cpd) converted to rad/hour
CONSTITUENTS_CPD = {
    "Sa": 1.0 / 365.2422,
    "Ssa": 2.0 / 365.2422,
    "Q1": 0.89324406,
    "O1": 0.92953571,
    "P1": 0.99726209,
    "K1": 1.00273791,
    "N2": 1.89598197,
    "M2": 1.93227361,
    "S2": 2.00000000,
    "K2": 2.00547582,
    "M4": 3.86454723,
    "MS4": 3.93227361,
}
OMEGAS_RAD_H = [2.0 * np.pi * f / 24.0 for f in CONSTITUENTS_CPD.values()]


def load_station_hourly(uhslc_id):
    arr = np.full(N_HOURS, np.nan, dtype=np.float64)
    path = f"data/uhslc/uhslc_{uhslc_id}.csv.gz"
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        reader = csv.reader(fh)
        next(reader, None)
        for row in reader:
            if len(row) < 2:
                continue
            try:
                val = float(row[1])
            except ValueError:
                continue
            if not np.isfinite(val) or val <= -32000.0:
                continue
            dt = datetime.fromisoformat(row[0].replace("Z", "+00:00"))
            idx = int(round((dt - T0).total_seconds() / 3600.0))
            if 0 <= idx < N_HOURS:
                arr[idx] = val / 1000.0
    return arr


def harmonic_residual(series):
    valid = np.isfinite(series)
    t = HOURS[valid]
    y = series[valid]
    cols = [np.ones_like(t)]
    for w in OMEGAS_RAD_H:
        cols.append(np.cos(w * t))
        cols.append(np.sin(w * t))
    design = np.column_stack(cols)
    beta, _, _, _ = np.linalg.lstsq(design, y, rcond=None)

    res = np.full_like(series, np.nan)
    t_all = HOURS[valid]
    fit_cols = [np.ones_like(t_all)]
    for w in OMEGAS_RAD_H:
        fit_cols.append(np.cos(w * t_all))
        fit_cols.append(np.sin(w * t_all))
    res[valid] = y - np.column_stack(fit_cols) @ beta
    return res, float(np.nanmean(y))


def fill_short_gaps(arr, max_gap=3):
    out = arr.copy()
    n = len(out)
    i = 0
    while i < n:
        if np.isfinite(out[i]):
            i += 1
            continue
        start = i
        while i < n and not np.isfinite(out[i]):
            i += 1
        end = i
        gap = end - start
        if gap <= max_gap and start > 0 and end < n:
            out[start:end] = np.interp(np.arange(start, end), [start - 1, end], [out[start - 1], out[end]])
    return out


def contiguous_segments(arr, min_len=1024):
    finite = np.isfinite(arr)
    segs = []
    i = 0
    n = len(arr)
    while i < n:
        if not finite[i]:
            i += 1
            continue
        s = i
        while i < n and finite[i]:
            i += 1
        if i - s >= min_len:
            segs.append(arr[s:i])
    return segs


def weighted_welch(tot_segs, res_segs, nperseg):
    acc_tot = None
    acc_res = None
    freqs = None
    wsum = 0.0
    for st, sr in zip(tot_segs, res_segs):
        f, pt = welch(st, fs=24.0, window="hann", nperseg=nperseg, noverlap=nperseg // 2, scaling="density", detrend="constant")
        _, pr = welch(sr, fs=24.0, window="hann", nperseg=nperseg, noverlap=nperseg // 2, scaling="density", detrend="constant")
        w = len(st)
        if acc_tot is None:
            freqs = f
            acc_tot = pt * w
            acc_res = pr * w
        else:
            acc_tot += pt * w
            acc_res += pr * w
        wsum += w
    return freqs, acc_tot / wsum, acc_res / wsum


def running_mean(arr, n):
    """Rata-rata bergerak n jam (terpusat); NaN bila ada satu nilai kosong di jendela."""
    finite = np.isfinite(arr)
    x = np.where(finite, arr, 0.0)
    k = np.ones(n)
    s = np.convolve(x, k, mode="same")
    c = np.convolve(finite.astype(float), k, mode="same")
    out = s / n
    out[c < n - 1e-9] = np.nan
    return out


def godin_lowpass(arr):
    """Filter Godin A24*A24*A25 (Godin 1972): membuang pita diurnal dan semidiurnal,
    menyisakan sinyal non-pasut berperiode > ~2 hari."""
    return running_mean(running_mean(running_mean(arr, 24), 24), 25)


def boxcar_3h(arr):
    out = np.full_like(arr, np.nan)
    for i in range(1, len(arr) - 1):
        w = arr[i - 1 : i + 2]
        if np.all(np.isfinite(w)):
            out[i] = float(np.mean(w))
    return out


def main():
    with open("data/stasiun/stasiun.csv", newline="", encoding="utf-8") as fh:
        stations = sorted(csv.DictReader(fh), key=lambda r: float(r["s_km"]))

    res_smooth = {}
    spec_rows = []
    leak_rows = []
    for st in stations:
        name = st["stasiun"]
        raw = load_station_hourly(st["uhslc_id"])
        res_raw, mean_val = harmonic_residual(raw)
        tot_centered = fill_short_gaps(raw - mean_val, max_gap=3)
        res_filled = fill_short_gaps(res_raw, max_gap=3)
        # Residu jam-an dari kecocokan 12 konstituen tanpa koreksi nodal masih menyimpan pasut sisa,
        # jadi lag-korelasi dihitung dari residu yang sudah disaring Godin (low-pass ~40 jam).
        res_smooth[name] = godin_lowpass(res_filled)

        segs_2048 = contiguous_segments(tot_centered, min_len=2048)
        if len(segs_2048) >= 2:
            nperseg = 2048
            tot_segs = segs_2048
            res_segs = contiguous_segments(res_filled, min_len=2048)
        else:
            nperseg = 1024
            tot_segs = contiguous_segments(tot_centered, min_len=1024)
            res_segs = contiguous_segments(res_filled, min_len=1024)
        if not tot_segs:
            nperseg = 512
            tot_segs = contiguous_segments(tot_centered, min_len=512)
            res_segs = contiguous_segments(res_filled, min_len=512)

        freqs, psd_tot, psd_res = weighted_welch(tot_segs, res_segs, nperseg)
        band = freqs > 0.8
        frac_tide = float(np.trapezoid(psd_res[band], freqs[band]) / np.trapezoid(psd_res, freqs))
        leak_rows.append((name, f"{100 * frac_tide:.1f}", f"{100 * np.nanstd(res_raw):.1f}"))
        mask = (freqs >= 0.02) & (freqs <= 4.5)
        for fq, pt, pr in zip(freqs[mask], psd_tot[mask], psd_res[mask]):
            spec_rows.append((name, f"{fq:.5f}", f"{pt:.5e}", f"{pr:.5e}"))
        print(f"Spectrum {name:15s}: nperseg={nperseg}, segs={len(tot_segs)}, rows={int(mask.sum())}, "
              f"peak_M2={psd_tot[np.argmin(np.abs(freqs-1.9323))]:.3e}, res_at_M2={psd_res[np.argmin(np.abs(freqs-1.9323))]:.3e}")

    with open("data/stasiun/spektrum.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["stasiun", "freq_cpd", "psd_total", "psd_residu"])
        w.writerows(spec_rows)

    with open("data/stasiun/residu_pasut_sisa.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["stasiun", "porsi_varians_pita_pasut_persen", "std_residu_jam_cm"])
        w.writerows(leak_rows)

    lag_rows = []
    lags = list(range(-72, 73))
    for i in range(len(stations)):
        for j in range(i + 1, len(stations)):
            a_name = stations[i]["stasiun"]
            b_name = stations[j]["stasiun"]
            xa = res_smooth[a_name]
            xb = res_smooth[b_name]
            corrs = []
            for lag in lags:
                if lag >= 0:
                    va = xa[: N_HOURS - lag]
                    vb = xb[lag:]
                else:
                    va = xa[-lag:]
                    vb = xb[: N_HOURS + lag]
                ok = np.isfinite(va) & np.isfinite(vb)
                n_ok = int(ok.sum())
                if n_ok < 2000:
                    corrs.append((lag, np.nan, n_ok))
                    continue
                aa = va[ok] - np.mean(va[ok])
                bb = vb[ok] - np.mean(vb[ok])
                denom = np.sqrt(np.sum(aa * aa) * np.sum(bb * bb))
                r = float(np.sum(aa * bb) / denom) if denom > 0 else np.nan
                corrs.append((lag, r, n_ok))

            finite_c = [c for c in corrs if np.isfinite(c[1])]
            if not finite_c:
                lag_rows.append((a_name, b_name, 0, "0.0000", 0, 0))
                continue
            pos_best = max(finite_c, key=lambda c: c[1])
            abs_best = max(finite_c, key=lambda c: abs(c[1]))
            best = pos_best if pos_best[1] >= 0.20 else abs_best
            valid = 1 if (abs(best[0]) < 72 and abs(best[1]) >= 0.25) else 0
            lag_rows.append((a_name, b_name, best[0], f"{best[1]:.4f}", best[2], valid))
            print(f"Lag {a_name:15s} -> {b_name:15s}: lag={best[0]:+3d}h, r={best[1]:+.4f}, n={best[2]}, valid={valid}")

    with open("data/stasiun/lagkorelasi_jam.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["stasiun_A", "stasiun_B", "lag_jam", "r_maks", "n_jam", "puncak_valid"])
        w.writerows(lag_rows)


if __name__ == "__main__":
    main()
