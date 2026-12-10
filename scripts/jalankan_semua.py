#!/usr/bin/env python3
"""
jalankan_semua.py - ospan-malaka-dashboard

Menjalankan seluruh pipeline analisis berurutan, dengan lokasi data dari config/jalur.json.
Unduhan (00-03) tidak dijalankan di sini; jalankan sekali secara terpisah.

  python scripts/jalankan_semua.py            # semua langkah
  python scripts/jalankan_semua.py --dari 20  # mulai dari langkah 20
"""
import argparse
import json
import os
import subprocess
import sys
import time

AKAR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dari", type=int, default=0)
    ap.add_argument("--jalur", default=os.path.join(AKAR, "config", "jalur.json"))
    a = ap.parse_args()
    J = json.load(open(a.jalur))
    py = sys.executable
    langkah = [
        (10, ["10_lapisan_web.py", "--subset", J["tpxo_subset"], "--out", "data/web"]),
        (11, ["11_batnas_web.py", "--batnas", J["batnas"], "--out", "data/web"]),
        (12, ["10_lapisan_web.py", "--subset", J["tpxo_subset"], "--out", "data/web", "--batnas", "data/web"]),   # ulang: S dengan h BATNAS
        (21, ["21_sumbu.py", "--tpxo", J["tpxo_subset"], "--out", "data/sumbu"]),
        (22, ["20_stasiun.py", "--uhslc", "data/uhslc", "--sumbu", "data/sumbu", "--tpxo", J["tpxo_subset"], "--out", "data/stasiun"]),
        (23, ["22_klaim.py"]),
        (24, ["23_spektrum_dan_lag_jam.py"]),
        (30, ["12_sla_web.py", "--sla", J["sla"], "--stasiun", "data/stasiun/stasiun.csv", "--web", "data/web", "--out", "data/sla"]),
        (31, ["13_era5.py", "--era5", J["era5"], "--residu", "data/stasiun/residu_harian.csv", "--stasiun", "data/stasiun/stasiun.csv",
              "--sumbu", "data/sumbu/sumbu.csv", "--web", "data/web", "--out", "data/era5"]),
        (32, ["14_sst_front.py", "--sst", J["sst"], "--web", "data/web", "--out", "data/sst", "--profil", "data/sumbu/profil.csv"]),
    ]
    for no, cmd in langkah:
        if no < a.dari:
            continue
        t0 = time.time()
        print(f"\n=== [{no}] {cmd[0]} ===", flush=True)
        r = subprocess.run([py, os.path.join(AKAR, "scripts", cmd[0])] + cmd[1:], cwd=AKAR)
        if r.returncode != 0:
            sys.exit(f"Langkah {no} ({cmd[0]}) gagal; perbaiki lalu ulangi dengan --dari {no}")
        print(f"--- selesai dalam {time.time() - t0:.0f} s")
    print("\nPipeline selesai. Buka dashboard: python -m http.server 8000, lalu http://localhost:8000")


if __name__ == "__main__":
    main()
