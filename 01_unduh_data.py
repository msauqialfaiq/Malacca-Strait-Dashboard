#!/usr/bin/env python3
"""
01_unduh_data.py - Kelompok 12 OSPAN (Selat Malaka)

Mengunduh data publik yang belum ada, untuk domain dan periode yang sama dengan stasiun pasut (2007-2012):

  D3  SLA altimetri  CMEMS SEALEVEL_GLO_PHY_L4_MY_008_047, dataset cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D
                     (produk "MY" = reprocessed, tersedia sejak 1993; produk NRT di README hanya mencakup tahun-tahun terakhir)
  D4  SST            CMEMS SST_GLO_SST_L4_REP_OBSERVATIONS_010_011 (OSTIA reprocessed, sejak 1981-10-01).
                     ID dataset dicari otomatis dari katalog (copernicusmarine.describe). Dataset NRT
                     METOFFICE-GLO-SST-L4-NRT-OBS-SST-V2 saat ini hanya menyimpan data sejak 2024-01-17.
  D7  Angin+tekanan  ERA5 reanalysis-era5-single-levels: u10, v10, msl, 6-jam

Akun (gratis):
  CMEMS : daftar di https://data.marine.copernicus.eu  lalu sekali saja:  copernicusmarine login
  ERA5  : daftar di https://cds.climate.copernicus.eu , terima lisensi ERA5 di halaman dataset,
          lalu buat file  C:/Users/<nama>/.cdsapirc  berisi:
              url: https://cds.climate.copernicus.eu/api
              key: <API key dari halaman profil CDS>

Pemakaian:
  pip install copernicusmarine cdsapi
  python 01_unduh_data.py --out "C:/Users/MP2BP/OSPAN/data_unduh"              # semua
  python 01_unduh_data.py --out "C:/Users/MP2BP/OSPAN/data_unduh" --hanya sst   # satu jenis saja

Catat tanggal unduh di README (aturan reprodusibel kartu kasus).
"""
import argparse
import datetime as dt
import os

LON0, LON1, LAT0, LAT1 = 95.0, 106.0, -1.5, 8.5
MULAI, AKHIR = "2007-01-01", "2012-12-31"


def unduh_cmems(out, dataset_id, variables, nama):
    import copernicusmarine
    print(f"[CMEMS] {nama}: {dataset_id}")
    copernicusmarine.subset(
        dataset_id=dataset_id, variables=variables,
        minimum_longitude=LON0, maximum_longitude=LON1, minimum_latitude=LAT0, maximum_latitude=LAT1,
        start_datetime=f"{MULAI}T00:00:00", end_datetime=f"{AKHIR}T23:59:59",
        output_directory=out, output_filename=f"{nama}_{MULAI[:4]}-{AKHIR[:4]}.nc",
    )


def cari_dataset(product_id):
    """Cari ID dataset harian di dalam produk CMEMS (tanpa menebak nama)."""
    import copernicusmarine
    cat = copernicusmarine.describe(product_id=product_id, disable_progress_bar=True)
    ids = [d.dataset_id for p in cat.products for d in p.datasets]
    print(f"[CMEMS] dataset di {product_id}: {ids}")
    if not ids:
        raise RuntimeError(f"produk {product_id} tidak ditemukan di katalog")
    harian = [i for i in ids if "P1M" not in i and "monthly" not in i.lower() and "anom" not in i.lower()]
    return (harian or ids)[0]


def unduh_era5(out):
    import cdsapi
    c = cdsapi.Client()
    for th in range(int(MULAI[:4]), int(AKHIR[:4]) + 1):
        fn = os.path.join(out, f"era5_u10v10msl_{th}.nc")
        if os.path.exists(fn):
            print(f"[ERA5] {th} sudah ada, dilewati"); continue
        print(f"[ERA5] {th} ...")
        c.retrieve("reanalysis-era5-single-levels", {
            "product_type": ["reanalysis"],
            "variable": ["10m_u_component_of_wind", "10m_v_component_of_wind", "mean_sea_level_pressure"],
            "year": [str(th)], "month": [f"{m:02d}" for m in range(1, 13)], "day": [f"{d:02d}" for d in range(1, 32)],
            "time": ["00:00", "06:00", "12:00", "18:00"],
            "area": [LAT1, LON0, LAT0, LON1],          # utara, barat, selatan, timur
            "data_format": "netcdf", "download_format": "unarchived",
        }).download(fn)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--hanya", choices=["sla", "sst", "era5"], default=None)
    ap.add_argument("--sst-dataset", default=None, help="paksa ID dataset SST (bila pencarian otomatis memilih yang salah)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = {
        "sla": lambda: unduh_cmems(a.out, "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D", ["sla", "adt"], "sla_duacs_my"),
        "sst": lambda: unduh_cmems(a.out, a.sst_dataset or cari_dataset("SST_GLO_SST_L4_REP_OBSERVATIONS_010_011"), ["analysed_sst"], "sst_ostia_rep"),
        "era5": lambda: unduh_era5(a.out),
    }
    for k, fn in jobs.items():
        if a.hanya and k != a.hanya:
            continue
        try:
            fn()
        except Exception as e:                      # lanjut ke data berikutnya, laporkan di akhir
            print(f"!! {k} gagal: {e}")
    with open(os.path.join(a.out, "log_unduh.txt"), "a") as f:
        f.write(f"{dt.datetime.now():%Y-%m-%d %H:%M}  domain {LON0}-{LON1}E {LAT0}-{LAT1}N  periode {MULAI}..{AKHIR}  jenis {a.hanya or 'semua'}\n")
    print("Selesai. Lihat log_unduh.txt untuk tanggal unduh.")


if __name__ == "__main__":
    main()
