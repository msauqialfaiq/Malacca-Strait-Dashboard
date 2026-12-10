# ospan-malaka-dashboard

WebGIS pasang surut, arus, dan muka laut Selat Malaka untuk OSPAN Kasus 12: di mana arus pasut paling kuat, dan kapan jendela aman kapal besar masuk dan sandar di Dumai.

Atlas Laut (`index.html` dan `atlas.css`) menempatkan data Selat Malaka pada peta dasar dunia. Layer, deret titik, dan skenario H8 membaca keluaran dari `data/`. Prediksi H3 tercatat di `config/prediksi_h3.json`.

Pada peta, pilih atau cari variabel di panel **Layer**, lalu klik lokasi untuk membaca nilai dan grafik **Layer aktif**. Kontrol waktu menyesuaikan data: prediksi pasut dalam WIB, pemutaran arsip bulanan, atau pilihan komposit musim. Batimetri dan konstanta harmonik tampil sebagai layer statis. Tombol **Cakupan** memusatkan peta ke grid layer aktif dan **Dunia** mengembalikan konteks global.

## Menjalankan

```
pip install numpy pandas scipy xarray netCDF4 utide pyTMD rasterio copernicusmarine cdsapi "zarr>=3" gcsfs dask
```

1. Unduh data (sekali):

   | Langkah | Perintah | Hasil |
   | --- | --- | --- |
   | UHSLC (8 stasiun, 2007–2012) | `python scripts/03_unduh_uhslc.py` | `data/uhslc/` |
   | TPXO10 (potong dari berkas global) | `python scripts/00_potong_tpxo.py --tpxo <folder TPXO10> --out <folder>` | `tpxo10_malaka_subset9.nc` |
   | SLA dan SST (CMEMS, perlu akun) | `python scripts/01_unduh_data.py --out <folder> --hanya sla` / `--hanya sst` | `.nc` |
   | ERA5 (ARCO-ERA5, tanpa akun) | `python scripts/02_era5_arco.py --out <folder>/era5 --mulai 2010-01 --akhir 2012-12` | `era5_arco_YYYY-MM.nc` |
   | BATNAS v1.5 | unduh manual dari BIG | `BATNAS_*.tif` |

2. Isi lokasi data besar di `config/jalur.json`, lalu jalankan seluruh analisis:

   ```
   python scripts/jalankan_semua.py
   ```

3. Buka dashboard: `python -m http.server 8000`, lalu `http://localhost:8000`.

## Isi `data/`

| Folder | Isi | Skrip |
| --- | --- | --- |
| `uhslc/` | muka laut jam-an mentah per stasiun + metadata | `03_unduh_uhslc.py` |
| `web/` | layer peta biner (TPXO, BATNAS, SLA, SST, ERA5) + tabel koreksi nodal | `10`–`14` |
| `sumbu/` | sumbu selat, profil pasut, dekomposisi η±, fit dua gelombang, zona, Dumai | `21_sumbu.py` |
| `stasiun/` | konstanta harmonik, residu harian, siklus tahunan, lag-korelasi, validasi TPXO | `20_stasiun.py` |
| `klaim/` | fase stasiun sepanjang sumbu, angka kunci, prediksi H3 vs hasil | `22_klaim.py` |
| `sla/`, `era5/`, `sst/` | siklus tahunan altimetri, residu vs angin/tekanan, front SST | `12`, `13`, `14` |

## Metode singkat

- **Stasiun:** UTide per tahun kalender (OLS, tanpa SA/SSA, `trend=False`), spike > 5σ (MAD) dibuang, rata-rata vektor antartahun.
- **Sumbu:** garis tengah alur dari titik-titik di `scripts/21_sumbu.py`. Penampang tegak lurus ditarik sampai daratan pertama, lalu η dan transpor sejajar sumbu dirata-rata. Dekomposisi memakai η± = ½(η ± Ua/√(gH)).
- **Prediksi per titik di peta:** 9 konstituen TPXO10, konvensi OTIS, koreksi nodal dari pyTMD. Hasilnya divalidasi terhadap observasi jam-an UHSLC.
- **Front SST:** |∇SST| OSTIA harian > persentil ke-90, dibandingkan dengan S = log₁₀(h/Û³).

## Sumber data

UHSLC Research Quality (ERDDAP `global_hourly_rqds`) · TPXO10-atlas v2 (Egbert & Erofeeva, OSU) · CMEMS SEALEVEL_GLO_PHY_L4_MY_008_047 · CMEMS SST_GLO_SST_L4_REP_OBSERVATIONS_010_011 (OSTIA) · ERA5 via ARCO-ERA5 (Google Cloud) · BATNAS v1.5 (BIG)
