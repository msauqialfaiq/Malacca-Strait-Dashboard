# Atlas Laut | OSPAN (`Malacca-Strait-Dashboard`)

WebGIS pasang surut, arus, dan muka laut Selat Malaka untuk OSPAN Kasus 12: di mana arus pasut paling kuat, dan kapan jendela aman kapal besar masuk dan sandar di Dumai.

Atlas Laut (`index.html` dan `atlas.css`) menempatkan data Selat Malaka pada peta dasar dunia dengan graticule koordinat, legenda persisten, spektrum daya, lag-korelasi jam-an tersaring Godin, persamaan KaTeX, kalkulator kanal, dan simulator skenario H8 interaktif. Layer, deret titik, dan skenario H8 membaca keluaran dari `data/`. Prediksi H3 tercatat di `config/prediksi_h3.json`, dan lokasi berkas data besar tercatat di `config/jalur.json`.

## Menjalankan

```bash
pip install numpy pandas scipy xarray netCDF4 utide pyTMD rasterio copernicusmarine cdsapi "zarr>=3" gcsfs dask
```

1. Unduh data (sekali):

   | Langkah | Perintah | Hasil |
   | --- | --- | --- |
   | UHSLC (8 stasiun, 2007–2012) | `python scripts/03_unduh_uhslc.py` | `data/uhslc/` |
   | TPXO10 (potong dari berkas global) | `python scripts/00_potong_tpxo.py --tpxo <folder TPXO10> --out tpxo_subset` | `tpxo_subset/tpxo10_malaka_subset9.nc` |
   | SLA dan SST (CMEMS, perlu akun) | `python scripts/01_unduh_data.py --out data_unduh --hanya sla` / `--hanya sst` | `data_unduh/*.nc` |
   | ERA5 (ARCO-ERA5, tanpa akun) | `python scripts/02_era5_arco.py --out data_unduh/era5 --mulai 2010-01 --akhir 2012-12` | `data_unduh/era5/era5_arco_YYYY-MM.nc` |
   | BATNAS v1.5 | unduh manual dari BIG | `Batnas/BATNAS_*.tif` |

2. Sesuaikan lokasi data besar di `config/jalur.json` bila perlu, lalu jalankan seluruh analisis:

   ```bash
   python scripts/jalankan_semua.py
   ```

3. Buka dashboard melalui server HTTP lokal: `python -m http.server 8000`, lalu buka `http://localhost:8000`.

## Isi `data/` dan `config/`

| Folder | Isi | Skrip |
| --- | --- | --- |
| `config/` | jalur dataset (`jalur.json`) dan daftar prediksi H3 (`prediksi_h3.json`) | – |
| `uhslc/` | muka laut jam-an mentah per stasiun + metadata | `scripts/03_unduh_uhslc.py` |
| `web/` | layer peta biner (TPXO, BATNAS, SLA, SST, ERA5) + tabel koreksi nodal | `scripts/10`–`14` |
| `sumbu/` | sumbu selat, profil pasut, dekomposisi $\eta_{\pm}$, fit dua gelombang, zona, Dumai | `scripts/21_sumbu.py` |
| `stasiun/` | harmonik, residu harian, siklus tahunan, lag harian, validasi TPXO, spektrum PSD, lag jam-an Godin, varians pasut sisa | `scripts/20_stasiun.py`, `scripts/23_spektrum_dan_lag_jam.py` |
| `klaim/` | fase stasiun sepanjang sumbu, angka kunci, prediksi H3 vs hasil (`7` kolom) | `scripts/22_klaim.py` |
| `sla/`, `era5/`, `sst/` | siklus tahunan altimetri, residu vs angin/tekanan, front SST | `scripts/12`, `13`, `14` |

## Metode singkat

- **Stasiun:** UTide per tahun kalender (OLS, tanpa SA/SSA, `trend=False`), spike $> 5\sigma$ (MAD) dibuang, rata-rata vektor antartahun.
- **Spektrum & lag jam-an:** Welch PSD jendela Hann (`spektrum.csv`) dan lag-korelasi jam-an ($\pm 72$ jam) memakai residu non-pasut yang disaring *low-pass* Godin $A_{24}^2 A_{25}$ ($\pm 40$ jam) karena residu harmonik mentah masih menyimpan $51\text{–}79\%$ varians pita pasut (`residu_pasut_sisa.csv`).
- **Sumbu:** garis tengah alur dari titik-titik di `scripts/21_sumbu.py`. Penampang tegak lurus ditarik sampai daratan pertama, lalu $\eta$ dan transpor sejajar sumbu dirata-rata. Dekomposisi memakai $\eta_{\pm} = \tfrac{1}{2}(\eta \pm U_a/\sqrt{gH})$.
- **Prediksi per titik di peta:** 9 konstituen TPXO10, konvensi OTIS, koreksi nodal dari pyTMD, divalidasi terhadap observasi jam-an UHSLC.
- **Front SST:** $|\nabla\text{SST}|$ OSTIA harian $> \text{persentil ke-90}$, dibandingkan dengan $S = \log_{10}(h/\hat{U}^3)$.

## Sumber data

UHSLC Research Quality (ERDDAP `global_hourly_rqds`) · TPXO10-atlas v2 (Egbert & Erofeeva, OSU) · CMEMS `SEALEVEL_GLO_PHY_L4_MY_008_047` · CMEMS `SST_GLO_SST_L4_REP_OBSERVATIONS_010_011` (OSTIA) · ERA5 via ARCO-ERA5 (Google Cloud) · BATNAS v1.5 (BIG).
