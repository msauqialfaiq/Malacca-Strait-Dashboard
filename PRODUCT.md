# Product

<!-- impeccable:product-schema 1 -->

## Platform

web

## Users

Two audiences, weighted equally:

- **Course reviewers (OSPAN lecturers and classmates):** read the analysis for OSPAN Kasus 12, check the H3 predictions against the data, and judge the claim test. Often see it presented live by the group (Mode presentasi).
- **Port operations (Pelindo framing):** want one answer: where is the tidal current strongest along the channel, and when is the low-current window for large ships to enter and berth at Dumai.

## Product Purpose

A static WebGIS for tides, currents and sea level in the Strait of Malacca. It turns UHSLC, TPXO10, CMEMS, ERA5 and BATNAS data into maps, station analyses, a claim test, and a per-point safe-window calendar. Success = a reviewer can follow the argument from question to verdict, and an operator can pick a point and read safe hours (WIB) without help.

## Positioning

Every number on the page is computed from files in `data/` by the scripts in `scripts/`; nothing is typed by hand except the H3 predictions in `config/prediksi_h3.json`. The map predicts tide and current at any clicked cell, in the browser, from TPXO10 constituents with nodal corrections.

## Operating Context

- Opened via `python -m http.server` or GitHub Pages. The static entry point loads `atlas.css` with no build step.
- Interface language: Bahasa Indonesia. Times in WIB. Decimal comma.
- Eight views: Ringkasan, Peta interaktif, Stasiun & deret waktu, Prediksi vs hasil, Uji klaim, Kalkulator, Skenario H8, Metode & data.
- The world basemap shows where the Strait of Malacca datasets are available. Shareable links store viewport, basemap, layer, time, and point in the URL hash.

## Capabilities and Constraints

- Libraries from CDN: Leaflet 1.9.4, Plotly 2.35.2, PapaParse 5.4.1. Esri World Gray Canvas basemaps have light and dark options.
- Map layers are binary Int16 grids rendered to canvas; colormaps are scientific (viridis, inferno, twilight, balance, etc.) and carry meaning.
- The timeline follows layer cadence. Historical grids support monthly playback, SST-front composites offer three periods, and tide predictions support subdaily playback. The point inspector reads the active grid and supports the corresponding series.
- Dumai has no observation data; TPXO resolution (1/30°) under-resolves the Dumai channel. This must stay stated.
- Skenario H8 uses a group-assumed full-moon vs neap-tide case in Dumai, with results calculated from TPXO10. The team roster is unfilled.

## Evidence on Hand

All data in `data/` (UHSLC 8 stations 2007–2012, TPXO10 layers, SLA, SST fronts, ERA5, BATNAS). No testimonials, logos or imagery; none should be invented.

## Product Principles

1. Question first: Pelindo's question and the verdict lead; method detail follows.
2. Every figure names its source file.
3. Honest limits: show uncertainty, missing data and model limits next to the numbers they affect.
4. The map is the working surface; the other views explain and defend it.
