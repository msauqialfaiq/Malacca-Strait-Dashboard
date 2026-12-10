#!/usr/bin/env python3
"""
00_potong_tpxo.py - Kelompok 12 OSPAN (Selat Malaka)

Memotong TPXO10-atlas v2 global (1/30 derajat) ke domain Selat Malaka untuk 9 konstituen,
supaya file besar (0,5-0,9 GB per konstituen) tidak perlu dibawa ke repo.
Keluaran: tpxo10_malaka_subset9.nc (format sama dengan save_subset di tpxo_malaka.py, ditambah konstituen lain).

Pemakaian (Windows):
  pip install numpy netCDF4
  python 00_potong_tpxo.py --tpxo "C:/Users/MP2BP/Code/TPXO10_atlas_v2_nc/TPXO10_atlas_v2_nc" --out "C:/Users/MP2BP/OSPAN/tpxo_subset"

Konvensi TPXO: eta(t) = Re[h exp(i w t)], fase lag G = atan2(-Im, Re). Satuan file: elevasi mm, transpor cm2/s.
Skrip ini mengubah ke m dan m2/s, dan memindahkan U, V dari grid-C ke titik Z (sama seperti tpxo_malaka.py).
"""
import argparse
import os
import time

import numpy as np
import netCDF4

LON0, LON1, LAT0, LAT1 = 95.0, 106.0, -1.5, 8.5
CONS = ["m2", "s2", "n2", "k2", "k1", "o1", "p1", "q1", "m4"]


def index_range(coord, a, b, pad=1):
    i = np.where((coord >= a) & (coord <= b))[0]
    return max(i[0] - pad, 0), min(i[-1] + pad + 1, len(coord))


def read_block(nc, var, sx, sy):
    a = nc.variables[var][sx[0]:sx[1], sy[0]:sy[1]]
    return np.ma.filled(np.ma.asarray(a, dtype=float), 0.0).T


def stagger_to_z(arr, coord_stag, coord_z, axis):
    d = coord_z[1] - coord_z[0]
    west_first = np.isclose(coord_stag[0], coord_z[0] - d / 2) or coord_stag[0] < coord_z[0]
    nxt = np.roll(arr, -1 if west_first else 1, axis=axis)
    both = (arr != 0) & (nxt != 0)
    return np.where(both, 0.5 * (arr + nxt), arr + nxt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tpxo", required=True, help="folder berisi grid_tpxo10atlas_v2.nc, h_*.nc, u_*.nc")
    ap.add_argument("--out", required=True, help="folder keluaran")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    with netCDF4.Dataset(os.path.join(a.tpxo, "grid_tpxo10atlas_v2.nc")) as g:
        lon_z, lat_z = g["lon_z"][:].data, g["lat_z"][:].data
        lon_u, lat_v = g["lon_u"][:].data, g["lat_v"][:].data
        sx, sy = index_range(lon_z, LON0, LON1), index_range(lat_z, LAT0, LAT1)
        hz = read_block(g, "hz", sx, sy)
    lon, lat = lon_z[sx[0]:sx[1]], lat_z[sy[0]:sy[1]]
    print(f"Domain {lon[0]:.3f}-{lon[-1]:.3f} BT, {lat[0]:.3f}-{lat[-1]:.3f} LU, grid {hz.shape}")

    out = os.path.join(a.out, "tpxo10_malaka_subset9.nc")
    with netCDF4.Dataset(out, "w") as n:
        n.title = "TPXO10-atlas v2 dipotong untuk Selat Malaka (Kelompok 12 OSPAN), 9 konstituen"
        n.source = "TPXO10-atlas v2 netCDF 1/30 deg (Egbert & Erofeeva, OSU)"
        n.convention = "eta = Re[h exp(i w t)]; phase lag = atan2(-Im, Re); U,V dipindah ke titik Z (rata-rata grid-C)"
        n.domain = f"{LON0}-{LON1} E, {LAT0}-{LAT1} N"
        n.createDimension("lat", len(lat)); n.createDimension("lon", len(lon))
        n.createVariable("lon", "f8", ("lon",))[:] = lon
        n.createVariable("lat", "f8", ("lat",))[:] = lat
        v = n.createVariable("hz", "f4", ("lat", "lon"), zlib=True); v[:] = hz; v.units = "m"
        for c in CONS:
            hp = os.path.join(a.tpxo, f"h_{c}_tpxo10_atlas_30_v2.nc")
            up = os.path.join(a.tpxo, f"u_{c}_tpxo10_atlas_30_v2.nc")
            if not (os.path.exists(hp) and os.path.exists(up)):
                print(f"  {c.upper()} dilewati (file tidak ada)"); continue
            with netCDF4.Dataset(hp) as f:
                h = (read_block(f, "hRe", sx, sy) + 1j * read_block(f, "hIm", sx, sy)) / 1000.0
            with netCDF4.Dataset(up) as f:
                U = (read_block(f, "uRe", sx, sy) + 1j * read_block(f, "uIm", sx, sy)) / 1e4
                V = (read_block(f, "vRe", sx, sy) + 1j * read_block(f, "vIm", sx, sy)) / 1e4
            U = stagger_to_z(U, lon_u, lon_z, axis=1)
            V = stagger_to_z(V, lat_v, lat_z, axis=0)
            for k, arr, unit in (("h", h, "m"), ("U", U, "m2 s-1"), ("V", V, "m2 s-1")):
                for part, fn in (("re", np.real), ("im", np.imag)):
                    w = n.createVariable(f"{k}_{part}_{c}", "f4", ("lat", "lon"), zlib=True)
                    w[:] = fn(arr); w.units = unit
            print(f"  {c.upper()} selesai ({time.time()-t0:.0f} s)")
    print(f"Tersimpan: {out} ({os.path.getsize(out)/1e6:.1f} MB)")


if __name__ == "__main__":
    main()
