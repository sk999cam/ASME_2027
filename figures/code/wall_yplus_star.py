#!/usr/bin/env python3
"""First-cell y+ on the plate of the STAR-CCM+ RANS 5M and 50M (p0dns), x/D 4-20, whole pitch.

Usage: python3 -B wall_yplus_star.py <5M|50M> <out.npz>
Inputs (read-only):
  wall plate faces: 4dns_filmcooled/starccm/rans_{5M_Lm25,50M_Lm25b}_BR15_FST_ZPG_p0dns/post_run1/wall_plate.csv
    columns: Wall Shear Stress[i] (Pa), Wall Y+ (STAR field, exported), Temperature, Density, X, Y, Z (m); faces at Z = 0.
  cell centroids: 5M  /mnt/Tank/DNS/analysis/res_rans5/cells.npz ('xyz', cell centroids of the 5 331 520 cells of the same run);
                  50M /mnt/Tank/STARCCM/film_cooling/rans_50M_Lm25b_BR15_FST_ZPG_p0dns/cells_rans_p0dns_full.csv (X, Y, Z only).
Method: every cell with 0 < z < 1e-4 m is kept; for each wall face the first cell is the lowest cell with its centroid in the
same (x, y) column (distance in the plane below 2e-6 m, checked in the log). z_c is its centroid height, h = 2 z_c the cell height
(a layered hexahedral mesh, centroid at half height; checked: z_c/z_c,2nd-layer in the log).
y+ from the face's own wall shear: y+_c = z_c u_tau / nu_w, u_tau = sqrt(|tau_w| / rho_w), nu_w = mu(T)/rho_w, mu Sutherland as
the 3DNS (mu_ref 2.5e-4 Pa s at 296.296 K, S 110.4 K). Saves arrays for the table script.
"""
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

REPO = '/home/sk999/Documents/4dns_filmcooled/starccm/'
WALL = {'5M': REPO + 'rans_5M_Lm25_BR15_FST_ZPG_p0dns/post_run1/wall_plate.csv',
        '50M': REPO + 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns/post_run1/wall_plate.csv'}
CELLS50 = '/mnt/Tank/STARCCM/film_cooling/rans_50M_Lm25b_BR15_FST_ZPG_p0dns/cells_rans_p0dns_full.csv'
CELLS5 = '/mnt/Tank/DNS/analysis/res_rans5/cells.npz'
D = 0.00775
ZCUT = 1.0e-4


def cells(tag):
    if tag == '5M':
        c = np.load(CELLS5)['xyz']
        m = (c[:, 2] > 0) & (c[:, 2] < ZCUT)
        return c[m]
    out = []
    for ch in pd.read_csv(CELLS50, usecols=['X (m)', 'Y (m)', 'Z (m)'], chunksize=20_000_000):
        a = ch.to_numpy()
        out.append(a[(a[:, 2] > 0) & (a[:, 2] < ZCUT)])
        print('chunk', sum(len(o) for o in out), flush=True)
    return np.concatenate(out)


def main():
    tag = sys.argv[1]
    w = pd.read_csv(WALL[tag])
    c = cells(tag)
    print('cells below ZCUT', len(c), flush=True)
    tree = cKDTree(c[:, :2])
    fxy = w[['X (m)', 'Y (m)']].to_numpy()
    d, idx = tree.query(fxy, k=12, distance_upper_bound=2e-6)
    zc = np.full(len(w), np.nan)
    z2 = np.full(len(w), np.nan)
    for i in range(len(w)):
        ok = np.isfinite(d[i])
        if ok.any():
            zz = np.sort(c[idx[i][ok], 2])
            zc[i] = zz[0]
            if zz.size > 1:
                z2[i] = zz[1]
    print('faces', len(w), 'with a cell column', int(np.isfinite(zc).sum()), 'median z2/z1', np.nanmedian(z2 / zc), flush=True)
    T = w['Temperature (K)'].to_numpy()
    rho = w['Density (kg/m^3)'].to_numpy()
    tau = np.abs(w['Wall Shear Stress[i] (Pa)'].to_numpy())
    mu = 0.00025 * (296.296296 + 110.4) / 296.296296 ** 1.5 * T ** 1.5 / (T + 110.4)
    nuw = mu / rho
    ut = np.sqrt(tau / rho)
    np.savez(sys.argv[2], x=w['X (m)'].to_numpy() / D, y=w['Y (m)'].to_numpy() / D, yp_star=w['Wall Y+'].to_numpy(), zc=zc,
             z2=z2, tau=tau, rho=rho, nuw=nuw, yp_c=zc * ut / nuw)


if __name__ == '__main__':
    main()
