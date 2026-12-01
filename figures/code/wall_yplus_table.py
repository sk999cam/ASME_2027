#!/usr/bin/env python3
"""Mean wall y+ of the six simulations of Table 1 over the plate, x/D 4-20, whole pitch. Output: data/wall_yplus_table.txt

Usage (the node files are made first, scratch folder S):
  python3 -B wall_yplus_dns.py {c20bw,c50b,c100b,c193b} S/yp_<case>.npz     (3DNS, reads stat3 planes, ~1-10 min each)
  python3 -B wall_yplus_star.py {5M,50M} S/ys_<tag>.npz                    (STAR, matches wall faces to cell centroids; 50M ~15 min)
  python3 -B wall_yplus_table.py S
Conventions
  Position:  y+ at the first point off the wall: STAR-CCM+ the centroid of the wall-adjacent cell (z_c), 3DNS the first grid
             node above the plate (finite-difference solver: the node k = nk-2, distance dz from the wall). Both are the
             'first point' conventions and are compared directly. STAR cell-height based values (h = 2 z_c, valid because the
             wall layers are uniform hexahedra, see wall_yplus_star.py) are given as the second convention; the 3DNS has no cell
             height (point-based), the spacing of its first node is the one value available.
  Shear:     each simulation's own mean wall shear stress. 3DNS: tau_w = mu |U_1 - U_0| / dz, one-sided, Favre U; STAR: the
             exported face value (streamwise component, Wall Shear Stress[i]). Sutherland mu as the 3DNS.
  Average:   plain mean over the valid plate cells (STAR faces, 3DNS nodes; the hole exit nodes excluded in the 3DNS) with
             4 <= x/D <= 20, all y. Area-weighted mean also given: 3DNS weights dx dy of the node; STAR the span-weighted
             mean of 0.5 D x-bins (bl_post.lateral_mean method).
"""
import os
import sys

import numpy as np

S = sys.argv[1]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'wall_yplus_table.txt')
STAR_SRC = {'5M': 'starccm/rans_5M_Lm25_BR15_FST_ZPG_p0dns/post_run1/wall_plate.csv (Wall Y+, tau) + /mnt/Tank/DNS/analysis/res_rans5/cells.npz (z_c)',
            '50M': 'starccm/rans_50M_Lm25b_BR15_FST_ZPG_p0dns/post_run1/wall_plate.csv (Wall Y+, tau) + /mnt/Tank/STARCCM/film_cooling/rans_50M_Lm25b_BR15_FST_ZPG_p0dns/cells_rans_p0dns_full.csv (z_c)'}
DNS_SRC = {'c20bw': '/mnt/Tank/DNS/film_cooling/C20bW_BR15 stat3_<n>_b006', 'c50b': '/mnt/Tank/DNS/film_cooling/C50b_BR15 stat3_<n>_b006',
           'c100b': '/mnt/Elements/DNS/film_cooling/C100b_BR15 stat3_<n>_b006', 'c193b': '/mnt/Elements/DNS/film_cooling/C193b_BR15 stat3_<n>_b010'}


def span_weighted(x, y, v, lo=4.0, hi=20.0, w=0.5):
    out = []
    for a in np.arange(lo, hi, w):
        m = (x >= a) & (x < a + w)
        yy = np.round(y[m], 5)
        uy, inv = np.unique(yy, return_inverse=True)
        vy = np.bincount(inv, v[m]) / np.bincount(inv)
        wy = np.gradient(uy)
        out.append(np.sum(vy * wy) / np.sum(wy))
    return float(np.mean(out))


def stats(v):
    return f'{v.mean():.4f}  (min {v.min():.4f}, max {v.max():.4f}, n {v.size})'


L = ['# Mean wall y+ on the plate, x/D 4-20, whole pitch, six simulations of Table 1 (plate cells with centre 4 <= x/D <= 20).',
     '# Made by figures/code/wall_yplus_table.py from the node files of wall_yplus_dns.py and wall_yplus_star.py (see their docstrings).',
     '# Each simulation uses its own mean wall shear stress. Conventions in the docstring of wall_yplus_table.py.', '',
     '## A. y+ at the first point off the wall (STAR: centroid of the wall-adjacent cell; 3DNS: first grid node above the plate)']
R = {}
for tag, nm in (('5M', 'RANS 5M'), ('50M', 'RANS 50M')):
    z = np.load(os.path.join(S, f'ys_{tag}.npz'))
    m = (z['x'] >= 4) & (z['x'] <= 20)
    assert np.isfinite(z['zc'][m]).all()
    ystar, yc = z['yp_star'][m], z['yp_c'][m]
    R[nm] = dict(star=ystar.mean(), calc=yc.mean(), h=2 * yc.mean(), zc=z['zc'][m].mean() / 0.00775,
                 w=span_weighted(z['x'][m], z['y'][m], yc))
    L += [f'{nm}:  source {STAR_SRC[tag]}',
          f'   exported STAR field "Wall Y+" (cell centroid, STAR definition): {stats(ystar)}',
          f'   z_c u_tau / nu_w from own face shear and centroid height z_c: {stats(yc)}   [convention used in the column: cell centre]',
          f'   mean z_c = {z["zc"][m].mean() * 1e6:.2f} um = {z["zc"][m].mean() / 0.00775:.5f} D; mean tau_w = {z["tau"][m].mean():.3f} Pa; '
          f'ratio exported / computed = {np.mean(ystar / yc):.3f}',
          f'   cell-height based (2 z_c u_tau / nu_w): {stats(2 * yc)}',
          f'   span-weighted mean (0.5 D x-bins) of z_c u_tau / nu_w: {R[nm]["w"]:.4f}']
for c, nm in (('c20bw', '20M LES'), ('c50b', '50M ILES'), ('c100b', '100M DNS'), ('c193b', '193M DNS (b010)')):
    z = np.load(os.path.join(S, f'yp_{c}.npz'))
    wgt = z['dx'] * z['dy']
    R[nm] = dict(node=z['yp'].mean(), w=np.sum(z['yp'] * wgt) / wgt.sum())
    L += [f'{nm}:  source {DNS_SRC[c]} (+ grid_<n>)',
          f'   dz u_tau / nu_w, dz = first node distance, own tau_w   [convention used in the column: first point]: {stats(z["yp"])}',
          f'   area-weighted (dx dy) mean: {R[nm]["w"]:.4f};  mean dz = {z["dz"].mean() / 0.00775:.5f} D; mean tau_w = {z["tau"].mean():.3f} Pa; '
          f'mean dx+ {np.mean(z["dx"] * z["yp"] / z["dz"]):.2f}, dy+ {np.mean(z["dy"] * z["yp"] / z["dz"]):.2f}']
L += ['', '## Column for Table 1, mean over the plate, x/D 4-20. Two conventions:',
      '# A: y+ at the first point (STAR cell centroid z_c = 20.0 um; 3DNS first node dz = 40.0 um, 0.00516 D). Not the same physical height.',
      '# B: y+ at the same physical height, 40 um: STAR cell height 2 z_c (top face of the first cell), 3DNS first node. Heights of the',
      '#    two solvers coincide (STAR 5M and 50M first layer 2 z_c = 40.0 um; 3DNS dz mean 0.00516 D = 40.0 um), so B compares like with like.',
      '# simulation        A: y+ (mean)  A: weighted   B: y+ (mean)  B: weighted   max y+ in x/D 4-20 (convention A for STAR, node for 3DNS)']
mx = {}
for tag, nm in (('5M', 'RANS 5M'), ('50M', 'RANS 50M')):
    z = np.load(os.path.join(S, f'ys_{tag}.npz'))
    m = (z['x'] >= 4) & (z['x'] <= 20)
    mx[nm] = z['yp_c'][m].max()
for c, nm in (('c20bw', '20M LES'), ('c50b', '50M ILES'), ('c100b', '100M DNS'), ('c193b', '193M DNS (b010)')):
    mx[nm] = np.load(os.path.join(S, f'yp_{c}.npz'))['yp'].max()
for nm in ('RANS 5M', 'RANS 50M', '20M LES', '50M ILES', '100M DNS', '193M DNS (b010)'):
    r = R[nm]
    if nm.startswith('RANS'):
        L.append(f'  {nm:16s} {r["calc"]:.2f}          {r["w"]:.2f}         {r["h"]:.2f}          {2 * r["w"]:.2f}         {mx[nm]:.2f} (B max {2 * mx[nm]:.2f})')
    else:
        L.append(f'  {nm:16s} {r["node"]:.2f}          {r["w"]:.2f}         {r["node"]:.2f}          {r["w"]:.2f}         {mx[nm]:.2f}')
L += ['', '# The exported STAR field "Wall Y+" (not used in the column) gives: ' + ', '.join(f'{k} {R[k]["star"]:.3f}' for k in ('RANS 5M', 'RANS 50M')) + '.']
import pandas as pd  # noqa: E402
for tag, nm in (('5M', 'RANS 5M'), ('50M', 'RANS 50M')):
    w = pd.read_csv('/home/sk999/Documents/4dns_filmcooled/' + STAR_SRC[tag].split(' ')[0])
    L.append(f'# {nm}: maximum of the exported "Wall Y+" over all plate faces (whole plate, x/D -15 to 25): {w["Wall Y+"].max():.3f}'
             f' (manuscript Section 2.2 quotes a maximum y+ of 1.1)')
open(OUT, 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
