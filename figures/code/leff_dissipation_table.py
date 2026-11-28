#!/usr/bin/env python3
"""Ratio of L_eff to the dissipation length C_mu k^1.5 / eps on the centre plane of the 193M 3DNS, x/D 4-20.

Usage: python3 leff_dissipation_table.py
Output: /home/sk999/Documents/ASME_2027/figures/code/data/leff_dissipation_length.txt  (only file written)
Needs: numpy only. Reads, read-only, stored fields (no time averaging, no raw snapshots):
  meff_planes/ref193_b010.npz    centre plane y = 0 (keys y0_*; x/D -2..20, 1100 x 150 points): rho, k, L_eff, |S*|,
                                 coordinates y0_A (x) and y0_B (z) in m. Stat3 batch b010 (10 FT) of C193b.
  budget_maps/ref193_b010_levels.npz   dissipation eps (W/m3, stat3 b010; eps = <Phi> - <tau_ij> d<u_i>/dx_j) on the
                                 uniform grid x/D -2..25 (0.05), z/D 0..2 (0.01), level y/D = 0 (index 6 of yl).
  fig_budget_lines/lines_193M_b010.npz  the same quantities directly at x/D 4, 10, 20 along z (centreline, line 0),
                                 extracted at the points without interpolation.
  (all under /mnt/Elements/DNS/analysis/asme2027_figs/)
Definitions
  L_eff = k^1/2 |b| / |S*|  (manuscript Eq. 1, = mu_eff / (rho k^1/2 cos theta)); stored y0_L (m).
  dissipation length  l_eps = C_mu k^3/2 / (eps/rho),  C_mu = 0.09 (= beta* of the SST model), the form of
  fig_budget_lines.norm_terms and of the manuscript text ("C_mu k^{3/2}/epsilon"). For the SST model
  mu_t/(rho k^1/2) = k^1/2/omega = l_eps where the limiter is inactive.
  ratio = L_eff / l_eps.
Mask: |S*| D/U_inf > 0.05 (as the eddy-viscosity comparison of the manuscript), k > 0, eps > 0, finite values.
Subsets in z/D (eps is stored to z/D = 2 only): A 0.3-2.0, B 0.3-1.0, C 0.1-1.0.
eps on the plane points: bilinear interpolation in (x, z) of the stored grid (eps varies smoothly on 0.05 D x 0.01 D).
"""
import os

import numpy as np

AS = '/mnt/Elements/DNS/analysis/asme2027_figs/'
OUT = '/home/sk999/Documents/ASME_2027/figures/code/data/leff_dissipation_length.txt'
D, U_INF, C_MU = 0.00775, 86.2812, 0.09
SMIN = 0.05
SUBSETS = [('A', 0.3, 2.0), ('B', 0.3, 1.0), ('C', 0.1, 1.0)]
lines = []


def P(s=''):
    lines.append(s)


def bilinear(xg, zg, F, x, z):
    """F[iz, ix] on the grid (xg, zg); values at (x, z); NaN outside or where a corner is NaN."""
    ix = np.clip(np.searchsorted(xg, x) - 1, 0, len(xg) - 2)
    iz = np.clip(np.searchsorted(zg, z) - 1, 0, len(zg) - 2)
    tx = (x - xg[ix]) / (xg[ix + 1] - xg[ix])
    tz = (z - zg[iz]) / (zg[iz + 1] - zg[iz])
    out = ((1 - tx) * (1 - tz) * F[iz, ix] + tx * (1 - tz) * F[iz, ix + 1]
           + (1 - tx) * tz * F[iz + 1, ix] + tx * tz * F[iz + 1, ix + 1])
    bad = (x < xg[0]) | (x > xg[-1]) | (z < zg[0]) | (z > zg[-1])
    return np.where(bad, np.nan, out)


def summary(r, x, z, tag):
    """range, percentiles, median and locations of the extremes of the pointwise ratio r."""
    q = np.percentile(r, [1, 5, 25, 50, 75, 95, 99])
    imin, imax = np.argmin(r), np.argmax(r)
    P(f'  {tag}: n = {r.size}; min {r[imin]:.3f} at x/D {x[imin]:.2f}, z/D {z[imin]:.2f}; '
      f'max {r[imax]:.3f} at x/D {x[imax]:.2f}, z/D {z[imax]:.2f}')
    P(f'      percentiles 1/5/25/50/75/95/99: ' + ' '.join(f'{v:.3f}' for v in q)
      + f'; fraction within 7 %: {np.mean(np.abs(r - 1) <= 0.07):.3f}; within 15 %: {np.mean(np.abs(r - 1) <= 0.15):.3f}')


ref = np.load(AS + 'meff_planes/ref193_b010.npz', allow_pickle=True)
lev = np.load(AS + 'budget_maps/ref193_b010_levels.npz')
ln = np.load(AS + 'fig_budget_lines/lines_193M_b010.npz')
assert lev['yl'][6] == 0.0
assert int(ref['batch']) == 10 and int(lev['mean_time_batch']) == 10

X, Z = ref['y0_A'] / D, ref['y0_B'] / D
rho, k, L, S = (ref['y0_' + n].astype(float) for n in ('rho', 'k', 'L', 'S'))
eps = bilinear(lev['xg'], lev['zg'], lev['eps'][6], X, Z)
with np.errstate(divide='ignore', invalid='ignore'):
    l_eps = C_MU * k ** 1.5 / (eps / rho)
    ratio = L / l_eps
ok = np.isfinite(ratio) & (ratio > 0) & (k > 0) & (eps > 0) & (L > 0) & (S * D / U_INF > SMIN) & (X >= 4) & (X <= 20)

P('# L_eff against the dissipation length C_mu k^1.5/eps, centre plane y = 0 of the 193M 3DNS (C193b, stat3 batch b010, 10 FT), x/D 4-20.')
P('# Script: figures/code/leff_dissipation_table.py (numpy only). Output: this file.')
P('# Sources (read-only, /mnt/Elements/DNS/analysis/asme2027_figs/): meff_planes/ref193_b010.npz (y0_rho, y0_k, y0_L, y0_S, y0_A, y0_B);')
P('#   budget_maps/ref193_b010_levels.npz (eps, level y/D = 0, x/D -2..25, z/D 0..2); fig_budget_lines/lines_193M_b010.npz (x/D 4, 10, 20).')
P('# Definitions: L_eff = k^1/2 |b|/|S*| (manuscript Eq. 1). l_eps = C_mu k^3/2/(eps/rho), C_mu = 0.09 (beta* of the SST model; the form')
P('#   C_mu k^{3/2}/epsilon of the manuscript). eps = <Phi> - <tau_ij> d<u_i>/dx_j (W/m3, total dissipation of the resolved k). ratio = L_eff/l_eps.')
P(f'# Mask: |S*| D/U_inf > {SMIN}, k > 0, eps > 0. Subsets in z/D: ' + '; '.join(f'{n} {a}-{b}' for n, a, b in SUBSETS)
  + ' (eps is stored to z/D = 2 only). eps interpolated bilinearly to the plane points.')
P('# The ratio 1 means L_eff equals the SST-form dissipation length. 0.93-1.07 is the "within 7 %" band of the old statement.')
P()
P('## 1. Pointwise ratio on the centre plane, x/D 4-20')
for n, a, b in SUBSETS:
    m = ok & (Z >= a) & (Z <= b)
    summary(ratio[m], X[m], Z[m], f'subset {n} (z/D {a}-{b})')
P()
P('## 2. Slab medians (1 D slabs in x/D), median of the pointwise ratio per slab')
P('  x/D slab   ' + '   '.join(f'{n} n / median / p5 / p95' for n, _, _ in SUBSETS))
slab_med = {n: [] for n, _, _ in SUBSETS}
for x0 in range(4, 20):
    row = f'  {x0:2d}-{x0 + 1:2d}    '
    for n, a, b in SUBSETS:
        m = ok & (Z >= a) & (Z <= b) & (X >= x0) & (X < x0 + 1 + (x0 == 19) * 1e-9)
        if m.sum() > 0:
            p5, md, p95 = np.percentile(ratio[m], [5, 50, 95])
            slab_med[n].append((x0 + 0.5, md))
            row += f'  {m.sum():6d} {md:6.3f} {p5:6.3f} {p95:6.3f} '
        else:
            row += '       -      -      -      - '
    P(row)
P('  Slab medians, range and location of the extremes:')
for n, a, b in SUBSETS:
    s = np.array(slab_med[n])
    P(f'    {n}: min {s[:, 1].min():.3f} at x/D {s[np.argmin(s[:, 1]), 0]:.1f}; max {s[:, 1].max():.3f} at x/D '
      f'{s[np.argmax(s[:, 1]), 0]:.1f}; median of slab medians {np.median(s[:, 1]):.3f}')
P()
P('## 3. Centreline z-profiles at x/D 4, 10, 20 (direct extraction, no interpolation; stored lines_193M_b010.npz, line 0 = centreline)')
zD = ln['zD']
for i, xs in enumerate((4, 10, 20)):
    rho_l = 0.9 if 'rho' not in ln.files else ln['rho'][i, 0]
    with np.errstate(divide='ignore', invalid='ignore'):
        r = ln['L'][i, 0] / (C_MU * ln['k'][i, 0] ** 1.5 / (ln['eps'][i, 0] / rho_l))
        Sn = ln['S'][i, 0] * D / U_INF
    for n, a, b in SUBSETS:
        m = np.isfinite(r) & (r > 0) & (zD >= a) & (zD <= b) & (Sn > SMIN)
        if m.sum() == 0:
            P(f'  x/D {xs:2d} subset {n}: no points')
            continue
        j = np.nonzero(m)[0]
        P(f'  x/D {xs:2d} subset {n}: n = {m.sum():3d}; min {r[m].min():.3f} (z/D {zD[j[np.argmin(r[m])]]:.2f}); '
          f'median {np.median(r[m]):.3f}; max {r[m].max():.3f} (z/D {zD[j[np.argmax(r[m])]]:.2f})')
P('  Check, interpolated plane against the direct lines at the same x/D and z/D (subset A): median ratio from the plane within +-0.05 D of x/D')
for i, xs in enumerate((4, 10, 20)):
    m = ok & (Z >= 0.3) & (Z <= 2.0) & (np.abs(X - xs) <= 0.05)
    P(f'    x/D {xs:2d}: plane median {np.median(ratio[m]):.3f} (n = {m.sum()})')
P()
P('## 4. Test of the old statement "L_eff within 7 % of the dissipation length"')
for n, a, b in SUBSETS:
    m = ok & (Z >= a) & (Z <= b)
    s = np.array(slab_med[n])[:, 1]
    P(f'  subset {n}: points within 0.93-1.07: {np.mean(np.abs(ratio[m] - 1) <= 0.07):.3f}; slab medians within 0.93-1.07: '
      f'{int(np.sum(np.abs(s - 1) <= 0.07))} of {s.size}; slab-median range {s.min():.3f}-{s.max():.3f}')

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, 'w') as f:
    f.write('\n'.join(lines) + '\n')
print('\n'.join(lines))
