"""20M LES eddy-viscosity ratios of data/meff_les_table.txt recomputed with the exact-station span means (x/D 3.4-10.2) instead of the
aliased 0.05/0.02 D bin means; same route otherwise (_meff_span_split.load rebinned to 0.1 D, slabs of 1 D, f >= 0.2, z <= 2, z_x line).
Writes data/meff_les_table_fixed.txt (old values are read from the same call with exact=False). Usage: python3 _meff_les_table_fixed.py"""
import os

import numpy as np

import _meff_span_split as SS

HERE = os.path.dirname(os.path.abspath(__file__))
zt = np.loadtxt(os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt'))
ZXT = (zt[:, 0], zt[:, 1])
CEN = np.arange(4.5, 19.5 + 1e-9, 0.25)
FMIN = 0.2
SS.KEYS = dict(mu='cy_mu_mean', rho='cy_rho_mean', k='cy_sqrtk_mean', L='cy_Leff_mean', c='cy_cos_mean')
G = {ex: SS.load(case='C20bW', exact=ex) for ex in (False, True)}
cur = {(ex, lay): SS.compute_curve(G[ex], ZXT, CEN, 1.0, fmin=FMIN, layer=lay) for ex in (False, True) for lay in ('near', 'above')}
pick = lambda c, xq: c[int(np.abs(np.array([r['x'] for r in c]) - xq).argmin())]['tot']  # noqa: E731
mean = lambda ex, lay: SS.compute_curve(G[ex], ZXT, [12.0], 16.0, fmin=FMIN, layer=lay)[0]['tot']  # noqa: E731
T = ['# 20M LES against the 193M reference (b010), recomputed with exact-station span means at x/D 3.4-10.2 (_meff_span_exact.py);',
     '# "old" = the bin means of data/meff_les_table.txt, "new" = exact-station means; all else identical to that table. ratio = exp(ln ratio).',
     '']
for lay, ttl in (('near', 'BELOW z_x (near-wall layer)'), ('above', 'ABOVE z_x (to the strain-mask edge, z/D <= 2)')):
    T += [ttl + ': ratio old / new', f'  {"x/D":>9s} {"old":>8s} {"new":>8s}']
    for xq in (5.0, 10.0, 19.5):
        T.append(f'  {xq:9.1f} {np.exp(pick(cur[(False, lay)], xq)):8.3f} {np.exp(pick(cur[(True, lay)], xq)):8.3f}')
    T.append(f'  {"mean 4-20":>9s} {np.exp(mean(False, lay)):8.3f} {np.exp(mean(True, lay)):8.3f}')
    a, b = (np.exp([r['tot'] for r in cur[(ex, lay)]]) for ex in (False, True))
    T += [f'  range over the slabs x/D 4.5-19.5: old {a.min():.3f}-{a.max():.3f}; new {b.min():.3f}-{b.max():.3f}', '']
open(os.path.join(HERE, 'data', 'meff_les_table_fixed.txt'), 'w').write('\n'.join(T) + '\n')
print('\n'.join(T))
