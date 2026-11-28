"""Checks of the statements read off the Figure 10 map (fig_prt_classic_span.py), new (masked, Figure 8 method) and old (PRT_FIG8=0).

Runs the figure script twice (figure written to a scratch file, not to figures/), takes the arrays it draws, prints the numbers and
writes them to data/prt_span_method_fig8.txt (appended by hand from this output). numpy only apart from the figure script.
Cell shares are by AREA (cells differ in size), the weighting of the grey shares printed by the figure script.
"""
import os
import runpy
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, 'fig_prt_classic_span.py')
tmp = os.path.join(tempfile.gettempdir(), 'prt_statements_scratch.png')


def run(fig8):
    os.environ['PRT_FIG8'] = '1' if fig8 else '0'
    os.environ['MAP_OUT'] = tmp
    so, sys.stdout = sys.stdout, open(os.devnull, 'w')
    try:
        g = runpy.run_path(SCRIPT)
    finally:
        sys.stdout.close()
        sys.stdout = so
    return g


for fig8 in (True, False):
    g = run(fig8)
    P, GM, A, xe, ze = g['P1'], g['GREY_MASK'], g['AREA'], g['xe'], g['ze']
    X, Z = np.meshgrid(xe, ze, indexing='ij')
    print(f'==== {"NEW masked (Figure 8 method)" if fig8 else "OLD unmasked"} ====')
    s = (X >= 10) & (X < 20) & (Z < 0.2)
    print(f'(a) grey share x/D 10-20, z/D < 0.2: by area {(A * GM)[s].sum() / A[s].sum():.3f}; by cell count {GM[s].mean():.3f}')
    box = (X >= 4) & (X <= 20) & (Z <= 2.0)
    dr = box & ~GM
    print(f'(b) drawn area share with Pr_t < 0.9, x/D 4-20, z/D 0-2: {(A * (P < 0.9))[dr].sum() / A[dr].sum():.3f} '
          f'(by cell count {(P < 0.9)[dr].mean():.3f}); drawn area {A[dr].sum():.2f} D^2')
    # also z/D >= 0.2 only (outside the wall layer)
    d2 = dr & (Z >= 0.2)
    print(f'    same, z/D 0.2-2: {(A * (P < 0.9))[d2].sum() / A[d2].sum():.3f}; area with Pr_t >= 0.9: {(A * (P >= 0.9))[dr].sum():.2f} D^2')
    print('(c) column minimum of Pr_t over drawn cells, z/D 0-2 (z/D, Pr_t); and over z/D >= 0.2:')
    for xq in (5, 10, 15, 20):
        j = int(np.abs(xe - (xq - 0.05 if xq == 20 else xq)).argmin())
        col = np.where(~GM[j] & (ze <= 2.0), P[j], np.nan)
        i = np.nanargmin(col)
        col2 = np.where(~GM[j] & (ze <= 2.0) & (ze >= 0.2), P[j], np.nan)
        i2 = np.nanargmin(col2)
        print(f'    x/D {xe[j]:.2f}: min {col[i]:.3f} at z/D {ze[i]:.3f}; z/D >= 0.2: min {col2[i2]:.3f} at z/D {ze[i2]:.3f}')
    print(f'(d) grey share of the area, x/D 4-20, z/D 0-2: {(A * GM)[box].sum() / A[box].sum():.3f}')
