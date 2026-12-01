#!/usr/bin/env python3
"""Statistical convergence of the 193M DNS between the stat3 averaging batches b006 (6 FT) and b010 (10 FT), and the averaging
lengths of the four 3DNS runs of Table 1.

Usage: python3 -B convergence_b006_b010.py        Output: figures/code/data/convergence_b006_b010.txt (only file written)
Needs numpy and, if data/hole_sections_c193b_b006.csv or _b010.csv is missing, the hole_loss module of 4dns_filmcooled
(read-only; the diffuser sections are then computed from the stat3 hole blocks on /mnt/Elements, about 30 min per batch).

Definitions
  FT: one flow-through time 40 D / U_inf = 40 x 7.75 mm / 86.28 m/s = 3.5929 ms (manuscript, Section 2.1; the run
      folders' stat3_batches.txt column 2 is the averaging time of the batch file, one batch = 1 FT).
  BR (Table 1 definition): median over the diffuser cross-sections s/D in (-3.0, -0.8) (sections every 0.2 D normal to the
      hole axis; section list of hole_loss.sections) of the section mass flow, divided by 3.664e-3 kg/s
      (4dns_filmcooled/analysis/hole_discharge/plots.py main(), results/summary.txt). The coolant-face monitor value
      (monitor_dns.dat over the batch window, validation_dns/validate_dns.py br()) is given as the second definition.
  Span-averaged effectiveness: eta_lateral.txt of dns/python/plot_stat3.py (area-weighted lateral mean over one pitch of the
      plate cells with sub-cell binning; bins of 0.1 D whose cells exist, 'valid cells only'), as panel (a) of fig_eta_x.py.
      Window mean = mean of the bin values with bin centre in [x0, x1] (fig_eta_x.window_means). b006 from pictures_job14,
      b010 from pictures_job18 of C193b_BR15.
  Change b006 -> b010 = (value_b010 - value_b006) / value_b006.
  b006 and b010 are cumulative averages from the same start (monitor window start 4.4126 ms and 4.4130 ms), so b006 is the
  first 6 FT of b010 and the two are not independent.
"""
import os
import sys

import numpy as np
import pandas as pd

RUN = '/mnt/Elements/DNS/film_cooling/C193b_BR15/'
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
OUT = os.path.join(DATA, 'convergence_b006_b010.txt')
FT = 40 * 0.00775 / 86.28
MDOT_REF = 3.664e-3
ETA = {6: RUN + 'pictures_job14/stat3_b006/eta_lateral.txt', 10: RUN + 'pictures_job18/stat3_b010/eta_lateral.txt'}
RUNS = {'20M LES (C20bW)': '/mnt/Tank/DNS/film_cooling/C20bW_BR15/', '50M ILES (C50b)': '/mnt/Tank/DNS/film_cooling/C50b_BR15/',
        '100M DNS (C100b)': '/mnt/Elements/DNS/film_cooling/C100b_BR15/', '193M DNS (C193b)': RUN}
TABLE_FT = {'20M LES (C20bW)': 6, '50M ILES (C50b)': 6, '100M DNS (C100b)': 6, '193M DNS (C193b)': 10}
TABLE_BR = {'RANS 5M': 1.591, 'RANS 50M': 1.592, '20M LES (C20bW)': 1.498, '50M ILES (C50b)': 1.516, '100M DNS (C100b)': 1.526,
            '193M DNS (C193b)': 1.521}
SUMMARY = '/home/sk999/Documents/4dns_filmcooled/analysis/hole_discharge/results/summary.txt'


def sections(b):
    f = os.path.join(DATA, f'hole_sections_c193b_b{b:03d}.csv')
    if os.path.exists(f):
        return pd.read_csv(f)
    sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/starccm/python')
    from hole_loss import dns_cells, sections as sec
    S = sec(dns_cells(RUN.rstrip('/'), b), 0.2)
    S.to_csv(f, index=False, float_format='%.8g')
    return S


def monitor_br(b):
    sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/analysis/validation_dns')
    import validate_dns as v
    t0, t1 = v.bl.B.batch_window(RUN.rstrip('/'), b)
    return v.br(RUN.rstrip('/'), t0, t1), t0, t1


def main():
    L = ['# Convergence of the 193M DNS between stat3 batches b006 and b010, and averaging lengths of the 3DNS runs.',
         '# Made by figures/code/convergence_b006_b010.py (numpy, pandas; reads the run folders read-only). Definitions below.',
         f'# FT = 40 D / U_inf = 40 x 7.75 mm / 86.28 m/s = {FT * 1e3:.4f} ms (manuscript Section 2.1).',
         '# b006 and b010 are cumulative averages from the same start: b006 = first 6 FT of b010 (not independent).',
         '# Change = (b010 - b006) / b006.', '']
    # --- BR
    L += ['## 1(i) Blowing ratio of the 193M DNS',
          '# Table 1 definition: median over diffuser sections s/D -3.0 to -0.8 (hole_loss.sections, 0.2 D) of mdot / 3.664e-3 kg/s;',
          '# sections cached in figures/code/data/hole_sections_c193b_b0NN.csv (computed from stat3 hole blocks).']
    br = {}
    for b in (6, 10):
        S = sections(b)
        d = S[(S.s > -3.0) & (S.s < -0.8)]
        br[b] = d.mdot.median() / MDOT_REF
        L.append(f'  b{b:03d}: BR {br[b]:.4f}  (median mdot {d.mdot.median() * 1e3:.5f} g/s over {len(d)} sections; '
                 f'min/max section {d.mdot.min() * 1e3:.5f}/{d.mdot.max() * 1e3:.5f} g/s)')
    L.append(f'  change b006 -> b010: {br[10] - br[6]:+.4f} = {100 * (br[10] - br[6]) / br[6]:+.3f} %')
    L.append('# Second definition: coolant-face mass flow of monitor_dns.dat over the batch window / 3.664e-3 kg/s')
    mb = {}
    for b in (6, 10):
        (v, n), t0, t1 = monitor_br(b)
        mb[b] = v
        L.append(f'  b{b:03d}: BR {v:.4f}  ({n} monitor samples, window {t0 * 1e3:.4f}-{t1 * 1e3:.4f} ms = {(t1 - t0) / FT:.3f} FT)')
    L.append(f'  change b006 -> b010: {mb[10] - mb[6]:+.4f} = {100 * (mb[10] - mb[6]) / mb[6]:+.3f} %')
    L.append('')
    # --- eta
    L += ['## 1(ii) Span-averaged effectiveness (eta_lateral.txt, 0.1 D bins, bin centres in [x0, x1])']
    a = {b: np.loadtxt(ETA[b]) for b in ETA}
    assert np.allclose(a[6][:, 0], a[10][:, 0])
    L.append('# window      n bins  eta(b006)  eta(b010)  b010-b006   change')
    for nm, lo, hi in (('x/D 4-20', 4, 20), ('x/D 4-10', 4, 10), ('x/D 10-20', 10, 20)):
        m = (a[6][:, 0] >= lo) & (a[6][:, 0] <= hi)
        e6, e10 = np.nanmean(a[6][m, 1]), np.nanmean(a[10][m, 1])
        L.append(f'  {nm:10s}  {int(m.sum()):5d}   {e6:.5f}    {e10:.5f}    {e10 - e6:+.5f}   {100 * (e10 - e6) / e6:+.3f} %')
    dd = a[10][:, 1] - a[6][:, 1]
    m = (a[6][:, 0] >= 4) & (a[6][:, 0] <= 20)
    i = np.nanargmax(np.abs(dd[m]))
    L.append(f'  largest |b010 - b006| in one 0.1 D bin, x/D 4-20: {abs(dd[m][i]):.5f} at x/D {a[6][m, 0][i]:.2f} '
             f'({100 * abs(dd[m][i]) / a[6][m, 1][i]:.2f} % of the local b006 value)')
    L.append('')
    # --- averaging length
    L += ['## 2 Averaging length of every 3DNS simulation (stat3_batches.txt of each run: column 2 = averaging time of the batch file)',
          '# RANS 5M and 50M are steady (converged iterations), no averaging time.',
          '# simulation          batch used  averaging time (ms)  FT (= time / 3.5930 ms)  Table 1  batches in file']
    for nm, run in RUNS.items():
        rows = [ln.split() for ln in open(run + 'stat3_batches.txt') if ln.strip()]
        want = TABLE_FT[nm]
        r = [x for x in rows if int(x[0]) == want][0]
        mt = float(r[1])
        L.append(f'  {nm:20s} b{want:03d}       {mt * 1e3:9.4f}           {mt / FT:7.3f}                  {want:2d} FT    {len(rows)} (last b{int(rows[-1][0]):03d}, {float(rows[-1][1]) / FT:.2f} FT)')
    L.append('')
    # --- BR of Table 1
    L += ['## 3 Blowing ratio of every simulation, Table 1 definition (hole_discharge/results/summary.txt; 193M recomputed above)']
    sm = pd.read_csv(SUMMARY).set_index('case')
    key = {'RANS 5M': 'rans5m', 'RANS 50M': 'rans50m', '20M LES (C20bW)': 'c20bw', '50M ILES (C50b)': 'c50b',
           '100M DNS (C100b)': 'c100b', '193M DNS (C193b)': 'c193b'}
    L.append('# simulation        BR (this check)  BR (Table 1)  difference   batch')
    val = {}
    for nm, k in key.items():
        v = br[10] if nm.startswith('193M') else sm.loc[k, 'BR']
        val[nm] = v
        L.append(f'  {nm:18s} {v:.4f}           {TABLE_BR[nm]:.3f}         {v - TABLE_BR[nm]:+.4f}      '
                 + ('b010' if nm.startswith('193M') else ('steady' if nm.startswith('RANS') else 'b006')))
    ref = val['193M DNS (C193b)']
    L.append('# STAR-CCM+ BR above the 193M DNS (b010 value, this check / Table 1 value 1.521):')
    for nm in ('RANS 5M', 'RANS 50M'):
        L.append(f'  {nm}: {100 * (val[nm] - ref) / ref:+.2f} % (b010 {ref:.4f});  {100 * (TABLE_BR[nm] - 1.521) / 1.521:+.2f} % '
                 f'(Table 1 values {TABLE_BR[nm]:.3f} / 1.521);  against b006 {br[6]:.4f}: {100 * (val[nm] - br[6]) / br[6]:+.2f} %')
    open(OUT, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
