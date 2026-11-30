"""Feedback 30 Nov 2026, item N10: mid-pitch shape factor H and skin friction C_f at the standard stations (text: "falls and rises from
x/D ~ 8 in the scale-resolving simulations, while the RANS stays on the laminar curves to x/D = 20").

Usage: python3 fb1130_n10_bl.py [out_txt]
Same data and extraction as fig_bl_params.py (BX.load of the cached bl_extract files; mid-pitch = the columns y/D = +-3 averaged;
RANS: probes bl_m of bl_summary.csv at integer x/D). Stations x/D 5, 10, 20 (nearest data point); means over x/D 4-10, 10-20 for
the 3DNS / LES (all columns in the range). Writes nothing under figures/.
"""
import sys

import numpy as np
import pandas as pd

import fig_bl_params as BP


def main():
    W = {k: BP.BX.load(t) for k, t in (('193M DNS', 'c193b'), ('20M LES', 'c20bw'))}
    O = ['N10 mid-pitch (|y/D| = 3) shape factor H and C_f x 1e3 at x/D 5 | 10 | 20, then mean over 4-10 | 10-20 (3DNS/LES: all columns; RANS: probes at integer x/D)']
    for k, w in W.items():
        o = BP.line_m(w)
        xx, hh, cc = o['x'], o['H'], o['cf']
        st = []
        for q in (5, 10, 20):
            j = np.argmin(np.abs(xx - q))
            st.append(f'H {hh[j]:.2f} Cf {cc[j] * 1e3:.2f} (x/D {xx[j]:.2f})')
        rg = []
        for lo, hi in ((4, 10), (10, 20)):
            m = (xx >= lo) & (xx <= hi)
            rg.append(f'H {np.nanmean(hh[m]):.2f} Cf {np.nanmean(cc[m]) * 1e3:.2f}')
        O.append(f'  {k:9s} ' + ' | '.join(st) + '  || ' + ' | '.join(rg))
    d = BP.rans_line(BP.RANS['RANS 50M'], 'm')
    st = []
    for q in (5, 10, 20):
        j = np.argmin(np.abs(d['xD'].values - q))
        st.append(f'H {d["H"].values[j]:.2f} Cf {d["cf"].values[j] * 1e3:.2f} (x/D {d["xD"].values[j]:.1f})')
    rg = []
    for lo, hi in ((4, 10), (10, 20)):
        m = (d['xD'].values >= lo) & (d['xD'].values <= hi)
        rg.append(f'H {d["H"].values[m].mean():.2f} Cf {d["cf"].values[m].mean() * 1e3:.2f}')
    O.append(f'  {"RANS 50M":9s} ' + ' | '.join(st) + '  || ' + ' | '.join(rg))
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
