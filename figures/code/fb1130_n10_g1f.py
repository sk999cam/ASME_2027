"""Feedback 30 Nov 2026, item N10 (gamma = 1 run, Section 4.3 "Intermittency behind the hole"): mid-pitch model gamma and C_f of the
RANS 50M run with gamma = 1 behind the hole (g1F) and of the base, at x/D 5, 10, 20 and over 4-10, 10-20, 4-20, and the C_f
difference from the 50M ILES (stat3 b006 wall means, as the text).

Usage: python3 fb1130_n10_g1f.py [out_txt]
Source (as analysis/layer_state/layer_final.rans_lines): probes bl_m_xD<n>.csv (y/D 2.91) of rans_50M_Lm25b_BR15_FST_ZPG_p0dns[_g1F]/post_run1,
gamma = value at z/D 0.1 (np.interp of the probe profile); C_f from bl_summary.csv. Probes exist at integer x/D, so the regional
means are over the integer stations inside the range (4-10: 7 stations, 10-20: 11, 4-20: 17; both ends included).
50M ILES: fig_bl_params.line_m of the cached bl_extract c50b.npz (mid-pitch columns y/D = +-3 averaged), value at the column nearest the station,
mean of the columns in the range.
"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/starccm/python')
from bl_post import read_csv  # noqa: E402
import fig_bl_params as BP  # noqa: E402

ST = '/home/sk999/Documents/4dns_filmcooled/starccm/'
CASES = {'g1F': 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns_g1F', 'base': 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns'}
D = 0.00775


def lines(case):
    S = {}
    for ln in open(ST + case + '/post_run1/bl_summary.csv').read().splitlines()[1:]:
        f = ln.split(',')
        S[f[0]] = float(f[9])
    fs = sorted(glob.glob(ST + case + '/post_run1/bl_m_xD*.csv'), key=lambda s: float(re.search(r'xD(-?\d+)', s).group(1)))
    x, g, cf = [], [], []
    for f in fs:
        p = read_csv(f)
        o = np.argsort(p['Z'])
        x.append(float(re.search(r'xD(-?\d+)', f).group(1)))
        g.append(np.interp(0.1, p['Z'][o] / D, p['Intermittency'][o]))
        cf.append(S[os.path.basename(f)[:-4]])
    return np.array(x), np.array(g), np.array(cf)


def main():
    O = []
    P = O.append
    res = {k: lines(c) for k, c in CASES.items()}
    w = BP.BX.load('c50b')
    o = BP.line_m(w)
    xl, cl = o['x'], o['cf']
    P('N10 g1F: mid-pitch model gamma (z/D 0.1, y/D 2.91) and C_f x 1e3; x/D 5 | 10 | 20 | mean 4-10 | 10-20 | 4-20')
    for k, (x, g, cf) in res.items():
        stg = [g[x == q][0] for q in (5, 10, 20)]
        rg = [g[(x >= lo) & (x <= hi)].mean() for lo, hi in ((4, 10), (10, 20), (4, 20))]
        stc = [cf[x == q][0] * 1e3 for q in (5, 10, 20)]
        rc = [cf[(x >= lo) & (x <= hi)].mean() * 1e3 for lo, hi in ((4, 10), (10, 20), (4, 20))]
        P(f'  {k:5s} gamma ' + ' '.join(f'{v:.3f}' for v in stg) + ' | ' + ' '.join(f'{v:.3f}' for v in rg) + '   C_f ' + ' '.join(f'{v:.2f}' for v in stc) + ' | ' + ' '.join(f'{v:.2f}' for v in rc))
    stc3 = [cl[np.argmin(np.abs(xl - q))] * 1e3 for q in (5, 10, 20)]
    rc3 = [np.mean(cl[(xl >= lo) & (xl <= hi)]) * 1e3 for lo, hi in ((4, 10), (10, 20), (4, 20))]
    P('  50M ILES C_f ' + ' '.join(f'{v:.2f}' for v in stc3) + ' | ' + ' '.join(f'{v:.2f}' for v in rc3))
    x, g, cf = res['g1F']
    d = [(cf[x == q][0] * 1e3 - c) / c * 100 for q, c in zip((5, 10, 20), stc3)]
    P('  g1F C_f minus 50M ILES, percent of the 50M ILES, x/D 5 | 10 | 20: ' + ' '.join(f'{v:+.1f}' for v in d))
    m = (x >= 10) & (x <= 20)
    di = [(cf[i] * 1e3 - cl[np.argmin(np.abs(xl - x[i]))] * 1e3) / (cl[np.argmin(np.abs(xl - x[i]))] * 1e3) * 100 for i in np.where(m)[0]]
    P(f'  g1F C_f minus 50M ILES at the integer stations x/D 10-20: range {min(di):+.1f} to {max(di):+.1f} %, largest |.| {max(abs(v) for v in di):.1f} % (text: within 18 %)')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
