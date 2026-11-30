"""Feedback 30 Nov 2026, item N10 (Section 4.3, Table 2): span-averaged eta of the a posteriori RANS 50M runs over x/D 4-10, 10-20, 4-20 and the recovered share
over x/D 4-20, with the empty 0.1 D bins of the RANS span-averaged line filled by linear interpolation in x (gap-filled), beside the value of
the rebuilt table data/aposteriori_table.txt (plain mean of the finite bins).

Usage: python3 fb1130_n10_apost.py [out_txt]   (read only)
Definitions: fig_aposteriori.py / fig_eta_x.py (wall_plate.csv faces, bl_post.lateral_mean, 0.1 D bins, both ends included);
rec(4-20) = 1 - [sum over the windows 4-10 and 10-20 of (193M - run)] / [same for the base], as in the rebuilt table.
Also the lateral-profile maximum difference over x/D 10-20 (29 bins of |y/D| of fig_aposteriori.profile_plain; the faces of the run, no gap problem
because the bins are in |y|) for the 20M LES and the runs, and the 20M LES values at the stations.
"""
import sys

import numpy as np

import fig_eta_x as FX
import fig_aposteriori as A

REG = ((4, 10), (10, 20), (4, 20))


def gf(x, y):
    ok = np.isfinite(y)
    return np.where(x >= x[ok].min(), np.interp(x, x[ok], y[ok]), np.nan)


def wm(x, y, a, b, fill):
    if fill:
        y = gf(x, y)
    m = (x >= a - 1e-9) & (x <= b + 1e-9)
    return float(np.nanmean(y[m]))


def main():
    xb, lat = FX.lateral('193M')
    ref = [wm(xb, lat, a, b, True) for a, b in REG]
    res = {}
    prof = {}
    for r in A.RUNS:
        x, y, e = A.plate(r)
        xb_, lat_ = FX.lateral('RANS 50M') if False else (None, None)
        from bl_post import lateral_mean, D
        xc, la = lateral_mean(x * D, y * D, e, np.arange(-2 * D, 25.5 * D, 0.1 * D))
        xc = xc / D
        res[r[0]] = ([wm(xc, la, a, b, True) for a, b in REG], [wm(xc, la, a, b, False) for a, b in REG])
        prof[r[0]] = A.profile_plain(x, y, e)
    xl, ll = FX.lateral('20M LES')
    res['LES 20M'] = ([wm(xl, ll, a, b, True) for a, b in REG], [wm(xl, ll, a, b, False) for a, b in REG])
    xp, yp, ep = FX.plate_points('20M LES')
    prof['LES 20M'] = A.profile_plain(xp, yp, ep)
    x3, y3, e3 = FX.plate_points('193M')
    p193 = A.profile_plain(x3, y3, e3)
    base = res['base'][0]
    O = ['N10 a posteriori runs: span-averaged eta (gap-filled) x/D 4-10 | 10-20 | 4-20 ; differences from the 193M DNS; rec(4-20) gap-filled; rec with plain nanmean of finite bins; max |profile - 193M| over x/D 10-20',
         f'  193M DNS      ' + ' '.join(f'{v:.4f}' for v in ref)]
    for k, (f_, n_) in res.items():
        d = [f_[i] - ref[i] for i in range(3)]
        rec = 1 - sum(ref[i] - f_[i] for i in (0, 1)) / sum(ref[i] - base[i] for i in (0, 1))
        refn = [wm(xb, lat, a, b, False) for a, b in REG]
        basen = res['base'][1]
        recn = 1 - sum(refn[i] - n_[i] for i in (0, 1)) / sum(refn[i] - basen[i] for i in (0, 1))
        pm = np.nanmax(np.abs(prof[k] - p193))
        O.append(f'  {k:10s} ' + ' '.join(f'{v:.4f}' for v in f_) + '  diff ' + ' '.join(f'{v:+.4f}' for v in d)
                 + f'  rec {100 * rec:6.1f} % (nanmean {100 * recn:6.1f} %)  max|prof diff| {pm:.3f}')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
