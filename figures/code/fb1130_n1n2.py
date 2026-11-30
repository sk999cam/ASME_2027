"""Feedback 30 Nov 2026, items N1 and N2: span-averaged effectiveness on the standard regions and
centreline / mid-pitch effectiveness at the standard stations, for the six simulations and the two experiments.

Usage: python3 fb1130_n1n2.py [out_txt]     (prints; optional copy of the text to out_txt; writes no paper file)

Definitions: exactly those of fig_eta_x.py (same functions imported, only the limits change).
  eta-bar region mean = nanmean of the 0.1 D bins of the span-averaged eta (eta_lateral.txt for the 3DNS runs,
    bl_post.lateral_mean of wall_plate.csv for the RANS, mean over the map rows for the experiment), bin centres with
    x/D in [a, b] (inclusive; bin centres lie at 0.05, 0.15, ...).
  centreline: |y/D| < 0.1; mid-pitch: ||y/D| - 2.91| < 0.1; bins of 0.1 D in x; value at x/D q = mean of the bins within
    +-0.26 D of q; at x/D 20 the bins 19.5-20.0 (fig_eta_x.at).
  Experiments: lowFST id727 and highFST id637 of ETA_CAzeroStudies, same layout (x_D.txt, z_D.txt; pitches folded onto
    one, holes at z/D 0, +-6; NaN removed).
"""
import sys
import numpy as np

import fig_eta_x as F

EXP = F.EXP
REG = ((4, 10), (10, 20), (4, 20))
STN = (5, 10, 20)
EXPS = {'exp id727 (low FST)': 'eta_SmoothHoles_lowFST_DR1p5_M1p5__id727.txt',
        'exp id637 (high FST)': 'eta_SmoothHoles_highFST_DR1p5_M1p5__id637.txt'}


def exp_load(fn):
    x = np.loadtxt(EXP + 'x_D.txt').ravel()
    z = np.loadtxt(EXP + 'z_D.txt').ravel()
    E = np.loadtxt(EXP + fn)
    e = E.ravel()
    ok = np.isfinite(e)
    xl, cl, mp = F.lines(x[ok], np.abs(np.mod(z + 3.0, 6.0) - 3.0)[ok], e[ok])
    xe = np.loadtxt(EXP + 'x_D.txt')[0]
    return xe, np.nanmean(E, axis=0), xl, cl, mp


def regmean(x, e, a, b, fill=True):
    """Mean of the bins with x in [a, b]. fill=True: empty bins (NaN, RANS wall faces missing from a 0.1 D bin) are first
    filled by linear interpolation in x, so that gaps do not weight the sub-ranges unevenly; fill=False: nanmean as in
    fig_eta_x.window_means (identical for the 3DNS runs and the experiment, which have no empty bins)."""
    ok = np.isfinite(e)
    if fill and ok.any():
        e = np.interp(x, x[ok], e[ok])
    m = (x >= a) & (x <= b)
    return float(np.nanmean(e[m]))


def main():
    out = []
    P = out.append
    data = {}
    for r in F.ORDER:
        x, y, e = F.rans_points(r) if r in F.RANS else F.plate_points(r)
        xc, cl, mp = F.lines(x, y, e)
        xb, lat = F.lateral(r)
        name = {'50M': '50M ILES', '100M': '100M DNS', '193M': '193M DNS'}.get(r, r)
        data[name] = dict(bar=[regmean(xb, lat, a, b) for a, b in REG],
                          bar_nanmean=[regmean(xb, lat, a, b, False) for a, b in REG],
                          cl=[F.at(xc, cl, q) for q in STN], mp=[F.at(xc, mp, q) for q in STN])
    for k, fn in EXPS.items():
        xe, ee, xl, cl, mp = exp_load(fn)
        data[k] = dict(bar=[regmean(xe, ee, a, b) for a, b in REG],
                       cl=[F.at(xl, cl, q) for q in STN], mp=[F.at(xl, mp, q) for q in STN])
    P('N1  span-averaged effectiveness (eta-bar), mean of 0.1D bins, x/D 4-10 | 10-20 | 4-20')
    for k, d in data.items():
        P(f'  {k:22s} ' + ' '.join(f'{v:.4f}' for v in d['bar']))
    P('N1-nanmean  same with empty 0.1D bins skipped (fig_eta_x convention), x/D 4-10 | 10-20 | 4-20; differs from the above only for the RANS')
    for k in ('RANS 5M', 'RANS 50M'):
        P(f'  {k:22s} ' + ' '.join(f'{v:.4f}' for v in data[k]['bar_nanmean']))
    P('N1-check  RANS eta-bar from lateral_mean in bins of 0.5 D (no empty bins), mean of the bins in range: x/D 4-10 | 10-20 | 4-20  (independent of the gap filling)')
    from bl_post import lateral_mean, D as D_
    for k in ('RANS 5M', 'RANS 50M'):
        w = F.read_csv(F.RANS[k] + '/post_run1/wall_plate.csv')
        xc_, lat_ = lateral_mean(w['X'], w['Y'], F.eta_of(w['Temperature']), np.arange(-2 * D_, 25.5 * D_, 0.5 * D_))
        P(f'  {k:22s} ' + ' '.join(f'{regmean(xc_ / D_, lat_, a, b, False):.4f}' for a, b in REG) + f'   (empty bins: {int(np.isnan(lat_[(xc_ / D_ >= 4) & (xc_ / D_ <= 20)]).sum())})')
    P('N2  centreline eta at x/D 5 | 10 | 20, then mid-pitch eta at x/D 5 | 10 | 20')
    for k, d in data.items():
        P(f'  {k:22s} ' + ' '.join(f'{v:.4f}' for v in d['cl']) + '   |   ' + ' '.join(f'{v:.4f}' for v in d['mp']))
    ref = data['193M DNS']['bar']
    P('N1a  difference from the 193M DNS (run - 193M) in eta-bar; % of the 193M value')
    for k in ('20M LES', '50M ILES', '100M DNS'):
        d = [data[k]['bar'][i] - ref[i] for i in range(3)]
        P(f'  {k:10s} abs ' + ' '.join(f'{v:+.4f}' for v in d) + '   % ' + ' '.join(f'{100 * v / ref[i]:+.2f}' for i, v in enumerate(d)))
    mx = []
    for i in range(3):
        c = [(abs(data[k]['bar'][i] - ref[i]), k, data[k]['bar'][i] - ref[i]) for k in ('20M LES', '50M ILES', '100M DNS')]
        c.sort(reverse=True)
        mx.append(c[0])
    P('  largest |diff| of the three scale-resolving runs: ' + '; '.join(
        f'{a}-{b}: {k} {v:+.4f} ({100 * v / ref[i]:+.2f} %)' for i, ((a, b), (_, k, v)) in enumerate(zip(REG, mx))))
    P('  20M LES alone: ' + '; '.join(
        f'{a}-{b}: {data["20M LES"]["bar"][i] - ref[i]:+.4f} ({100 * (data["20M LES"]["bar"][i] - ref[i]) / ref[i]:+.2f} %)'
        for i, (a, b) in enumerate(REG)))
    P('N1b  RANS against the 193M DNS (run - 193M; % of 193M)')
    for k in ('RANS 50M', 'RANS 5M'):
        d = [data[k]['bar'][i] - ref[i] for i in range(3)]
        P(f'  {k:10s} abs ' + ' '.join(f'{v:+.4f}' for v in d) + '   % ' + ' '.join(f'{100 * v / ref[i]:+.2f}' for i, v in enumerate(d)))
    P('N1c  RANS 5M minus RANS 50M (abs; % of RANS 50M)')
    r5, r50 = data['RANS 5M']['bar'], data['RANS 50M']['bar']
    P('  abs ' + ' '.join(f'{r5[i] - r50[i]:+.5f}' for i in range(3)) + '   % ' + ' '.join(f'{100 * (r5[i] - r50[i]) / r50[i]:+.3f}' for i in range(3)))
    txt = '\n'.join(out)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
