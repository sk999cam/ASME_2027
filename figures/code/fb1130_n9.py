"""Feedback 30 Nov 2026, item N9 (and the plane means of N10): intermittency gamma at the standard stations and regions.

Usage: python3 fb1130_n9.py [out_txt]

Detector gamma (193M DNS b010 and 20M LES b006): _gamma_extract_v.load_z010(tag)['gamma'] on the plane z/D = 0.1 (high-pass
spanwise stress, T = 2 D/U, smoothed 1 D/U, Otsu threshold of the 193M applied to both; policy of _gamma_extract_v.POLICY),
exactly as fig_spots.py (lower panel) and fig_eta_x.py (panel c).
  mid-pitch (a) = the lines y/D = -3 and +3 averaged, as fig_spots.py (the curve shown for both runs);
  mid-pitch (b) = the band |y/D| 2.81-3.0 averaged, as fig_eta_x.py (the grey 193M curve).
Station values by linear interpolation in x (np.interp, as fig_spots.py); regional means = mean over the x columns (0.02 D) with
x/D in [lo, hi].
RANS 50M: transported intermittency of the gamma-Re_theta model, cells with 0.094 < z/D < 0.102 (fig_wall_state.rans_slab),
regridded onto y/D = 3 in steps of 0.04 D (fig_spots.py); a model variable, not the detector.
Plane means (N10): mean over y of gamma on the plane z/D 0.1, all y (|y/D| <= 3), same x ranges.
"""
import sys
import warnings

import numpy as np

warnings.filterwarnings('ignore')
import _gamma_extract_v as GV  # noqa: E402
import fig_wall_state as WS  # noqa: E402

ST = (5, 10, 20)
REG = ((4, 10), (10, 20), (4, 20))


def main():
    O = []
    P = O.append
    x = GV.XG
    g = {}
    for tag, nm in (('c193b', '193M DNS'), ('c20bw', '20M LES')):
        G = GV.load_z010(tag)['gamma']
        g[nm] = dict(line=0.5 * (G[:, 0] + G[:, -1]), band=G[:, np.where(np.abs(GV.YG) >= 2.81 - 1e-9)[0]].mean(1), plane=G.mean(1))
    P(f'detector threshold policy: {GV.POLICY}; log10 threshold 193M {GV.policy_logth("c193b"):.3f}')
    r = WS.rans_slab()
    xr = np.arange(-3.0, 21.0 + 1e-9, 0.04)
    sel = (r['z'] > 0.094) & (r['z'] < 0.102)
    gr = WS.regrid(r['x'][sel], r['y'][sel], r['g'][sel], xr, np.array([3.0]), 0.15)[:, 0]
    ok = np.isfinite(gr)
    # RANS plane mean: regrid over y as well
    ys = np.arange(-3.0, 3.0 + 1e-9, 0.04)
    xs_ = np.arange(-3.0, 21.0 + 1e-9, 0.04)
    gp = WS.regrid(r['x'][sel], r['y'][sel], r['g'][sel], xs_, ys, 0.15)
    for key, title in (('line', 'mid-pitch gamma, lines y/D = +-3 (fig_spots definition)'), ('band', 'mid-pitch gamma, band |y/D| 2.81-3.0 (fig_eta_x definition)')):
        P(f'N9 {title}')
        P('   run          x/D 5   x/D 10  x/D 20 | mean 4-10  10-20  4-20')
        for nm in ('193M DNS', '20M LES'):
            a = g[nm][key]
            st = [np.interp(q, x, a) for q in ST]
            rg = [float(np.mean(a[(x >= lo - 1e-9) & (x <= hi + 1e-9)])) for lo, hi in REG]
            P(f'   {nm:11s} ' + ' '.join(f'{v:7.3f}' for v in st) + ' | ' + ' '.join(f'{v:7.3f}' for v in rg))
        if key == 'line':
            st = [np.interp(q, xr[ok], gr[ok]) for q in ST]
            rg = [float(np.nanmean(gr[(xr >= lo - 1e-9) & (xr <= hi + 1e-9)])) for lo, hi in REG]
            P(f'   {"RANS 50M":11s} ' + ' '.join(f'{v:7.3f}' for v in st) + ' | ' + ' '.join(f'{v:7.3f}' for v in rg) + '   (model gamma, y/D = 3, z/D ~ 0.1)')
        if key == 'band':
            yb = np.array([2.81, 2.85, 2.89, 2.93, 2.97, 3.0])
            gb = np.nanmean(WS.regrid(r['x'][sel], r['y'][sel], r['g'][sel], xr, yb, 0.15), axis=1)
            okb = np.isfinite(gb)
            st = [np.interp(q, xr[okb], gb[okb]) for q in ST]
            rg = [float(np.nanmean(gb[(xr >= lo - 1e-9) & (xr <= hi + 1e-9)])) for lo, hi in REG]
            P(f'   {"RANS 50M":11s} ' + ' '.join(f'{v:7.3f}' for v in st) + ' | ' + ' '.join(f'{v:7.3f}' for v in rg) + '   (model gamma, y/D 2.81-3.0, z/D ~ 0.1)')
        if True:
            d = np.abs(g['20M LES'][key] - g['193M DNS'][key])
            for lo, hi in REG:
                m = (x >= lo - 1e-9) & (x <= hi + 1e-9)
                i = np.argmax(np.where(m, d, -1))
                P(f'     |LES - 193M| ({key}): x/D {lo}-{hi}: mean {d[m].mean():.3f}, max {d[i]:.3f} at x/D {x[i]:.2f}; signed mean (LES - 193M) '
                  f'{np.mean((g["20M LES"][key] - g["193M DNS"][key])[m]):+.3f}')
            m = x <= 20 + 1e-9
            i = np.argmax(np.where(m, d, -1))
            P(f'     whole range x/D <= 20: max |LES - 193M| {d[i]:.3f} at x/D {x[i]:.2f}  (text: 0.145 at 11.7, band definition)')
            m2 = (x >= 16) & (x <= 20 + 1e-9)
            P(f'     max |LES - 193M| over x/D 16-20: {d[m2].max():.3f}  (text: within 0.03 from x/D 16)')
            for nm in ('193M DNS', '20M LES'):
                a = g[nm][key]
                mm = (x >= 0) & (x <= 20 + 1e-9) & (a > 0.8)
                P(f'     first x/D with {key} gamma > 0.8, {nm}: ' + (f'{x[mm][0]:.2f}' if mm.any() else 'none'))
    P('N10 plane z/D = 0.1, mean over y (all |y/D| <= 3) of gamma: x/D 5 | 10 | 20 and means over 4-10 | 10-20 | 4-20 | -3..20')
    for nm in ('193M DNS', '20M LES'):
        a = g[nm]['plane']
        P(f'   {nm:11s} ' + ' '.join(f'{np.interp(q, x, a):7.3f}' for q in ST) + ' | ' + ' '.join(
            f'{float(np.mean(a[(x >= lo - 1e-9) & (x <= hi + 1e-9)])):7.3f}' for lo, hi in REG + ((-3, 20),)))
    pa = np.nanmean(gp, axis=1)
    P(f'   {"RANS 50M":11s} ' + ' '.join(f'{np.interp(q, xs_[np.isfinite(pa)], pa[np.isfinite(pa)]):7.3f}' for q in ST) + ' | ' + ' '.join(
        f'{float(np.nanmean(pa[(xs_ >= lo - 1e-9) & (xs_ <= hi + 1e-9)])):7.3f}' for lo, hi in REG + ((-3, 20),)) + '   (model gamma, regridded plane)')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
