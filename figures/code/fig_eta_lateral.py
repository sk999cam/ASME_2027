"""Lateral distribution of the wall effectiveness eta at x/D = 4, 10 and 20, all cases (paper figure after F12, Results 4.1).

Usage: python3 fig_eta_lateral.py   (writes /home/sk999/Documents/ASME_2027/figures/fig_eta_lateral.pdf
                                     and figures/code/data/eta_lateral_table.txt)

Panels: (a) x/D 4, (b) x/D 10, (c) x/D 20; eta against y/D over one pitch (-3 to 3), shared y axis.
Data: the plate data and the cached plate vertices read by fig_eta_x.py (193M DNS = batch b010, other 3DNS rungs b006;
  RANS = wall_plate.csv face centres; experiment id727 low FST, id637 high FST). Style table (colours, line styles, widths,
  markers) imported from fig_eta_x.py.
Binning: bins of 0.1 D in x (edges -2.0 + 0.1 k) and 0.1 D in y (edges -3 to 3). Bin means of the plate points; the station
  value is the mean of the x-bins whose centres lie within +-0.26 D of the station, at x/D 20 the bins 19.5-20.0
  (as eta_y15_table.txt). Lateral resolution is 0.1 D bins for all cases (3DNS: vertex values; RANS: face centres; experiment:
  the 0.04 D map points).
Experiment: the map spans three pitches (holes at z/D 0, +-6); z is folded onto one pitch with mod(z + 3, 6) - 3 (phase
  average of the three pitches, both sides kept in the plot). Markers every second 0.1 D bin.
Table values use the profile symmetrised about y/D = 0 (mean of the +y and -y bins) and |y/D| from 0 to 3.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functions import set_mpl_params
import fig_eta_x as FX  # noqa: E402

OUT = '/home/sk999/Documents/ASME_2027/figures/fig_eta_lateral.pdf'
HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, 'data', 'eta_lateral_table.txt')
TABLE_Y15 = os.path.join(HERE, 'data', 'eta_y15_table.txt')
PREVIEW = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/s6/fig_eta_lateral_preview.png'
STATIONS = (4, 10, 20)
YE = np.round(np.arange(-3.0, 3.0 + 1e-9, 0.1), 6)
YC = 0.5 * (YE[1:] + YE[:-1])
BANDS = ((0.0, 0.75), (0.75, 2.25), (2.25, 3.0))


def xwin(xc, q):
    return (xc >= FX.XMAX - 0.5) & (xc <= FX.XMAX) if q >= FX.XMAX else np.abs(xc - q) < 0.26


def profiles(x, y, e):
    """Mean eta on the (x bin, y bin) grid, then the mean of the x bins of each station -> {station: profile over YC}."""
    xc = 0.5 * (FX.XE[1:] + FX.XE[:-1])
    ix = np.digitize(x, FX.XE) - 1
    iy = np.digitize(y, YE) - 1
    ok = (ix >= 0) & (ix < len(xc)) & (iy >= 0) & (iy < len(YC)) & np.isfinite(e)
    n = len(xc) * len(YC)
    flat = ix[ok] * len(YC) + iy[ok]
    s = np.bincount(flat, e[ok], n).reshape(len(xc), len(YC))
    k = np.bincount(flat, None, n).reshape(len(xc), len(YC))
    g = np.where(k > 0, s / np.maximum(k, 1), np.nan)
    return {q: np.nanmean(g[xwin(xc, q)], axis=0) for q in STATIONS}, xc


def sym(p):
    """Profile over |y|: centres 0.05 ... 2.95 (mean of the +y and -y bins)."""
    n = len(p) // 2
    return 0.5 * (p[n:] + p[:n][::-1])


YA = YC[len(YC) // 2:]


def band_split(ps):
    out = []
    for a, b in BANDS:
        w = np.clip(np.minimum(YE[1:][len(YC) // 2:], b) - np.maximum(YE[:-1][len(YC) // 2:], a), 0, None)
        out.append(np.nansum(ps * w) / 3.0)
    return out


def halfwidth(ps):
    """|y/D| where the symmetrised profile first falls to half its centreline value (linear interpolation of bin centres)."""
    half = 0.5 * np.nanmean(ps[:2])
    for i in range(2, len(ps)):
        if ps[i] <= half < ps[i - 1]:
            return YA[i - 1] + (ps[i - 1] - half) / (ps[i - 1] - ps[i]) * (YA[i] - YA[i - 1])
    return np.nan


def stats(p):
    ps = sym(p)
    cl = np.nanmean(ps[:2])                                  # |y/D| < 0.1
    y15 = np.nanmean(ps[np.abs(YA - 1.5) < 0.099])           # ||y/D| - 1.5| < 0.1
    mid = np.nanmean(ps[YA > 2.8])                           # |y/D| 2.81-3.0 band, as mid-pitch of fig_eta_x.py (bins 2.8-3.0)
    span = np.nansum(ps * 0.1) / 3.0
    b = band_split(ps)
    return dict(cl=cl, y15=y15, mid=mid, span=span, hw=halfwidth(ps), b1=b[0], b2=b[1], b3=b[2], nnan=int(np.isnan(ps).sum()))


def exp_map(fn):
    x = np.loadtxt(FX.EXP + 'x_D.txt').ravel()
    z = np.loadtxt(FX.EXP + 'z_D.txt').ravel()
    e = np.loadtxt(FX.EXP + fn).ravel()
    return x, np.mod(z + 3.0, 6.0) - 3.0, e


def main():
    set_mpl_params(9 / 22, grid_on=True)       # 9 pt text at print (8 pt legend), full-width include at scale 1
    plt.rcParams['axes.prop_cycle'] = cycler(color=FX.OKABE_ITO)
    FS = plt.rcParams['font.size']
    lw0 = plt.rcParams['lines.linewidth']
    prof, st = {}, {}
    for r in FX.ORDER:
        x, y, e = FX.rans_points(r) if r in FX.RANS else FX.plate_points(r)
        prof[FX.LABEL.get(r, r)], _ = profiles(x, y, e)
    for nm, fn in (('experiment, low FST', FX.EXP_FILE), ('experiment, high FST', FX.EXP_FILE_HI)):
        prof[nm], _ = profiles(*exp_map(fn))
    names = list(prof)
    for nm in names:
        for q in STATIONS:
            st[(nm, q)] = stats(prof[nm][q])
    # reference span averages: eta-bar of fig_eta_x.py (lateral mean over the plate rows), same x window
    ref = {}
    for r in FX.ORDER:
        xb, lat = FX.lateral(r)
        for q in STATIONS:
            ref[(FX.LABEL.get(r, r), q)] = FX.at(xb, lat, q)
    xe = np.loadtxt(FX.EXP + 'x_D.txt')[0]
    for nm, fn in (('experiment, low FST', FX.EXP_FILE), ('experiment, high FST', FX.EXP_FILE_HI)):
        ee = np.nanmean(np.loadtxt(FX.EXP + fn), axis=0)
        for q in STATIONS:
            ref[(nm, q)] = FX.at(xe, ee, q)
    # the span values of eta_y15_table.txt (stations 10 and 20 only)
    tab = {}
    for ln in open(TABLE_Y15):
        p = ln.split()
        if ln.startswith('MODEL MINUS'):
            break
        if len(p) >= 13 and ln[:22].strip() in names:
            tab[ln[:22].strip()] = {10: float(p[-5]), 20: float(p[-4])}
    # ---- figure
    fig, axs = plt.subplots(1, 3, figsize=(7.5, 2.4), sharey=True)
    zo = {nm: 3 + k for k, nm in enumerate(sorted([FX.LABEL.get(r, r) for r in FX.ORDER],
                                                   key=lambda q: FX.lum(FX.STYLE[[k for k in FX.ORDER if FX.LABEL.get(k, k) == q][0]][0])))}
    for n, (ax, q) in enumerate(zip(axs, STATIONS)):
        for r in FX.ORDER:
            nm = FX.LABEL.get(r, r)
            c, ls = FX.STYLE[r]
            lw = 2.0 * lw0 if r == 'RANS 5M' else lw0
            p = prof[nm][q]
            m = np.isfinite(p)
            ax.plot(YC[m], p[m], color=c, ls=ls, lw=lw, zorder=zo[nm], label=nm)
        for nm, mk in (('experiment, low FST', 'o'), ('experiment, high FST', 's')):
            p = prof[nm][q]
            m = np.isfinite(p)
            ax.plot(YC[m][::2], p[m][::2], marker=mk, ls='none', color='k', mfc='none', ms=3.5, zorder=2, label=nm)
        ax.set_xlim(-3, 3)
        ax.set_xticks([-3, -2, -1, 0, 1, 2, 3])
        ax.set_ylim(0, 1.0)
        ax.set_xlabel(r'$y/D$')
        ax.text(0.04, 0.96, f'({"abc"[n]}) ' + r'$x/D=%d$' % q, transform=ax.transAxes, ha='left', va='top')
    axs[0].set_ylabel(r'$\eta$')
    fig.tight_layout(pad=0.3, w_pad=0.4, rect=(0, 0.12, 1, 1))
    hs, ls_ = axs[0].get_legend_handles_labels()
    fig.legend(hs, ls_, loc='lower center', ncol=8, frameon=False, fontsize=FS - 1, handlelength=1.1, columnspacing=0.5,
               handletextpad=0.3, borderaxespad=0.1)
    os.makedirs(os.path.dirname(PREVIEW), exist_ok=True)
    fig.savefig(OUT)
    fig.savefig(PREVIEW, dpi=200)
    print('size in', fig.get_size_inches())
    # ---- table
    L = ['# Lateral distribution of eta at x/D 4, 10, 20 from fig_eta_lateral.py (python3 fig_eta_lateral.py).',
         '# Bins of 0.1 D in x and y; station value = mean of the x bins within +-0.26 D of the station (x/D 20: bins 19.5-20.0), as eta_y15_table.txt.',
         '# Profiles symmetrised about y/D = 0 (mean of the +y and -y bins; experiment: three pitches folded with mod(z+3,6)-3, then symmetrised).',
         '# centreline: |y/D| < 0.1; y15: ||y/D| - 1.5| < 0.1 (both sides); mid-pitch: bins with |y/D| 2.8-3.0; span: mean of the profile over |y/D| 0-3.',
         '# halfwidth: |y/D| where eta first falls to half the centreline value (linear interpolation between 0.1 D bin centres).',
         '# bands: contribution of |y/D| < 0.75, 0.75-2.25, 2.25-3 to the span average (integral over the band divided by 3 D); the three add up to span.',
         '# 193M DNS = batch b010, other 3DNS rungs b006. Experiment id727 (low FST), id637 (high FST).', '']
    cols = ('centreline', 'y15', 'midpitch', 'span', 'halfwidth', 'band<0.75', 'band0.75-2.25', 'band2.25-3')
    keys = ('cl', 'y15', 'mid', 'span', 'hw', 'b1', 'b2', 'b3')
    ref_nm, lo = '193M DNS', 'experiment, low FST'
    bad = []
    for q in STATIONS:
        L.append(f'x/D = {q}')
        L.append('%-22s' % 'case' + ''.join('%15s' % c for c in cols))
        for nm in names:
            L.append('%-22s' % nm + ''.join('%15.4f' % st[(nm, q)][k] for k in keys))
        L.append('%-22s' % '193M DNS - exp low FST' + ''.join('%15.4f' % (st[(ref_nm, q)][k] - st[(lo, q)][k]) for k in keys))
        L.append('')
        for nm in names:
            d = st[(nm, q)]['span'] - ref[(nm, q)]
            if abs(d) > 0.005:
                bad.append((nm, q, st[(nm, q)]['span'], ref[(nm, q)], d))
    L.append('SPAN-AVERAGE CHECK: profile span average against eta-bar of fig_eta_x.py (same x window); tolerance 0.005')
    L.append('%-22s' % 'case' + ''.join('%14s' % f'prof {q}' + '%10s' % f'eta-bar' + '%10s' % 'diff' for q in STATIONS))
    for nm in names:
        L.append('%-22s' % nm + ''.join('%14.4f%10.4f%10.4f' % (st[(nm, q)]['span'], ref[(nm, q)], st[(nm, q)]['span'] - ref[(nm, q)]) for q in STATIONS))
    L.append('')
    L.append('Against eta_y15_table.txt (span columns at x/D 10 and 20):')
    for nm in names:
        if nm in tab:
            L.append('%-22s' % nm + '  x/D 10: profile %.4f table %.4f diff %.4f;  x/D 20: profile %.4f table %.4f diff %.4f' % (
                st[(nm, 10)]['span'], tab[nm][10], st[(nm, 10)]['span'] - tab[nm][10],
                st[(nm, 20)]['span'], tab[nm][20], st[(nm, 20)]['span'] - tab[nm][20]))
    L.append('')
    L.append('Cases outside 0.005: ' + ('none' if not bad else '; '.join(f'{b[0]} x/D {b[1]}: {b[2]:.4f} vs {b[3]:.4f} ({b[4]:+.4f})' for b in bad)))
    empty = ', '.join(f'{nm} x/D {q}: {st[(nm, q)]["nnan"]}' for nm in names for q in STATIONS if st[(nm, q)]['nnan'])
    L.append('Empty |y/D| bins in the symmetrised profile: ' + (empty or 'none'))
    open(TABLE, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
