"""Adiabatic effectiveness against x/D for the six rungs and the 7-7-7 data (paper Fig. F12, Results 4.1).

Usage: python3 fig_eta_x.py          (no arguments; writes /home/sk999/Documents/ASME_2027/figures/fig_eta_x.pdf)

Panels
  (a) laterally averaged eta-bar over one pitch.
  (b) centreline eta, |y/D| < 0.1 (both sides folded), bins of 0.1 D in x.
  (c) mid-pitch eta, |y/D| = 2.91 +- 0.1 (both sides folded; as analysis/far_film/far_film.py), bins of 0.1 D in x.
eta = (T0,fs - T_w) / (T0,fs - T0,c), T0,fs 300 K, T0,c 199.02 K (adiabatic wall temperature of the means).

Data
  RANS 5M, RANS 50M: starccm/rans_{5M_Lm25,50M_Lm25b}_BR15_FST_ZPG_p0dns/post_run1/wall_plate.csv (plate faces; T).
  20M LES (C20bW), 50M (C50b), 100M (C100b) 3DNS: stat3 batch b006; 193M (C193b): stat3 batch b010
    (pictures_job18/stat3_b010). Mean T at the plate vertices (k = ktip of the tip blocks). Panel (a): eta_lateral.txt of
    dns/python/plot_stat3.py (pictures_job3 / job9 / job9 / job18); panels (b), (c): the plate vertices, cached by plate_points().
  gamma_mid(x) of the 193M (panel (c), secondary axis, dashed grey): intermittency of the plane sampler z010 (z/D 0.1) of the
    b010 window, high-pass spanwise-stress detector (T = 2 D/U, Otsu threshold of the 193M intermittent band |y/D| 2 to 3, x/D 0 to 20; shaded: threshold x0.5 to x2), averaged over the mid-pitch band
    |y/D| 2.81 to 3.0 (the band of the eta line, |y/D| = 2.91 +- 0.1, as far as the sampler reaches), helper
    _gamma_extract_v.py (definition: planning/maths_audit/intermittency), 0 to 20 D.
  Experiment: ETA_CAzeroStudies, eta_SmoothHoles_lowFST_DR1p5_M1p5__id727 (7-7-7, DR 1.5, BR 1.5, Tu 0.5 %).
    (a) mean over the map rows (as validation_50M/eta.py); (b), (c) the three pitches folded onto one
    (holes at z/D 0, +-6), as far_film.py. Markers are every 8th point of the 0.1 D map.
Cache: /mnt/Elements/DNS/analysis/asme2027_figs/fig_eta_x/plate_<rung>.npz (x/D, |y|/D, eta of the plate vertices).

Status: complete. 193M on batch b010, the other rungs on b006. Centreline and mid-pitch of 3DNS rungs are vertex values binned in x;
the RANS values are face centres binned in the same way.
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
import _gamma_extract as GX  # noqa: E402      # old detector, printed comparison only
import _gamma_extract_v as GV  # noqa: E402
REPO = '/home/sk999/Documents/4dns_filmcooled'
sys.path.insert(0, REPO + '/starccm/python')
sys.path.insert(0, REPO + '/dns/python')
from bl_post import D, T0_FS, T0_C, read_csv, lateral_mean  # noqa: E402

OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
OUT = '/home/sk999/Documents/ASME_2027/figures/fig_eta_x.pdf'
TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'eta_y15_table.txt')
PREVIEW = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/s2/fig_eta_x_preview.png'
Y15_MAX = 0.35       # y-limit of panel (c)
CACHE = '/mnt/Elements/DNS/analysis/asme2027_figs/fig_eta_x'
BATCH = 6
BATCHES = {'193M': 10}
EXP = '/mnt/Tank/777_Film_Cooling_Database/ETA_CAzeroStudies/'
EXP_FILE = 'eta_SmoothHoles_lowFST_DR1p5_M1p5__id727.txt'
EXP_FILE_HI = 'eta_SmoothHoles_highFST_DR1p5_M1p5__id637.txt'      # same grid (181 x 434, x_D.txt, z_D.txt) and coverage as id727
LABEL = {'193M': '193M DNS', '100M': '100M DNS', '50M': '50M ILES'}   # legend names of the runs (STYLE keys stay as they are)

# label, colour, style
STYLE = {'193M': ('#000000', '-'), '100M': ('#009E73', '--'), '50M': ('#D55E00', ':'),      # RANS 50M is #0072B2 in all paper figures; 100M takes the freed green
         '20M LES': ('#E69F00', '-.'), 'RANS 50M': ('#0072B2', '-'), 'RANS 5M': ('#CC79A7', '--')}
RANS = {'RANS 5M': REPO + '/starccm/rans_5M_Lm25_BR15_FST_ZPG_p0dns',
        'RANS 50M': REPO + '/starccm/rans_50M_Lm25b_BR15_FST_ZPG_p0dns'}
DNS = {'20M LES': ('/mnt/Tank/DNS/film_cooling/C20bW_BR15', 'pictures_job3'),
       '50M': ('/mnt/Tank/DNS/film_cooling/C50b_BR15', 'pictures_job9'),
       '100M': ('/mnt/Elements/DNS/film_cooling/C100b_BR15', 'pictures_job9'),
       '193M': ('/mnt/Elements/DNS/film_cooling/C193b_BR15', 'pictures_job18')}
ORDER = ['RANS 5M', 'RANS 50M', '20M LES', '50M', '100M', '193M']
XMAX = 20.0           # owner rule 2026-11-26: nothing beyond x/D 20 is shown or reported
XE = np.arange(-2.0, XMAX + 0.05, 0.1)
WINDOWS = ((2.5, 7), (7, 15), (15, 20))


def eta_of(T):
    return (T0_FS - T) / (T0_FS - T0_C)


def plate_points(rung):
    """x/D, |y|/D and mean eta of the plate vertices (tip blocks, k = ktip) of the stat3 batch b006 (cached)."""
    os.makedirs(CACHE, exist_ok=True)
    BATCH = BATCHES.get(rung, 6)
    f = os.path.join(CACHE, 'plate_' + rung.replace(' ', '_') + (f'_b{BATCH:03d}' if rung in BATCHES else '') + '.npz')
    if os.path.exists(f):
        Z = np.load(f)
        return Z['x'], Z['y'], Z['e']
    import json
    from tke_io import IDX
    run = DNS[rung][0]
    info = json.load(open(os.path.join(run, 'case_info.json')))
    kp = info['ktip'] - 1
    mt = [float(l.split()[1]) for l in open(os.path.join(run, 'stat3_batches.txt'))
          if l.split() and l.split()[0] == str(BATCH)][0]
    xs, ys, es = [], [], []
    for b in info['blocks']:
        if b['hole']:
            continue
        npt = b['nk'] * b['nj'] * b['ni']
        sf = os.path.join(run, f'stat3_{b["n"]}_b{BATCH:03d}')
        ntk = os.path.getsize(sf) // 8 // npt
        S = np.memmap(sf, '<f8', 'r', shape=(b['nk'], b['nj'], b['ni'], ntk))
        T = np.array(S[kp, :, :, IDX['T']]) / mt
        g = np.memmap(os.path.join(run, f'grid_{b["n"]}'), '<f8', 'r', shape=(b['nk'], b['nj'], b['ni'], 3))
        xs.append(np.array(g[kp, :, :, 0]).ravel() / D)
        ys.append(np.array(g[kp, :, :, 1]).ravel() / D)
        es.append(eta_of(T).ravel())
        print(rung, 'block', b['n'], T.size, flush=True)
    x, y, e = np.concatenate(xs), np.concatenate(ys), np.concatenate(es)
    np.savez(f, x=x, y=y, e=e, mean_time=mt)
    return x, y, e


def rans_points(rung):
    w = read_csv(RANS[rung] + '/post_run1/wall_plate.csv')
    return w['X'] / D, w['Y'] / D, eta_of(w['Temperature'])


def exp_points(fn=EXP_FILE):
    x = np.loadtxt(EXP + 'x_D.txt').ravel()
    z = np.loadtxt(EXP + 'z_D.txt').ravel()
    e = np.loadtxt(EXP + fn).ravel()
    ok = np.isfinite(e)
    return x[ok], np.abs(np.mod(z + 3.0, 6.0) - 3.0)[ok], e[ok]


def binned(c, v, edges, sel):
    i = np.digitize(c[sel], edges) - 1
    n = len(edges) - 1
    ok = (i >= 0) & (i < n)
    s = np.bincount(i[ok], v[sel][ok], n)
    k = np.bincount(i[ok], None, n)
    return 0.5 * (edges[1:] + edges[:-1]), np.where(k > 0, s / np.maximum(k, 1), np.nan)


def lines(x, y, e):
    xc, cl = binned(x, e, XE, np.abs(y) < 0.1)
    _, mp = binned(x, e, XE, np.abs(np.abs(y) - 2.91) < 0.1)
    return xc, cl, mp


def line15(x, y, e):
    """Effectiveness on the lines y/D = +-1.5: |y/D| = 1.5 +- 0.1 (both sides folded, mean of the two), bins of 0.1 D in x."""
    return binned(x, e, XE, np.abs(np.abs(y) - 1.5) < 0.1)


def lum(c):
    """Relative luminance of a hex colour; lighter colours are drawn on top of darker ones."""
    r, g, b = (int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def lateral(rung):
    """x/D and eta-bar."""
    if rung in RANS:
        w = read_csv(RANS[rung] + '/post_run1/wall_plate.csv')
        xc, lat = lateral_mean(w['X'], w['Y'], eta_of(w['Temperature']), np.arange(-2 * D, 25.5 * D, 0.1 * D))
        return xc / D, lat
    run, pic = DNS[rung]
    b = BATCHES.get(rung, 6)
    d = np.loadtxt(os.path.join(run, pic, f'stat3_b{b:03d}', 'eta_lateral.txt'))
    return d[:, 0], d[:, 1]


def window_means(x, e):
    return [np.nanmean(e[(x >= a) & (x <= b)]) for a, b in WINDOWS]


def at(x, e, q):
    """Mean of e about x/D q: +-0.26 D, except at the domain end (q = XMAX), where the window is 19.5-20.0 as in the STAR tables."""
    m = (x >= XMAX - 0.5) & (x <= XMAX) if q >= XMAX else np.abs(x - q) < 0.26
    return np.nanmean(e[m])


def write_table(curves, exp_lines, y15_lo, xl_hi, cl_hi, mp_hi, y15_hi, ee, ee_hi, xe):
    """data/eta_y15_table.txt: eta at x/D 5, 10, 20 (centreline, y/D = +-1.5, mid-pitch, span average), regional means of the y/D = +-1.5 curve,
    model-minus-193M-DNS differences."""
    QS, REG = (5, 10, 20), ((4, 10), (10, 20), (4, 20))
    rows = {}
    for r in ORDER:
        c = curves[r]
        v = [at(c['x'], c[k], q) for k in ('cl', 'y15', 'mid') for q in QS] + [at(c['xb'], c['lat'], q) for q in QS]
        v += [np.nanmean(c['y15'][(c['x'] >= a) & (c['x'] <= b)]) for a, b in REG]
        rows[LABEL.get(r, r)] = np.array(v)
    xl = exp_lines[0]
    ex = {}
    for nm, (xx, cl_, mp_, y15_, e_) in (('experiment, low FST', (xl, exp_lines[1], exp_lines[2], y15_lo, ee)),
                                          ('experiment, high FST', (xl_hi, cl_hi, mp_hi, y15_hi, ee_hi))):
        v = [at(xx, a_, q) for a_ in (cl_, y15_, mp_) for q in QS] + [at(xe, e_, q) for q in QS]
        v += [np.nanmean(y15_[(xx >= a) & (xx <= b)]) for a, b in REG]
        ex[nm] = np.array(v)
    hdr = ('centreline 5', 'centreline 10', 'centreline 20', 'y15 5', 'y15 10', 'y15 20', 'midpitch 5', 'midpitch 10', 'midpitch 20',
           'span 5', 'span 10', 'span 20', 'y15 mean 4-10', 'y15 mean 10-20', 'y15 mean 4-20')
    L = ['# Adiabatic effectiveness eta at x/D 5, 10, 20 and regional means of the y/D = +-1.5 curve, from fig_eta_x.py (python3 fig_eta_x.py).',
         '# centreline: |y/D| < 0.1; y15: mean of the lines y/D = +1.5 and -1.5, ||y/D| - 1.5| < 0.1 (both sides folded); mid-pitch: ||y/D| - 2.91| < 0.1;',
         '# span: laterally averaged eta-bar over one pitch. Bins 0.1 D in x; value at x/D q = mean of the bins within +-0.26 D, at x/D 20 the bins 19.5-20.0.',
         '# Regional means: mean of the 0.1 D bins of the y15 curve over x/D 4-10, 10-20, 4-20 (empty bins skipped). 193M DNS = batch b010, other 3DNS rungs b006.',
         '# Experiment: id727 (low FST), id637 (high FST), 7-7-7, BR 1.5, DR 1.5; the three pitches of the map folded onto one (holes at z/D 0, +-6).',
         '', 'VALUES']
    L.append('%-22s' % 'simulation' + ''.join('%16s' % h for h in hdr))
    for nm, v in list(rows.items()) + list(ex.items()):
        L.append('%-22s' % nm + ''.join('%16.4f' % q for q in v))
    L += ['', 'MODEL MINUS 193M DNS (absolute difference in eta)']
    L.append('%-22s' % 'simulation' + ''.join('%16s' % h for h in hdr))
    ref = rows['193M DNS']
    for nm, v in rows.items():
        if nm != '193M DNS':
            L.append('%-22s' % nm + ''.join('%16.4f' % q for q in v - ref))
    L += ['', 'MODEL MINUS 193M DNS (percent of the 193M DNS value)']
    L.append('%-22s' % 'simulation' + ''.join('%16s' % h for h in hdr))
    for nm, v in rows.items():
        if nm != '193M DNS':
            L.append('%-22s' % nm + ''.join('%16.1f' % q for q in 100 * (v - ref) / ref))
    open(TABLE, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


VARIANTS = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/variants/'
# layout -> (rows, cols, figsize in, text size pt, output pdf). '2x2' is the version published in figures/ (not rewritten by the candidates).
LAYOUTS = {'2x2': (2, 2, (7.5, 5.6), 10.0, VARIANTS + 'fig_eta_x_2x2.pdf'),
           'row4': (1, 4, (7.5, 2.55), 8.0, VARIANTS + 'fig_eta_x_row4.pdf'),
           '2x2low': (2, 2, (7.5, 4.1), 9.0, OUT)}       # paper figure (owner 2026-12-02): 2 by 2, 7.5 in wide, 9 pt text, 8 pt one-line legend


def main(layout='2x2low'):
    nr, nc, figsize, pt, out_pdf = LAYOUTS[layout]
    os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
    # Drawn at the printed size (full width, include scale 1); text pt points at print -> sf = pt/22.
    set_mpl_params(pt / 22, grid_on=True)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    FS = plt.rcParams['font.size']
    fig, axs = plt.subplots(nr, nc, figsize=figsize, sharex=True)
    axs = np.atleast_1d(axs).ravel()   # (a) span average, (b) centreline, (c) y/D = +-1.5, (d) mid-pitch
    A_LAT, A_CL, A_15, A_MID = axs
    xe = np.loadtxt(EXP + 'x_D.txt')[0]
    ee = np.nanmean(np.loadtxt(EXP + EXP_FILE), axis=0)
    ex, ey, ev = exp_points()
    xl, cl, mp = lines(ex, ey, ev)
    exp_lines = (xl, cl, mp)
    ee_hi = np.nanmean(np.loadtxt(EXP + EXP_FILE_HI), axis=0)
    xl_hi, cl_hi, mp_hi = lines(*exp_points(EXP_FILE_HI))
    _, y15_lo = line15(*exp_points(EXP_FILE))
    _, y15_hi = line15(*exp_points(EXP_FILE_HI))
    mid = {}
    curves = {}                        # rung -> dict of x, centreline, y15, mid, span average (for the table)
    zo = {r: 3 + k for k, r in enumerate(sorted(ORDER, key=lambda q: lum(STYLE[q][0])))}   # lighter colour -> higher zorder
    LWH = 2.0 * plt.rcParams['lines.linewidth']      # RANS 5M: heavier line in all panels
    out = ['window means of eta-bar (x/D 2.5-7, 7-15, 15-20):']
    for r in ORDER:
        c, ls = STYLE[r]
        lw = LWH if r == 'RANS 5M' else plt.rcParams['lines.linewidth']
        x, y, e = rans_points(r) if r in RANS else plate_points(r)
        xc, cl_, mp_ = lines(x, y, e)
        _, y15_ = line15(x, y, e)
        xb, lat = lateral(r)
        s = np.isfinite(lat) & (xb > 2.36) & (xb <= XMAX)
        A_LAT.plot(xb[s], lat[s], color=c, ls=ls, lw=lw, zorder=zo[r], label=LABEL.get(r, r))
        m = np.isfinite(cl_) & (xc > 2.36) & (xc <= XMAX)
        A_CL.plot(xc[m], cl_[m], color=c, ls=ls, lw=lw, zorder=zo[r])
        m = np.isfinite(y15_) & (xc > 2.36) & (xc <= XMAX)
        A_15.plot(xc[m], y15_[m], color=c, ls=ls, lw=lw, zorder=zo[r])
        m = np.isfinite(mp_) & (xc > 2.36) & (xc <= XMAX)
        A_MID.plot(xc[m], mp_[m], color=c, ls=ls, lw=lw, zorder=zo[r])
        mid[r] = (xc, mp_)
        curves[r] = dict(x=xc, cl=cl_, y15=y15_, mid=mp_, xb=xb, lat=lat)
        out.append(f'{r:10s} ' + ' '.join(f'{v:.3f}' for v in window_means(xb, lat))
                   + '   centreline x/D 10/20: ' + ' '.join(f'{at(xc, cl_, q):.3f}' for q in (10, 20))
                   + '   mid-pitch x/D 10/20: ' + ' '.join(f'{at(xc, mp_, q):.3f}' for q in (10, 20)))
    out.append('exp id727  ' + ' '.join(f'{v:.3f}' for v in window_means(xe, ee))
               + '   centreline x/D 10/20: ' + ' '.join(f'{at(exp_lines[0], exp_lines[1], q):.3f}' for q in (10, 20))
               + '   mid-pitch x/D 10/20: ' + ' '.join(f'{at(exp_lines[0], exp_lines[2], q):.3f}' for q in (10, 20)))
    print('\n'.join(out))
    kw = dict(marker='o', ls='none', color='k', mfc='none', ms=3.5, label='experiment, low FST')
    kw_hi = dict(kw, marker='s', label='experiment, high FST')
    s = (xe >= 2.2) & (xe <= XMAX) & np.isfinite(ee)
    A_LAT.plot(xe[s][::8], ee[s][::8], zorder=2, **kw)
    s = (xe >= 2.2) & (xe <= XMAX) & np.isfinite(ee_hi)
    A_LAT.plot(xe[s][::8], ee_hi[s][::8], zorder=2, **kw_hi)
    for ax, i in ((A_CL, 1), (A_15, 3), (A_MID, 2)):
        for ln_, k_ in ((exp_lines + (y15_lo,), kw), ((xl_hi, cl_hi, mp_hi, y15_hi), kw_hi)):
            xx, vv = ln_[0], ln_[i]
            m = np.isfinite(vv) & (xx >= 2.2) & (xx <= XMAX)
            ax.plot(xx[m][::8], vv[m][::8], zorder=2, **k_)     # every 0.8 D (panels b-d: half the earlier density)
    # gamma_mid(x) of the 193M on a secondary axis of panel (c)
    G = GV.load_z010('c193b')['gamma']                         # (x, y), high-pass v-stress detector, policy threshold
    jm = np.where(np.abs(GV.YG) >= 2.81 - 1e-9)[0]
    gmid = G[:, jm].mean(1)
    xg = GV.XG
    Go = GX.load_z010('c193b')['gamma'][0]                     # old |du/dt| detector, printed comparison only
    gmid_old = Go[:, jm].mean(1)
    xg_old = GX.XG
    ok = xg <= XMAX + 1e-9
    ax2 = A_MID.twinx()
    ax2.plot(xg[ok], gmid[ok], color='0.5', ls='--', lw=plt.rcParams['lines.linewidth'], label='193M DNS')
    # 20M LES: same detector, same band and Otsu threshold (policy_logth: the 193M intermittent-band threshold applied to both runs), z010 of c20bw b006
    gles = GV.load_z010('c20bw')['gamma'][:, jm].mean(1)
    thr_les = GV.policy_logth('c20bw')
    ax2.plot(xg[ok], gles[ok], color=STYLE['20M LES'][0], ls=(0, (4, 1.2, 1, 1.2)), lw=plt.rcParams['lines.linewidth'], label='20M LES')
    print('gamma_mid x/D 10 15 20: 20M LES ' + ' '.join(f'{np.interp(q, xg, gles):.3f}' for q in (10, 15, 20)) + ' | 193M DNS '
          + ' '.join(f'{np.interp(q, xg, gmid):.3f}' for q in (10, 15, 20)) + f' | threshold log10 d = {thr_les:.3f} (d = {10 ** thr_les:.3g} U^2), 193M {GV.policy_logth("c193b"):.3f}')
    fr_ = GV.load('c193b', 'z010')['frac'][1]
    lt_ = GV.policy_logth('c193b')
    gb_ = [GV.gamma_at(fr_, lt_ + np.log10(f))[:, jm].mean(1) for f in GV.FAC]      # threshold x0.5 (upper), x2 (lower)
    ax2.fill_between(xg[ok], gb_[1][ok], gb_[0][ok], color='0.5', alpha=0.25, lw=0)
    for ge_ in gb_:
        ax2.plot(xg[ok], ge_[ok], color='0.5', lw=0.5, alpha=0.8)
    ax2.text(0.14 if layout != 'row4' else 0.05, 0.97 if layout != 'row4' else 0.84, 'band: threshold\nhalved / doubled', transform=ax2.transAxes,
             fontsize=FS - 1 if layout == '2x2' else FS, ha='left', va='top', color='0.3')
    print('gamma_mid at threshold x0.5 / x2, x/D 5 10 15 20: ' + ' | '.join(
        f'{np.interp(q, xg, gb_[0]):.3f} / {np.interp(q, xg, gb_[1]):.3f}' for q in (5, 10, 15, 20)))
    ax2.set_ylim(0, 1)
    ax2.set_ylabel(r'$\gamma_{mid}$', color='0.35')
    ax2.legend(loc='upper left', bbox_to_anchor=(0.0, 0.79), frameon=True, facecolor='white', framealpha=0.5, fontsize=FS - 1, handlelength=2.2, labelspacing=0.2,
               borderaxespad=0.2, handletextpad=0.4)
    ax2.tick_params(axis='y', colors='0.35')
    ax2.grid(False)
    # numbers for the report
    xr, er = mid['193M']
    print('193M mid-pitch eta and gamma_mid (window +-0.26 D):')
    for q in (5, 10, 15, 20):
        mm = np.abs(xr - q) < 0.26
        print(f'  x/D {q}: eta_mid {np.nanmean(er[mm]):.4f}  gamma_mid {gmid[np.abs(xg - q) < 0.26].mean():.3f} (old {gmid_old[np.abs(xg_old - q) < 0.26].mean():.3f})  exp {np.nanmean(exp_lines[2][np.abs(exp_lines[0] - q) < 0.26]):.4f}')
    xi = np.interp(xr, xg[ok], gmid[ok])
    sel = (xi > 0.8) & (xr <= XMAX) & np.isfinite(er)
    ex_i = np.interp(xr, exp_lines[0][np.isfinite(exp_lines[2])], exp_lines[2][np.isfinite(exp_lines[2])])
    if sel.any():
        diff = er[sel] - ex_i[sel]
        print(f'gamma_mid > 0.8 from x/D {xr[sel].min():.1f} to {xr[sel].max():.1f}: 3DNS minus experiment mid-pitch eta mean {diff.mean():.4f} (min {diff.min():.4f}, max {diff.max():.4f}); 3DNS {er[sel].mean():.4f}, exp {ex_i[sel].mean():.4f}')
    else:
        print('gamma_mid never above 0.8 at x/D <= 20')
    ls_ = np.where(gmid[ok] > 0.8)[0]
    print('gamma_mid first > 0.8 at x/D', xg[ok][ls_[0]] if len(ls_) else None)
    lo_ = np.where(gmid_old[xg_old <= XMAX + 1e-9] > 0.8)[0]
    print('  old |du/dt| detector: first > 0.8 at x/D', xg_old[lo_[0]] if len(lo_) else None)
    A_LAT.set_ylim(0, 0.45)
    A_CL.set_ylim(0.0, 0.9)         # lower limit lowered from 0.2 to make room for the body-size legend
    A_15.set_ylim(0, Y15_MAX)
    A_MID.set_ylim(0, 0.11)          # raised from 0.06: the high-FST experiment reaches 0.10 at x/D 20
    A_MID.set_xlim(0, XMAX)
    for ax, lab, yl in zip(axs, '(a) (b) (c) (d)'.split(), (r'$\bar{\eta}$', r'$\eta$ (centreline)', r'$\eta$ ($y/D=\pm1.5$)', r'$\eta$ (mid-pitch)')):
        ax.set_ylabel(yl)
        if layout == '2x2':
            ax.text(0.02, 0.93, lab, transform=ax.transAxes, va='top', ha='left')
        elif layout == 'row4' and lab == '(b)':        # row of four: the top-left corner of (b) holds data
            ax.text(0.05, 0.05, lab, transform=ax.transAxes, va='bottom', ha='left')
        else:
            ax.text(0.05, 0.95, lab, transform=ax.transAxes, va='top', ha='left')
    for ax in axs[-2:] if layout != 'row4' else axs:
        ax.set_xlabel(r'$x/D$')
    if layout == 'row4':
        for ax in axs:
            ax.set_xticks([0, 5, 10, 15, 20])
    if layout == '2x2':
        fig.legend(*A_LAT.get_legend_handles_labels(), loc='upper center', frameon=False, ncol=4, fontsize=FS - 1,
                   handlelength=1.5, columnspacing=0.8, bbox_to_anchor=(0.5, 1.0))     # above the panels: eight entries would cover the data
        fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.9))
    else:                                                                              # one-line legend, eight entries
        fig.legend(*A_LAT.get_legend_handles_labels(), loc='upper center', frameon=False, ncol=8, fontsize=FS if layout == 'row4' else FS - 1,
                   handlelength=1.3, columnspacing=0.7, handletextpad=0.3, borderaxespad=0.1)
        fig.tight_layout(pad=0.3, w_pad=0.5, h_pad=0.6, rect=(0, 0, 1, 0.92 if layout == 'row4' else 0.94))
    fig.savefig(out_pdf)
    fig.savefig(PREVIEW if out_pdf == OUT else out_pdf.replace('.pdf', '.png'), dpi=200)      # PNG previews never go into figures/
    print('layout', layout, 'size in', fig.get_size_inches())
    write_table(curves, exp_lines, y15_lo, xl_hi, cl_hi, mp_hi, y15_hi, ee, ee_hi, xe)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--layout', choices=sorted(LAYOUTS), default='2x2low',
                    help="'2x2low' (default) writes figures/fig_eta_x.pdf; '2x2' and 'row4' write alternatives to the scratchpad variants folder")
    main(ap.parse_args().layout)
