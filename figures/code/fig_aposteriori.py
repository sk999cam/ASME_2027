"""A posteriori tests: corrected RANS 50M runs against the 193M b010 (paper Fig. F20 and Table T2, Results 4.3).

Usage: python3 fig_aposteriori.py     (writes figures/fig_aposteriori.pdf and figures/code/data/aposteriori_table.txt)

Panels
  (a) laterally averaged eta-bar, (b) mid-pitch eta, both against x/D 0-20; (c) lateral profile of eta
  against |y/D|, plate points averaged over x/D 10-20 (was 15-20). The centreline panel is not drawn (the table still lists it).
  Colour: 193M DNS black, RANS 50M base blue (#0072B2); the other runs keep their colours.
  The curves use the functions and caches of fig_eta_x.py, so the 193M b010 and the baseline RANS curves are identical
  to that figure (centreline |y/D| < 0.1, mid-pitch ||y/D| - 2.91| < 0.1, bins of 0.1 D in x; eta-bar over one pitch).
  Panel (d): the provided STAR profile files (compare/*_eta_profile_15_20.npz) where the run is in one; otherwise the same
  definition from wall_plate.csv (plain mean of the plate faces per 0.1 D bin of |y/D|, YB of prt_sweep_eta.py). The 193M
  profile is computed from the plate-vertex cache of fig_eta_x (batch b010, same bins) and checked against the STAR file.

Adding a run: one entry in RUNS (key, folder, colour, line style, label, what it changes, profile file or None, in figure).
Runs not finished (A, gamma = 1) are absent; P1 (Pr_t 0.4 in the film) is finished (iteration 141521).
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functions import set_mpl_params  # noqa: E402
import fig_eta_x as FX  # noqa: E402

REPO = FX.REPO
STAR = REPO + '/starccm/rans_50M_Lm25b_BR15_FST_ZPG_p0dns'
OKABE_ITO = FX.OKABE_ITO
OUT = '/home/sk999/Documents/ASME_2027/figures/fig_aposteriori.pdf'
TABLE = '/home/sk999/Documents/ASME_2027/figures/code/data/aposteriori_table.txt'
XMAX = FX.XMAX
YB = np.linspace(0.0, 2.91, 30)
YC = 0.5 * (YB[1:] + YB[:-1])
QS = (5, 10, 15, 20)

DRAW_RUN_A = False     # run A is in the table only (owner 2026-11-28: A, B, C are not drawn); True draws it (#F0E442, solid)
WALL_STATS = ('base', 'A', 'B', 'C')     # runs for which the table lists the minimum eta / T max on the plate

# (key, folder suffix, colour, line style, label, what the run changes, profile npz suffix/label or None, in figure)
RUNS = [
    ('base', '', '#0072B2', '-', r'RANS 50M, SST, $\Pr_t$ 0.9 (base)', 'none (baseline)',
     ('substB', 'SST, Pr_t 0.9'), True),
    ('pr04', '_prt04', '#56B4E9', '--', r'$\Pr_t$ 0.4', 'Pr_t 0.4, whole domain',
     ('substB', 'SST, Pr_t 0.4'), True),
    ('pr05', '_prt05', '#F0E442', '--', r'$\Pr_t$ 0.5', 'Pr_t 0.5, whole domain',
     ('substB', 'SST, Pr_t 0.5'), False),
    ('pr03', '_prt03', '#F0E442', ':', r'$\Pr_t$ 0.3', 'Pr_t 0.3, whole domain',
     ('substB', 'SST, Pr_t 0.3'), False),
    ('qcr', '_qcr', '#D55E00', '-.', 'QCR', 'stress relation (QCR 2000)',
     ('substB', 'SST + QCR, Pr_t 0.9'), False),
    ('qcr04', '_qcr_prt04', '#CC79A7', ':', r'QCR, $\Pr_t$ 0.4', 'QCR and Pr_t 0.4, whole domain', None, True),
    ('C', '_substC', '#D55E00', '--', 'run C (50M ILES heat flux)',
     '50M ILES heat flux imposed, all regions',
     ('substB', 'SST + 3DNS heat flux (run C)'), False),
    ('B', '_substB', '#0072B2', '-', 'run B (50M ILES stresses and heat flux)',
     '50M ILES stresses and heat flux imposed, all regions',
     ('substB', 'SST + 3DNS stresses and heat flux (run B)'), False),
    ('P2', '_substCfilm', '#009E73', (0, (3, 1, 1, 1, 1, 1)), 'resolved heat flux in the film', '50M ILES heat flux imposed, x/D 3-25 only',   # colour/style not #E69F00 '-.': that is the 20M LES (paper-wide)
     ('substCfilm', 'SST + 3DNS heat flux x/D 3-25 (P2)'), True),
    ('A', '_substA', '#F0E442', '-', 'run A (50M ILES stresses)', '50M ILES stresses imposed, all regions, SST heat flux',
     ('substA', 'SST heat flux + 3DNS stresses (run A)'), DRAW_RUN_A),
    # prepared, inactive until the run folder holds post_run1/wall_plate.csv and convergence/convergence.md
    ('P1', '_prtfilm', '#D55E00', (0, (8, 2)), r'$\Pr_t$ 0.4 in the film', 'Pr_t 0.4 in the film only (x/D >= 3), 0.9 upstream and in the hole',
     ('prtfilm', 'SST, film Pr_t 0.4 (P1)'), True),
    # table only (not drawn): Pr_t 0.4 near the hole, QCR with it, and the intermittency set to 1 behind the hole (g1F, windows file compare/g1F_eta_windows_x20.txt)
    ('prtloc', '_prtlocal', '#E69F00', '--', r'$\Pr_t$ 0.4 near the hole', 'Pr_t 0.4, x/D < 7.5 (local field)', None, False),
    ('qcrloc', '_qcr_prtlocal', '#CC79A7', '--', r'QCR, $\Pr_t$ 0.4 near the hole', 'QCR and Pr_t 0.4, x/D < 7.5 (local field)', None, False),
    ('g1F', '_g1F', '#D55E00', '-', r'$\gamma=1$ behind the hole', 'intermittency gamma = 1 above the plate, x > 0, z > 0', None, False),
    # published heat-flux models on the RANS 5M mesh (BR 1.5 runs of fig_generalisability.py; absolute folder; colours and styles as there; GGDH = case _m3)
    ('hf1_5M', REPO + '/starccm/rans_5M_Lm25_BR15_FST_ZPG_p0dns_hf1', '#D55E00', '-.', 'HF.1 (5M)', 'RANS 5M: HF.1 heat-flux model (Sandberg et al. 2018)', None, True),
    ('ggdh_5M', REPO + '/starccm/rans_5M_Lm25_BR15_FST_ZPG_p0dns_m3', '#009E73', (0, (3, 1, 1, 1, 1, 1)), 'GGDH (5M)', 'RANS 5M: GGDH heat-flux model (Daly and Harlow 1970)', None, True),
]
FIVE_M = ('hf1_5M', 'ggdh_5M')            # RANS 5M runs: not on the 50M base, no convergence.md, no recovered share against the 50M base
MARK = {'hf1_5M': 's', 'ggdh_5M': '^'}    # markers as in fig_generalisability.py (they separate GGDH from run P2, which has the same colour and dash pattern)
# row order of the table (the paper's Table 2); keys not listed are appended
TABLE_ORDER = ['base', 'pr05', 'pr04', 'pr03', 'prtloc', 'P1', 'g1F', 'qcr', 'qcr04', 'qcrloc', 'C', 'P2', 'B', 'A', 'hf1_5M', 'ggdh_5M']
LABELS = {'base': 'SST, Pr_t 0.9 (base)', 'pr05': 'Pr_t 0.5', 'pr04': 'Pr_t 0.4', 'pr03': 'Pr_t 0.3', 'prtloc': 'Pr_t 0.4 near the hole',
          'P1': 'Pr_t 0.4 in the film', 'g1F': 'intermittency 1 behind the hole', 'qcr': 'QCR', 'qcr04': 'QCR, Pr_t 0.4',
          'qcrloc': 'QCR, Pr_t 0.4 near the hole', 'C': 'resolved heat flux', 'P2': 'resolved heat flux in the film',
          'B': 'resolved stresses and heat flux', 'A': 'resolved stresses',
          'hf1_5M': 'HF.1 heat-flux model, RANS 5M', 'ggdh_5M': 'GGDH heat-flux model, RANS 5M'}
# regions and stations of every quoted number (owner decision 2026-11-30)
REGIONS = ((4, 10), (10, 20), (4, 20))
ST = (5, 10, 20)
PROF_WIN = (10, 20)    # panel (c) and the lateral-profile columns
NOTES = {'A': 'imposes 50M ILES inputs (C50b b006); BR 1.420; T up to 302.2 K, mid-pitch eta negative at x/D 20; approach layer changed',
         'B': 'imposes 50M ILES inputs (C50b b006); BR 1.416; T up to 303.6 K outside x/D 0-20; approach layer changed',
         'C': 'imposes 50M ILES inputs (C50b b006)',
         'P2': 'imposes 50M ILES inputs (C50b b006)',
         'P1': 'Pr_t 0.9 to 0.4 by tanh centred at x/D 2.75 (0.401 at x/D 3); p0dns, no QCR',
         'hf1_5M': 'RANS 5M (rans_5M_Lm25_BR15_FST_ZPG_p0dns_hf1), not RANS 50M; BR 1.500; same BR 1.5 run as fig_generalisability.py',
         'ggdh_5M': 'RANS 5M (rans_5M_Lm25_BR15_FST_ZPG_p0dns_m3), not RANS 50M; BR 1.500; same BR 1.5 run as fig_generalisability.py'}
def folder(r):
    return r[1] if r[1].startswith('/') else STAR + r[1]


RUNS = [r for r in RUNS if os.path.exists(folder(r) + '/post_run1/wall_plate.csv')
        and (r[0] in FIVE_M or os.path.exists(folder(r) + '/convergence/convergence.md'))]
REF_NAME = '193M DNS'


def plate(r):
    w = FX.read_csv(folder(r) + '/post_run1/wall_plate.csv')
    return w['X'] / FX.D, w['Y'] / FX.D, FX.eta_of(w['Temperature'])


def profile_uniform(x, y, e, win=PROF_WIN):
    """Lateral profile, x-uniform: per bin of |y/D| the plate points are first averaged in 0.1 D bins of x, empty x bins are filled by linear
    interpolation (no extrapolation), and the bin means are averaged. The plain mean of the faces (profile_plain) weights x by the local density of
    faces or vertices (finer upstream; RANS wall cells coarser downstream, DNS vertices finer near the hole), which raises a profile that falls with x."""
    s = (x >= win[0]) & (x <= win[1]) & np.isfinite(e)
    xe = np.arange(win[0], win[1] + 1e-6, 0.1)
    xc = 0.5 * (xe[1:] + xe[:-1])
    ya = np.abs(y)
    out = np.full(len(YB) - 1, np.nan)
    for i in range(len(YB) - 1):
        m = s & (ya >= YB[i]) & (ya < YB[i + 1])
        k = np.digitize(x[m], xe) - 1
        v = np.array([np.nanmean(e[m][k == j]) if np.any(k == j) else np.nan for j in range(len(xc))])
        if np.isfinite(v).any():
            out[i] = np.nanmean(fill(xc, v))
    return out


def profile_plain(x, y, e, win=PROF_WIN):
    s = (x >= win[0]) & (x <= win[1]) & np.isfinite(e)
    k = np.digitize(np.abs(y[s]), YB) - 1
    return np.array([np.nanmean(e[s][k == i]) if np.any(k == i) else np.nan for i in range(len(YB) - 1)])


def profile_file(spec):
    suf, lab = spec
    z = np.load(f'{STAR}_{suf}/compare/{suf}_eta_profile_15_20.npz', allow_pickle=True)
    i = list(z['labels']).index(lab)
    return z['y_over_D'], z['eta'][i]


def wall_stats(x, y, e):
    """Plate faces of wall_plate.csv: T max (T = T0,fs - eta (T0,fs - T0,c)), minimum eta and its position, over the whole plate and
    over x/D 4-20; share of the faces of x/D 4-20 with eta < 0 (count of faces, not area weighted: face areas are not in the file)."""
    ok = np.isfinite(e)
    w = ok & (x >= 4) & (x <= 20)
    out = {}
    for tag, s in (('all', ok), ('4-20', w)):
        i = np.where(s)[0][np.argmin(e[s])]
        out[tag] = dict(tmax=FX.T0_FS - e[i] * (FX.T0_FS - FX.T0_C), emin=e[i], x=x[i], y=y[i])
    out['neg'] = np.mean(e[w] < 0)
    out['nface'] = int(w.sum())
    return out


def convergence(r):
    if r[0] in FIVE_M:
        return None       # the RANS 5M runs carry no convergence.md; BR 1.500 from generalisability_table.txt
    t = open(folder(r) + '/convergence/convergence.md').read()
    it = int(re.search(r'at iteration (\d+)', t).group(1))
    res = [(m.group(1), float(m.group(2))) for m in re.finditer(r'^\| (\S+) \| ([0-9.e+-]+) \| [0-9.]+ \| [+-][0-9.]+ \|', t, re.M)]
    br = float(re.search(r'^\| BR \| ([0-9.]+)', t, re.M).group(1))
    mx = max(res, key=lambda p: p[1])
    return it, mx, br


def wmean(x, e, a, b):
    """mean of the finite eta-bar bins at a <= x <= b (both ends included, as FX.window_means)"""
    return float(np.nanmean(e[(x >= a) & (x <= b)]))


EMPTY = {}     # (run, line) -> (empty bins in x/D 4-20, bins in x/D 4-20, empty bins in x/D 10-20, bins in x/D 10-20, region edges covered)


def fill(x, e):
    """Empty (NaN) 0.1 D bins filled by linear interpolation in x between the first and last finite bin (no extrapolation: bins outside stay NaN)."""
    ok = np.isfinite(e)
    out = np.full(len(e), np.nan)
    if ok.any():
        m = (x >= x[ok].min()) & (x <= x[ok].max())
        out[m] = np.interp(x[m], x[ok], e[ok])
    return out


def count_empty(tag, line, x, e):
    m4 = (x >= 4) & (x <= 20)
    m10 = (x >= 10) & (x <= 20)
    f = fill(x, e)
    cov = bool(np.all(np.isfinite(f[m4])))
    EMPTY[(tag, line)] = (int((~np.isfinite(e[m4])).sum()), int(m4.sum()), int((~np.isfinite(e[m10])).sum()), int(m10.sum()), cov)


def quantities(xb, lat, xc, cl, mp, tag=None):
    d = {'bar': FX.window_means(xb, lat)}                          # OLD windows 2.5-7, 7-15, 15-20 (finite-bin means, as before)
    d['cl'] = [FX.at(xc, cl, q) for q in QS]                       # OLD stations 5, 10, 15, 20
    d['mp'] = [FX.at(xc, mp, q) for q in QS]
    latf, clf, mpf = fill(xb, lat), fill(xc, cl), fill(xc, mp)     # empty bins filled by linear interpolation in x (owner 2026-11-30)
    d['nbar'] = [wmean(xb, latf, a, b) for a, b in REGIONS]        # NEW regions 4-10, 10-20, 4-20
    d['ncl'] = [FX.at(xc, clf, q) for q in ST]                     # NEW stations 5, 10, 20
    d['nmp'] = [FX.at(xc, mpf, q) for q in ST]
    d['fbar'] = [wmean(xb, lat, a, b) for a, b in REGIONS]         # audit: finite-bin means (the first version of this table)
    d['fcl'] = [FX.at(xc, cl, q) for q in ST]
    d['fmp'] = [FX.at(xc, mp, q) for q in ST]
    if tag:
        for nm, xx, ee in (('span', xb, lat), ('centre', xc, cl), ('midpitch', xc, mp)):
            count_empty(tag, nm, xx, ee)
    return d


def main():
    # Drawn at the printed size for full text width (7.5 in; figure* with width=\textwidth, scale 1); body text 10 pt.
    set_mpl_params(10 / 22, grid_on=True)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    fig, axs = plt.subplots(1, 3, figsize=(7.5, 2.4))   # centreline panel dropped (audit 2026-11-27); the table still holds the centreline values
    ax_bar, ax_mp, ax_pr = axs
    data = {}

    # reference 193M b010 (identical to fig_eta_x)
    x, y, e = FX.plate_points('193M')
    xc, cl, mp = FX.lines(x, y, e)
    xb, lat = FX.lateral('193M')
    ref = quantities(xb, lat, xc, cl, mp, '193M DNS')
    ref_prof = profile_uniform(x, y, e)
    ref_prof_old = profile_plain(x, y, e, (15, 20))
    zf = np.load(STAR + '_substB/compare/substB_eta_profile_15_20.npz', allow_pickle=True)
    ref_file = zf['eta'][list(zf['labels']).index('193M 3DNS (C193b b010)')]
    print('193M profile 15-20, max |computed - STAR file|: %.2e' % np.nanmax(np.abs(ref_prof_old - ref_file)))

    # lighter colours on top of darker ones: zorder by relative luminance of the colour (reference black is zorder 1)
    LES_COL = FX.STYLE['20M LES'][0]
    order = sorted([r[0] for r in RUNS if r[7]] + ['LES'], key=lambda k: FX.lum(LES_COL if k == 'LES' else [r for r in RUNS if r[0] == k][0][2]))
    ZO = {k: 3 + i for i, k in enumerate(order)}

    def draw(xb_, lat_, xc_, cl_, mp_, prof, marker=None, **kw):
        s = np.isfinite(lat_) & (xb_ > 2.36) & (xb_ <= XMAX)
        mk = (lambda n: dict(marker=marker, ms=3.5, markevery=(n // 2, n))) if marker else (lambda n: {})
        ax_bar.plot(xb_[s], lat_[s], **mk(25), **kw)
        m = np.isfinite(mp_) & (xc_ > 2.36) & (xc_ <= XMAX)
        ax_mp.plot(xc_[m], mp_[m], **mk(25), **kw)
        ax_pr.plot(YC, prof, **mk(4), **kw)

    # RANS runs
    for r in RUNS:
        key, _, col, ls, lab, _, pspec, infig = r
        x, y, e = plate(r)
        xc, cl, mp = FX.lines(x, y, e)
        xb, lat = FX.lateral_mean(x * FX.D, y * FX.D, e, np.arange(-2 * FX.D, 25.5 * FX.D, 0.1 * FX.D))
        xb = xb / FX.D
        prof_plain = profile_plain(x, y, e, (15, 20))       # OLD profile window 15-20
        if pspec:
            yy, prof_old = profile_file(pspec)
            note = 'STAR file; max |file - plain mean| %.1e' % np.nanmax(np.abs(prof_old - prof_plain))
        else:
            prof_old, note = prof_plain, 'computed from wall_plate.csv (no STAR profile file)'
        prof = profile_uniform(x, y, e)                      # NEW profile window 10-20 (panel c), x-uniform, gaps filled
        print(f'{key:6s} profile: {note}')
        data[key] = dict(quantities(xb, lat, xc, cl, mp, key), prof=prof, prof_old=prof_old, conv=convergence(r), note=note)
        if key in WALL_STATS:
            data[key]['wall'] = wall_stats(x, y, e)
        if infig:
            draw(xb, lat, xc, cl, mp, prof, marker=MARK.get(key), color=col, ls=ls, label=lab, zorder=ZO[key])

    # 20M LES (resolution ladder, owner 2026-11-27): same definitions and caches as fig_eta_x ('20M LES', batch b006, plate-vertex cache);
    # style of fig_eta_x ('#E69F00', dash-dot), which is also the style of run P2 in this figure (clash, kept as ruled).
    LES_KEY = '20M LES'
    x, y, e = FX.plate_points(LES_KEY)
    xc, cl, mp = FX.lines(x, y, e)
    xb, lat = FX.lateral(LES_KEY)
    les_prof = profile_uniform(x, y, e)
    data['LES'] = dict(quantities(xb, lat, xc, cl, mp, 'LES 20M'), prof=les_prof, prof_old=profile_plain(x, y, e, (15, 20)))
    lc, ls_ = FX.STYLE[LES_KEY]
    draw(xb, lat, xc, cl, mp, les_prof, color=lc, ls=ls_, label=LES_KEY, zorder=ZO['LES'])

    # reference drawn last, thick black
    xb, lat = FX.lateral('193M')
    xc, cl, mp = FX.lines(*FX.plate_points('193M'))
    kw = dict(color='k', ls='-', lw=2.5 * plt.rcParams['lines.linewidth'], label='193M DNS', zorder=1)
    draw(xb, lat, xc, cl, mp, ref_prof, **kw)

    # experiment id727, as fig_eta_x draws it (markers only); lateral profile from the same map, z folded onto |y|
    xe = np.loadtxt(FX.EXP + 'x_D.txt')[0]
    ee = np.nanmean(np.loadtxt(FX.EXP + FX.EXP_FILE), axis=0)
    ex, ey, ev = FX.exp_points()
    exl = FX.lines(ex, ey, ev)
    mk = dict(marker='o', ls='none', color='k', mfc='none', ms=3.5, label='experiment')
    s = (xe >= 2.2) & (xe <= XMAX) & np.isfinite(ee)
    ax_bar.plot(xe[s][::8], ee[s][::8], **mk)
    for ax, i in ((ax_mp, 2),):
        m = np.isfinite(exl[i]) & (exl[0] >= 2.2) & (exl[0] <= XMAX)
        ax.plot(exl[0][m][::4], exl[i][m][::4], **mk)
    exp_prof = profile_uniform(ex, ey, ev)
    ax_pr.plot(YC, exp_prof, **mk)
    exp = {'bar': FX.window_means(xe, ee), 'cl': [FX.at(exl[0], exl[1], q) for q in QS],
           'mp': [FX.at(exl[0], exl[2], q) for q in QS]}
    exp.update(quantities(xe, ee, exl[0], exl[1], exl[2], 'exp id727'))     # experiment lines go through the same fill (no empty bins expected)
    exp['bar'], exp['cl'], exp['mp'] = FX.window_means(xe, ee), [FX.at(exl[0], exl[1], q) for q in QS], [FX.at(exl[0], exl[2], q) for q in QS]

    ax_bar.set_ylim(0, 0.45)
    ax_pr.set_ylim(bottom=0)
    ax_mp.set_ylim(0, 0.06)
    for ax in (ax_bar, ax_mp):
        ax.set_xlim(0, XMAX)
        ax.set_xlabel(r'$x/D$')
    ax_pr.set_xlim(0, 2.91)
    ax_pr.set_xlabel(r'$|y/D|$')
    for ax, lab, yl in zip(axs, '(a) (b) (c)'.split(),
                           (r'$\bar{\eta}$', r'$\eta$ (mid-pitch)', r'$\eta$ ($x/D$ 10--20)')):
        ax.set_ylabel(yl)
        ax.text(0.0, 1.02, lab, transform=ax.transAxes, va='bottom', ha='left')
    h, l = ax_bar.get_legend_handles_labels()
    o = sorted(range(len(l)), key=lambda i: (l[i] != '193M DNS', l[i] != 'experiment', i))
    h, l = [h[i] for i in o], [l[i] for i in o]
    fig.tight_layout(pad=0.3, rect=(0, 0.2, 1, 1))
    fig.legend(h, l, loc='lower center', ncol=4, frameon=False, handlelength=2.0, columnspacing=0.8, labelspacing=0.25,
               fontsize=plt.rcParams['font.size'] - 1, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(OUT)

    ref['prof_old'] = ref_prof_old
    write_table(ref, ref_prof, data, exp)


def write_table(ref, ref_prof, data, exp):
    f = lambda v: f'{v:.3f}'
    L = ['Table T2: a posteriori runs, RANS 50M against the 193M DNS (fig_aposteriori.py; rebuilt 2026-11-30 on the regions and stations of the owner decision)',
         'DEFINITIONS (NEW columns)',
         ' eta = (T0,fs - T_w)/(T0,fs - T0,c).',
         ' etab(a-b) = span-averaged effectiveness over x/D a-b: plain mean of the 0.1 D bins (x/D a <= x <= b, both ends included) of the',
         '   spanwise-weighted lateral mean (bl_post.lateral_mean; 193M DNS and 20M LES: eta_lateral.txt of the stat3 batch; experiment: span mean of the map).',
         '   Regions: 4-10, 10-20, 4-20. Nothing beyond x/D 20.',
         ' cl(s), mp(s) = centreline (|y/D| < 0.1) and mid-pitch (||y/D| - 2.91| < 0.1) eta at station s = 5, 10, 20: bins of 0.1 D in x; s = 5, 10 = mean of the',
         '   bins within +-0.26 D, s = 20 = bins 19.5-20.0 (fig_eta_x.at).',
         ' rec(4-20) = recovered share of the 193M DNS deficit in span-averaged eta over x/D 4-20 = 1 - [sum of (193M - run) over the windows 4-10 and 10-20] /',
         '   [sum of (193M - base) over the same windows] = same definition as the old rec(7-20), windows 7-15 and 15-20 replaced by 4-10 and 10-20. base = RANS 50M SST Pr_t 0.9.',
         '   rec(4-20 single) = the same ratio with the single window 4-20 instead of the two windows (listed for audit only; not the owner definition).',
         ' Lateral profile (panel c) = per 0.1 D bin of |y/D| over x/D 10-20 (was 15-20): plate points averaged in 0.1 D bins of x, empty x bins filled by linear',
         '   interpolation, bins averaged (x-uniform; the plain face mean of the old 15-20 profile weights x by the local density of faces/vertices and was higher by',
         '   up to 0.015-0.025 near the centreline over 10-20); max|run - 193M| over the 29 bins. OLD profile columns keep the plain face mean over 15-20.',
         ' Difference = run - 193M DNS. 20M LES = C20bW stat3 b006 (fig_eta_x definitions and plate-vertex cache). Experiment = id727, 7-7-7, DR 1.5, BR 1.5, Tu 0.5 % (low FST).',
         ' Iteration and residual from convergence/convergence.md (largest normalised residual of the nine equations); BR from the same file.',
         ' Intermittency-1 run (key g1F): rans_50M_Lm25b_BR15_FST_ZPG_p0dns_g1F, wall_plate.csv processed as the other RANS runs; its compare/g1F_eta_windows_x20.txt',
         '   (old windows only) is reproduced to 3 decimals by the old columns below. Run key gamma1 (folder _gamma1) does not exist and is not used.',
         ' Rows prtloc (Pr_t 0.4 near the hole, _prtlocal) and qcrloc (QCR, Pr_t 0.4 near the hole, _qcr_prtlocal) are new in this file.',
         ' Missing sources: none (no nan cell).',
         ' GAP FILLING (all NEW columns): empty 0.1 D bins of a line (RANS wall cells too coarse downstream) are filled by linear interpolation in x between the',
         '   first and last finite bin before any region mean, station value, recovered share or difference; no extrapolation. A mean over the finite bins only weights',
         '   x/D 4-10 more than 10-20 and biases the RANS high. The finite-bin values are kept in the audit table below. Empty-bin counts per run and line are listed',
         '   at the end of the NEW section. OLD columns are unchanged (finite-bin means).',
         '   Edge: the RANS span line has finite bins beyond x/D 20 (buffer), so its last bin of the region (x/D 19.95) is interpolated between 19.85 and a bin beyond 20;',
         '   the centreline and mid-pitch lines end at x/D 20 (last finite bin 19.85), so their bin 19.95 stays empty (covered = NO): the x/D 20 station is the mean',
         '   of the finite bins 19.55-19.85 (2 of 5 bins empty: 19.65-ish and 19.95), and the 4-20 region means of those lines are not used in any column.',
         '']
    names = {r[0]: r for r in RUNS}
    order = [k for k in TABLE_ORDER if k in names] + [r[0] for r in RUNS if r[0] not in TABLE_ORDER]
    ordered = [names[k] for k in order]
    nhdr = ('run', 'etab4-10', 'etab10-20', 'etab4-20', 'cl5', 'cl10', 'cl20', 'mp5', 'mp10', 'mp20')
    nrow = lambda nm, d, fmt='9.3f': f'{nm:9s} ' + ' '.join(format(v, fmt) for v in d['nbar'] + d['ncl'] + d['nmp'])     # noqa: E731
    L.append('NEW columns: values (eta)')
    L.append(' '.join(f'{h:>9s}' for h in nhdr) + '   description')
    L.append(nrow('193M DNS', ref))
    L.append(nrow('exp id727', exp) + '   experiment (low FST)')
    for r in ordered:
        L.append(nrow(r[0], data[r[0]]) + '   ' + LABELS[r[0]])
    L.append(nrow('LES 20M', data['LES']) + '   20M LES (no correction)')
    L += ['', 'NEW columns: differences from the 193M DNS (run - 193M)']
    L.append(' '.join(f'{h:>9s}' for h in nhdr))
    for nm, d in [(r[0], data[r[0]]) for r in ordered] + [('LES 20M', data['LES'])]:
        v = [a - b for a, b in zip(d['nbar'] + d['ncl'] + d['nmp'], ref['nbar'] + ref['ncl'] + ref['nmp'])]
        L.append(f'{nm:9s} ' + ' '.join(f'{x:+9.3f}' for x in v))
    rcn = lambda d: sum(d['nbar'][i] - data['base']['nbar'][i] for i in (0, 1)) / sum(ref['nbar'][i] - data['base']['nbar'][i] for i in (0, 1))     # noqa: E731
    rcs = lambda d: (d['nbar'][2] - data['base']['nbar'][2]) / (ref['nbar'][2] - data['base']['nbar'][2])     # noqa: E731
    rco = lambda d: ((d['bar'][1] - data['base']['bar'][1]) + (d['bar'][2] - data['base']['bar'][2])) / (
        (ref['bar'][1] - data['base']['bar'][1]) + (ref['bar'][2] - data['base']['bar'][2]))     # noqa: E731
    L += ['', 'NEW column: recovered share of the 193M DNS deficit in span-averaged eta, x/D 4-20 (two windows 4-10 and 10-20), with the OLD x/D 7-20 share beside it',
          f'  {"run":9s} {"rec(4-20)":>10s} {"single":>8s} {"OLD 7-20":>9s}']
    for r in ordered:
        if r[0] == 'base':
            continue
        if r[0] in FIVE_M:
            L.append(f'  {r[0]:9s} {"n/a":>10s}   (RANS 5M run: not on the 50M base, no recovered share)')
            continue
        d = data[r[0]]
        L.append(f'  {r[0]:9s} {100 * rcn(d):8.1f} % {100 * rcs(d):6.1f} % {100 * rco(d):7.1f} %')
    d = data['LES']
    L.append(f'  {"LES 20M":9s} {100 * rcn(d):8.1f} % {100 * rcs(d):6.1f} % {100 * rco(d):7.1f} %  (no correction)')
    L += ['', 'AUDIT: finite-bin values (no gap filling; the first version of the NEW columns)']
    L.append(' '.join(f'{h:>9s}' for h in nhdr))
    fr = lambda nm, d: f'{nm:9s} ' + ' '.join(f'{v:9.3f}' for v in d['fbar'] + d['fcl'] + d['fmp'])     # noqa: E731
    L.append(fr('193M DNS', ref))
    L.append(fr('exp id727', exp))
    for r in ordered:
        L.append(fr(r[0], data[r[0]]))
    L.append(fr('LES 20M', data['LES']))
    L += ['', 'Empty 0.1 D bins per run and line: in x/D 4-20 (of the bins there) | in x/D 10-20 | region 4-20 fully covered by finite bins after the fill',
          f'  {"run":10s} {"line":9s} {"4-20":>9s} {"10-20":>9s} {"covered":>8s}']
    for (tg, ln), (n4, t4, n10, t10, cov) in EMPTY.items():
        L.append(f'  {tg:10s} {ln:9s} {n4:4d}/{t4:<4d} {n10:4d}/{t10:<4d} {"yes" if cov else "NO":>8s}')
    L += ['', 'OLD columns (kept for audit; windows 2.5-7, 7-15, 15-20 and stations 5, 10, 15, 20; superseded by the NEW columns above)', '']
    hdr = ('run', 'bar2.5-7', 'bar7-15', 'bar15-20', 'cl5', 'cl10', 'cl15', 'cl20', 'mp5', 'mp10', 'mp15', 'mp20')
    L.append('OLD values (eta)')
    L.append(' '.join(f'{h:>9s}' for h in hdr))
    def row(name, d):
        return f'{name:9s} ' + ' '.join(f'{v:9.3f}' for v in d['bar'] + d['cl'] + d['mp'])
    L.append(row(REF_NAME[:9], ref))
    L.append(row('exp id727', exp) + '   (7-7-7, DR 1.5, BR 1.5, Tu 0.5 %; fig_eta_x definitions; no iteration/residual)')
    for r in RUNS:
        L.append(row(r[0], data[r[0]]))
    L.append(row('LES 20M', data['LES']) + '   (20M LES C20bW stat3 b006, fig_eta_x definitions and plate-vertex cache; no iteration/residual)')
    L += ['', 'OLD differences from the 193M DNS (run - 193M)']
    L.append(' '.join(f'{h:>9s}' for h in hdr))
    for nm, d in [(r[0], data[r[0]]) for r in ordered] + [('LES 20M', data['LES'])]:
        v = [a - b for a, b in zip(d['bar'] + d['cl'] + d['mp'], ref['bar'] + ref['cl'] + ref['mp'])]
        L.append(f'{nm:9s} ' + ' '.join(f'{x:+9.3f}' for x in v))
    pr = lambda p: np.nanmax(np.abs(p - ref_prof))     # noqa: E731
    pro = lambda p: np.nanmax(np.abs(p - ref['prof_old']))     # noqa: E731
    # OLD recovered share: definition of prt_sweep_eta.deficit_recovered (PLAN RC-24): sum of the two window differences (7-15, 15-20), unweighted
    rc = rco
    L += ['', 'OLD: recovered share of the 193M deficit in eta-bar, x/D 7-20 (sum of the 7-15 and 15-20 window differences), relative to base:']
    L += [f'  {r[0]:9s} {100 * rc(data[r[0]]):5.1f} %' for r in ordered if r[0] != 'base' and r[0] not in FIVE_M] + [f'  {"LES 20M":9s} {100 * rc(data["LES"]):5.1f} % (no correction)']
    L += ['', 'Plate wall temperature and negative eta (wall_plate.csv faces; T = T0,fs - eta (T0,fs - T0,c), T0,fs = %.1f K, T0,c = %.1f K;'
          % (FX.T0_FS, FX.T0_C), 'eta < 0 means a wall above T0,fs). Share = faces of x/D 4-20 with eta < 0 over all faces of x/D 4-20 (face count, not area).',
          f'{"run":9s} {"Tmax all":>9s} {"eta min":>8s} {"x/D":>6s} {"|y|/D":>6s} | {"Tmax 4-20":>9s} {"eta min":>8s} {"x/D":>6s} {"|y|/D":>6s} | {"share eta<0":>11s}  faces']
    for k in WALL_STATS:
        if k in data:
            w = data[k]['wall']
            a, b = w['all'], w['4-20']
            L.append(f'{k:9s} {a["tmax"]:9.1f} {a["emin"]:8.4f} {a["x"]:6.2f} {abs(a["y"]):6.2f} | {b["tmax"]:9.1f} {b["emin"]:8.4f} {b["x"]:6.2f} '
                     f'{abs(b["y"]):6.2f} | {100 * w["neg"]:10.2f} %  {w["nface"]}')
    L += ['', 'Lateral profile (panel c), max |run - 193M| over the 29 bins of |y/D| (eta): NEW x/D 10-20, OLD x/D 15-20', f'  {"run":9s} {"10-20":>6s} {"OLD":>6s}']
    L += [f'  {r[0]:9s} {pr(data[r[0]]["prof"]):6.3f} {pro(data[r[0]]["prof_old"]):6.3f}' for r in ordered] + \
         [f'  {"LES 20M":9s} {pr(data["LES"]["prof"]):6.3f} {pro(data["LES"]["prof_old"]):6.3f}']
    L += ['', 'Convergence and what each run changes',
          f'{"run":9s} {"iteration":>9s} {"max resid.":>10s} {"equation":>13s} {"BR":>7s}  what the run changes']
    for r in ordered:
        if data[r[0]]['conv'] is None:
            L.append(f'{r[0]:9s} {"-":>9s} {"-":>10s} {"-":>13s} {"1.500":>7s}  {r[5]}  | notes: {NOTES.get(r[0], "-")}')
            continue
        it, (eq, rv), br = data[r[0]]['conv']
        L.append(f'{r[0]:9s} {it:9d} {rv:10.2e} {eq:>13s} {br:7.4f}  {r[5]}  | notes: {NOTES.get(r[0], "-")}')
    L += ['', 'Run keys: base = rans_50M_Lm25b_BR15_FST_ZPG_p0dns; pr04/pr05/pr03 = _prt04/_prt05/_prt03; qcr = _qcr; qcr04 = _qcr_prt04;',
          'prtloc = _prtlocal; qcrloc = _qcr_prtlocal; g1F = _g1F (intermittency 1 above the plate behind the hole).',
          'B = _substB (50M ILES stresses and heat flux, C50b b006); P2 = _substCfilm (50M ILES heat flux in regions 5 and 6, x/D 3-25).',
          'C = _substC (50M ILES heat flux, all regions). P1 = _prtfilm (Pr_t 0.4 in the film, x/D >= 3).',
          'A = _substA (50M ILES stresses only, SST heat flux).',
          'hf1_5M = rans_5M_Lm25_BR15_FST_ZPG_p0dns_hf1 (HF.1), ggdh_5M = rans_5M_Lm25_BR15_FST_ZPG_p0dns_m3 (GGDH): RANS 5M mesh, not RANS 50M.',
          'The figure draws base, pr04, qcr04, P2, P1, hf1_5M, ggdh_5M, the 20M LES, the 193M DNS and the experiment only; the other runs are in the table only.', '',
          'Flags']
    L += FLAGS
    os.makedirs(os.path.dirname(TABLE), exist_ok=True)
    with open(TABLE, 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    print('\n'.join(L))


FLAGS = [
    '0. Run A has BR 1.420 (SST base 1.5925): the stresses alone cut the coolant flow by 10.8 %; run A is not at the blowing ratio of the other runs.',
    '1. Runs A, B and P2 impose stresses / heat flux from the 50M ILES (C50b b006), not the 193M DNS; all differences are against the 193M DNS (batch b010).',
    '2. STAR tables (substB_eta_windows_x20.txt etc.) use mid-pitch ||y/D| - 2.91| < 0.15 and centreline |y/D| < 0.1, x/D 5 and 10 windows',
    '   +-0.25; this table follows fig_eta_x (mid-pitch +-0.1, x/D 5, 10, 15 windows +-0.26). Mid-pitch values differ by a few 1e-4 to 1e-3.',
    '3. qcr_prt04/compare/qcr_prt04_eta_windows.txt is an older table: its x/D 20 window differs (baseline centreline 0.4936 against',
    '   0.4969 in the x/D 19.5-20.0 tables). It is not used here; the QCR + Pr_t 0.4 values are recomputed from wall_plate.csv.',
    '4. QCR + Pr_t 0.4 has no STAR profile file; its profile is recomputed from wall_plate.csv with the STAR definition.',
    '5. Run B has BR 1.416 against 1.527 (193M) and 1.59 for the other runs (the stresses cut the discharge at fixed p0).',
    '6. Run B has T up to 303.6 K (cells above T0 at the wall, none in x/D 0-20); its approach layer differs (Re_theta 224 at x/D -2).',
]

if __name__ == '__main__':
    main()
