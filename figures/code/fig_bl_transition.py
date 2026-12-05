#!/usr/bin/env python3
"""DRAFT fig_bl_transition: streamwise development of the boundary-layer state, centreline (y/D 0) and mid-pitch (|y/D| = 3).

Rows: (1) shape factor H, (2) skin-friction coefficient C_f x 10^3, (3) integrated turbulent kinetic energy
int_0^delta99 k/U_inf^2 dz / delta99. Columns: centreline, mid-pitch. x/D -12 to 20 (nothing beyond 20).
Curves: 193M DNS (b010), 20M LES, RANS 50M (primary, fig_bl_transition.pdf); with --all also 50M ILES, 100M DNS, RANS 5M
(fig_bl_transition_all.pdf). Names, colours and line styles: the STYLE table of fig_eta_x.py.
Written to planning/transition_draft/ (draft, not figures/): fig_bl_transition.pdf, fig_bl_transition_all.pdf, bl_transition_table.txt.

Definitions
  3DNS / LES  stat3 means of the plate blocks (batch b006; 193M b010), same pass as _bl_extract.py: Favre U; edge height and
              U_e from the rule of analysis/layer_state/layer_mean.py (|dU/dz| >= 3e-2 of the wall value, + 0.25 mm);
              compressible delta*, theta; H = delta*/theta; C_f = tau_w/(0.5 rho_e U_e^2) from stat3 txz at the wall node.
              delta_99 = first height where U = 0.99 U_e (linear in z). k = 1/2 (R_xx + R_yy + R_zz) Favre, resolved;
              integrated k = int_0^delta99 k dz / (U_inf^2 delta99), trapezoid over the grid levels, linear to delta99.
              Centreline: per x the plate column with the smallest |y| (< 0.1 D); there is no plate wall in the hole exit
              (the hole blocks are not plate blocks), so the line is interrupted there; columns at x/D -1.3 to 2.7 are also
              dropped (hole-lip columns, as in fig_bl_params.py). C_f exactly 0 (no wall stress in the file) is left blank. Mid-pitch: the columns at y/D +3
              and -3 (the same line, periodic) averaged at each x.
  RANS        starccm/<case>/post_run1/bl_summary.csv (H, C_f, Re_theta; edge rule 1e-3 of the wall gradient, not 3e-2) and the
              probes bl_c_xD<n>.csv (y/D 0) and bl_m_xD<n>.csv (y/D 2.91, one side): delta_99 as in bl_summary (U = 0.99 U_e),
              modelled k integrated over the same probe to delta_99. Integer x/D only; the centreline has no probe for x/D -1 to 2.
References (grey): Blasius H = 2.59 and C_f = 0.664/sqrt(Re_x), Re_x = Re_D (x/D - x0/D), Re_D = U_inf D/nu from the RANS 50M
  approach layer (bl_summary, x/D -5), x0 fixed so that 0.664 sqrt(Re_x) equals the median Re_theta of the 193M DNS columns
  at x/D -5 (|y/D| < 3.01); turbulent H = 1.4. No turbulent C_f line: the 3DNS has no leading edge and the turbulent origin
  lies inside the plate, so any Re_x for 0.0576 Re_x^-0.2 would be an arbitrary choice.
Cache planning/transition_draft/cache/<tag>.npz (own extraction; nothing is written under /mnt or 4dns_filmcooled).
usage: python3 fig_bl_transition.py --extract c193b|c100b|c50b|c20bw     # one pass over the stat3 files
       python3 fig_bl_transition.py                                     # figures and table
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from cycler import cycler  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
sys.path.insert(0, HERE)
OUTD = '/home/sk999/Documents/ASME_2027/planning/transition_draft'
CACHE = os.path.join(OUTD, 'cache')
ST = '/home/sk999/Documents/4dns_filmcooled/starccm'
D, UINF = 0.00775, 86.2812
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
XMIN, XMAX = -12.0, 20.0
HOLE = (-1.0, 2.36)
XEND = 19.8        # 3DNS/LES curves and table values end here (outlet buffer spikes in the last 0.2 D); the axis runs to 20
TAG = {'193M DNS': 'c193b', '100M DNS': 'c100b', '50M ILES': 'c50b', '20M LES': 'c20bw'}
RANS = {'RANS 50M': 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns', 'RANS 5M': 'rans_5M_Lm25_BR15_FST_ZPG_p0dns'}
ORDER_ALL = ['193M DNS', '100M DNS', '50M ILES', '20M LES', 'RANS 50M', 'RANS 5M']
ORDER_3 = ['193M DNS', '20M LES', 'RANS 50M']


def style():
    """name -> (colour, linestyle) from the STYLE table of fig_eta_x.py (keys 193M, 100M, 50M, 20M LES, RANS ...)."""
    import fig_eta_x as FE
    key = {'193M DNS': '193M', '100M DNS': '100M', '50M ILES': '50M'}
    return {n: FE.STYLE[key.get(n, n)] for n in ORDER_ALL}


# ----------------------------------------------------------------------------------------------- extraction
def extract(tag):
    import _bl_extract as BX
    run = BX.CASES[tag]
    g = json.load(open(BX.GAS))['gas']
    bi = {b['n']: b for b in json.load(open(os.path.join(run, 'case_info.json')))['blocks']}
    batch = BX.BATCHES.get(tag, BX.BATCH)
    res = {}
    t0 = time.time()
    for n in sorted(bi):
        if bi[n].get('hole'):
            continue
        b = bi[n]
        sh = (b['nk'], b['nj'], b['ni'])
        X = np.fromfile(os.path.join(run, f'grid_{n}'), '<f8').reshape(sh + (3,))
        from tke_io_f import read_stat3_cols
        C, meta = read_stat3_cols(run, b, f'_b{batch:03d}', BX.COLS)
        mt = meta['mean_time']
        m = {c: C[c][::-1] / mt for c in BX.COLS}
        del C
        r = m['rho']
        u, v, w = m['rhou'] / r, m['rhov'] / r, m['rhow'] / r
        T = m['rhoT'] / r
        k = 0.5 * (np.maximum(m['rhouu'] / r - u ** 2, 0) + np.maximum(m['rhovv'] / r - v ** 2, 0)
                   + np.maximum(m['rhoww'] / r - w ** 2, 0))
        z = X[::-1, 0, 0, 2]
        assert abs(z[0]) < 1e-12 and np.all(np.diff(z) > 0)
        du = np.abs(np.gradient(u, z, axis=0))
        thr = BX.EDGE * du[:3].max(0)
        span = max(1, int(round(2.5e-4 / (z[1] - z[0]))))
        above = du >= thr[None]
        kmax = len(z) - 1 - np.argmax(above[::-1], axis=0)
        ie = np.minimum(len(z) - 1, kmax + span)
        jj, ii = np.meshgrid(np.arange(sh[1]), np.arange(sh[2]), indexing='ij')
        ue, rhoe, Te = u[ie, jj, ii], r[ie, jj, ii], T[ie, jj, ii]
        inside = np.arange(len(z))[:, None, None] <= ie[None]
        f = r * u / (rhoe * ue)[None]
        wt = np.where(inside, 1.0, 0.0)
        dz = np.diff(z)[:, None, None]
        trap = lambda q: np.sum(0.5 * (q[1:] * wt[1:] + q[:-1] * wt[:-1]) * dz * wt[1:], 0)   # noqa: E731
        dstar = trap(1 - f)
        theta = trap(f * (1 - u / ue[None]))
        cf = m['txz'][0] / (0.5 * rhoe * ue ** 2)
        ret = rhoe * ue * theta / BX.mu(Te, g)
        # delta_99: first height with U >= 0.99 U_e (linear in z), and the integral of k up to it
        ge = u >= 0.99 * ue[None]
        i1 = np.argmax(ge, axis=0)                      # >= 1 because U(wall) = 0
        i0 = i1 - 1
        u0, u1 = np.take_along_axis(u, i0[None], 0)[0], np.take_along_axis(u, i1[None], 0)[0]
        z0, z1 = z[i0], z[i1]
        fr = (0.99 * ue - u0) / (u1 - u0)
        d99 = z0 + fr * (z1 - z0)
        K = np.concatenate([np.zeros((1,) + k.shape[1:]), np.cumsum(0.5 * (k[1:] + k[:-1]) * dz, 0)], 0)
        k0, k1 = np.take_along_axis(k, i0[None], 0)[0], np.take_along_axis(k, i1[None], 0)[0]
        kd = k0 + fr * (k1 - k0)
        Kd = np.take_along_axis(K, i0[None], 0)[0] + 0.5 * (k0 + kd) * (d99 - z0)
        ik = Kd / (UINF ** 2 * d99)
        xw, yw = X[-1, ..., 0] / D, X[-1, ..., 1] / D
        for key, a in (('x', xw), ('y', yw), ('cf', cf), ('H', dstar / theta), ('ret', ret), ('ze', z[ie] / D),
                       ('ue', ue / UINF), ('d99', d99 / D), ('ik', ik)):
            res.setdefault(key, []).append(a.ravel())
        print(f'{tag} block {n} [{time.time() - t0:.0f} s]', flush=True)
    os.makedirs(CACHE, exist_ok=True)
    np.savez(os.path.join(CACHE, tag + '.npz'), batch=batch, **{k_: np.concatenate(v_) for k_, v_ in res.items()})


def load(tag):
    d = np.load(os.path.join(CACHE, tag + '.npz'))
    return {k: d[k] for k in d.files}


# ----------------------------------------------------------------------------------------------- lines
def line_c(w):
    """centreline: columns with |y| < 0.1 D, x in bins of 0.02 D (the grid is skewed, so the x of a column varies slightly with
    y and the blocks overlap: the old 'one column per rounded x' picked columns of different |y| and drew a band, because H, C_f
    and k vary with y near the hole). Per bin the values are the least-squares line in y evaluated at y = 0 (mean if the bin has
    no spread in y); sorted in x. 3DNS/LES curves end at XEND."""
    x, y = w['x'], w['y']
    idx = np.nonzero((np.abs(y) < 0.1) & (x >= XMIN) & (x <= XEND) & ~((x > -1.3) & (x < 2.7)))[0]
    ub, inv = np.unique(np.round(x[idx] / 0.02).astype(int), return_inverse=True)
    out = {'x': np.bincount(inv, x[idx]) / np.bincount(inv)}
    for q in ('H', 'cf', 'ik', 'ret'):
        v = w[q][idx].astype(float)
        ok = np.isfinite(v) & ~((q == 'cf') & (v == 0))          # tau_w = 0 exactly: wall stress not in the stat3 file
        n = np.bincount(inv, ok.astype(float))
        sy = np.bincount(inv, np.where(ok, y[idx], 0))
        sv = np.bincount(inv, np.where(ok, v, 0))
        syy = np.bincount(inv, np.where(ok, y[idx] ** 2, 0))
        syv = np.bincount(inv, np.where(ok, y[idx] * v, 0))
        with np.errstate(invalid='ignore', divide='ignore'):
            my, mv = sy / n, sv / n
            var = syy / n - my ** 2
            slope = np.where(var > 1e-6, (syv / n - my * mv) / var, 0.0)
            out[q] = mv - slope * my
    return out


def line_m(w):
    """mid-pitch: columns at y/D = +-3 (|y| > 2.995), averaged over the pair at each x."""
    x, y = w['x'], w['y']
    idx = np.nonzero((np.abs(y) > 2.995) & (x >= XMIN) & (x <= XEND))[0]
    key = np.round(x[idx], 3)
    ux, inv = np.unique(key, return_inverse=True)
    n = np.bincount(inv)
    cfz = np.where(w['cf'][idx] == 0, np.nan, w['cf'][idx])     # tau_w = 0 exactly: wall stress not in the stat3 file
    out = {q: np.bincount(inv, w[q][idx]) / n for q in ('H', 'x', 'ik', 'ret')}
    out['cf'] = np.bincount(inv, cfz) / n
    return out


def rans_line(case, kind):
    s = pd.read_csv(f'{ST}/{case}/post_run1/bl_summary.csv')
    s = s[s['name'].str.startswith('bl_c' if kind == 'c' else 'bl_m')]
    s = s[(s['xD'] >= XMIN) & (s['xD'] <= XMAX)].sort_values('xD')
    ik, gam = [], []
    for nm, ue, d99 in zip(s['name'], s['ue'], s['d99']):
        p = pd.read_csv(f'{ST}/{case}/post_run1/{nm}.csv').sort_values('Z (m)')
        z, k = p['Z (m)'].values, p['Turbulent Kinetic Energy (J/kg)'].values
        assert abs(z[0]) < 1e-12 and abs(d99 - np.interp(0.99 * ue, p['Velocity[i] (m/s)'].values, z)) < 1e-9
        kd = np.interp(d99, z, k)
        m = z < d99
        zz, kk = np.r_[z[m], d99], np.r_[k[m], kd]
        ik.append(np.trapz(kk, zz) / (UINF ** 2 * d99))
        gam.append(np.interp(0.1 * D, z, p['Intermittency'].values))
    return {'x': s['xD'].values, 'H': s['H'].values, 'cf': s['cf'].values, 'ik': np.array(ik),
            'ret': s['Re_theta'].values, 'gam': np.array(gam)}


def gapped(x, v, gap):
    o = np.argsort(x)
    x, v = x[o], v[o]
    br = np.nonzero(np.diff(x) > gap)[0]
    return np.insert(x, br + 1, np.nan), np.insert(v, br + 1, np.nan)


def first_cross(x, v, thr, below, x0=0.0):
    """first x >= x0 where v falls below (below=True) / exceeds thr, linear between points; None if not reached."""
    m = x >= x0
    x, v = x[m], v[m]
    c = v < thr if below else v > thr
    if not c.any():
        return None
    i = int(np.argmax(c))
    if i == 0:
        return float(x[0])
    return float(x[i - 1] + (thr - v[i - 1]) / (v[i] - v[i - 1]) * (x[i] - x[i - 1]))


# ----------------------------------------------------------------------------------------------- main
def main(allsims):
    from functions import set_mpl_params
    set_mpl_params(10 / 22, grid_on=True)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    STY = style()
    names = ORDER_ALL if allsims else ORDER_3
    L = {}
    for n in ORDER_ALL:
        for kind in ('c', 'm'):
            L[(n, kind)] = (rans_line(RANS[n], kind) if n in RANS else (line_c if kind == 'c' else line_m)(load(TAG[n])))
    # references
    r50 = pd.read_csv(f'{ST}/{RANS["RANS 50M"]}/post_run1/bl_summary.csv')
    r0 = r50[r50['name'] == 'bl_c_xD-5'].iloc[0]
    nu = r0['ue'] * r0['theta'] / r0['Re_theta']
    ReD = UINF * D / nu
    w193 = load('c193b')
    sel = (np.abs(w193['x'] + 5.0) < 0.15) & (np.abs(w193['y']) < 3.01)
    ret0 = float(np.median(w193['ret'][sel]))
    x0 = -5.0 - (ret0 / 0.664) ** 2 / ReD
    rex = lambda x: ReD * (x - x0)                            # noqa: E731
    cflam = lambda x: 0.664 / np.sqrt(rex(x))                 # noqa: E731
    xr = np.linspace(XMIN, XMAX, 400)
    ok = rex(xr) > 0

    if True:
        fig, ax = plt.subplots(3, 2, figsize=(7.5, 4.6), sharex=True)
        lumin = lambda c: sum(w_ * int(c[i:i + 2], 16) for w_, i in ((0.2126, 1), (0.7152, 3), (0.0722, 5)))   # noqa: E731
        zo = {n: 3 + sorted(lumin(STY[m][0]) for m in names).index(lumin(STY[n][0])) for n in names}
        for j, kind in enumerate(('c', 'm')):
            for n in names:
                col, ls = STY[n]
                o = L[(n, kind)]
                gp = 1.5 if n in RANS else 0.6
                for i, (q, sc) in enumerate((('H', 1.0), ('cf', 1e3), ('ik', 1.0))):
                    xx, yy = gapped(o['x'], o[q] * sc, gp)
                    kw = dict(marker='o', ms=2.5) if n in RANS else {}
                    ax[i, j].plot(xx, yy, color=col, ls=ls, zorder=zo[n], label=n if (i == 0 and j == 0) else None, **kw)
            ax[0, j].axhline(2.59, color='0.55', lw=1.0, zorder=2, label='Blasius' if j == 0 else None)
            ax[0, j].axhline(1.4, color='0.55', lw=1.0, ls=':', zorder=2, label='turbulent, $H=1.4$' if j == 0 else None)
            ax[1, j].plot(xr[ok], cflam(xr[ok]) * 1e3, color='0.55', lw=1.0, zorder=2)
        for a in ax[:, 0]:
            a.axvspan(*HOLE, color='0.85', alpha=0.5, lw=0, zorder=0)
        ax[0, 0].text(0.5 * sum(HOLE), 3.25, 'hole exit', ha='center', va='center', color='0.3', fontsize=8)
        for a in ax.ravel():
            a.set_xlim(XMIN, XMAX)
        ax[0, 0].set_ylim(1.0, 3.5)
        ax[0, 1].set_ylim(1.0, 3.5)
        ax[1, 0].set_ylim(-1, 8)
        ax[1, 1].set_ylim(-1, 8)
        ax[2, 0].set_ylim(0, 0.024)
        ax[2, 1].set_ylim(0, 0.024)
        for j in (0, 1):
            ax[2, j].set_xlabel(r'$x/D$')
        ax[0, 0].set_ylabel(r'$H$')
        ax[1, 0].set_ylabel(r'$C_f\times10^{3}$')
        ax[2, 0].set_ylabel(r'$\int_0^{\delta_{99}} k/U_\infty^2\,\mathrm{d}z/\delta_{99}$')
        for (i, j), t in {(0, 0): '(a) centreline', (0, 1): '(b) mid-pitch', (1, 0): '(c)', (1, 1): '(d)', (2, 0): '(e)',
                          (2, 1): '(f)'}.items():
            ax[i, j].text(0.02, 0.9, t, transform=ax[i, j].transAxes, ha='left', va='center')
        h, l = ax[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc='lower center', ncol=len(l) if not allsims else 4, handlelength=1.8, columnspacing=1.2,
                   frameon=False)
        fig.tight_layout(pad=0.3, rect=(0, 0.07 if not allsims else 0.12, 1, 1))
        os.makedirs(OUTD, exist_ok=True)
        fig.savefig(os.path.join(OUTD, 'fig_bl_transition_all.pdf' if allsims else 'fig_bl_transition.pdf'))
        plt.close(fig)
    return L, STY, dict(ReD=ReD, nu=nu, ret0=ret0, x0=x0), rex, cflam


def table(L, ref, rex, cflam):
    from _gamma_extract_v import load_z010, XG
    out = []
    P = out.append
    P('bl_transition_table.txt  (DRAFT, generated by figures/code/fig_bl_transition.py)')
    P('H, C_f x 10^3 and kint = integral_0^delta99 k/U_inf^2 dz / delta99 (k: resolved turbulent kinetic energy 1/2(R_xx+R_yy+R_zz), Favre, in the')
    P('193M DNS, 100M DNS, 50M ILES and 20M LES; modelled k of the k-omega SST in the RANS). delta99: U = 0.99 U_e; U_e from the edge rule')
    P('(3DNS/LES |dU/dz| >= 3e-2 of the wall value + 0.25 mm; RANS 1e-3). 3DNS/LES values interpolated linearly in x between plate columns')
    P('(193M DNS b010, other runs b006); RANS values at the integer-x/D probes (mid-pitch probe at y/D 2.91). Centreline: y/D 0, no plate wall in the')
    P('hole exit (x/D -1 to 2.36). Mid-pitch: mean of y/D +3 and -3 (3DNS/LES). "-" = not defined.')
    P('3DNS/LES lines end at x/D 19.8 (outlet-buffer spikes in the last 0.2 D); their "x/D 20" column is the last retained column:')
    P('  x/D ' + ', '.join(f'{n} {L[(n, "m")]["x"].max():.2f}' for n in ORDER_ALL if n not in RANS) + ' (RANS: x/D 20).')
    P('3DNS/LES centreline: columns |y/D| < 0.1 in x bins of 0.02 D, value at y = 0 from a linear fit in y per bin.')
    P(f'Reference: Re_D = {ref["ReD"]:.0f} (RANS 50M approach layer, x/D -5), virtual origin x0/D = {ref["x0"]:.2f} from Re_theta = {ref["ret0"]:.1f} '
      '(193M DNS, x/D -5, |y/D|<3.01); Re_x = Re_D (x/D - x0/D) is the same for all runs.')
    P(f'Re_x at x/D -6: {rex(-6.0):.0f}; at x/D -1 (upstream edge of the hole exit): {rex(-1.0):.0f}.')
    P('')
    xs = (-6, 0, 5, 10, 15, 20)

    def at(o, q, x, scale=1.0):
        if x < o['x'].min() - 0.15 or x > o['x'].max() + 0.45:    # 3DNS/LES: the "x/D 20" value is that of the last retained column (x/D <= 19.8)
            return None
        xx = o['x']
        if (xx - x).min() > 0 or True:
            # no value inside a gap larger than 1.5 D (RANS hole gap) or 0.6 D (3DNS)
            d = np.abs(xx - x)
            j = np.argsort(d)[:2]
            if d[j[0]] > (0.8 if len(xx) < 100 else (0.5 if x > 19.5 else 0.3)):
                return None
        o2 = np.argsort(xx)
        return float(np.interp(x, xx[o2], o[q][o2])) * scale

    f = lambda v, fmt: '-' if v is None else format(v, fmt)   # noqa: E731
    for kind, kn in (('m', 'mid-pitch'), ('c', 'centreline')):
        P(f'== {kn}: H | C_f x 10^3 | kint x 10^3 | Re_theta at x/D ' + ' '.join(f'{x:g}' for x in xs if not (kind == 'c' and x == 0)))
        for n in ORDER_ALL:
            o = L[(n, kind)]
            row = []
            for q, sc, fm in (('H', 1, '.2f'), ('cf', 1e3, '.2f'), ('ik', 1e3, '.2f'), ('ret', 1, '.0f')):
                row.append(q + ': ' + ' '.join(f(at(o, q, x, sc), fm) for x in xs if not (kind == 'c' and x == 0)))
            P(f'{n:9s} ' + ' | '.join(row))
        P('')
    P('== mid-pitch thresholds (first x/D >= 0 reached; linear between points; "n.r." = not reached by x/D 20)')
    P('run        H<2.0   H<1.6   C_f>2 C_f,lam')
    for n in ORDER_ALL:
        o = L[(n, 'm')]
        xs_, H, cf = o['x'], o['H'], o['cf']
        o_ = np.argsort(xs_)
        xs_, H, cf = xs_[o_], H[o_], cf[o_]
        a = first_cross(xs_, H, 2.0, True)
        b = first_cross(xs_, H, 1.6, True)
        c = first_cross(xs_, cf - 2 * cflam(xs_), 0.0, False)
        g = lambda v: 'n.r.' if v is None else f'{v:.1f}'    # noqa: E731
        P(f'{n:9s} {g(a):>7s} {g(b):>7s} {g(c):>10s}')
    P('')
    P('== mid-pitch intermittency gamma at z/D 0.1: 193M DNS and 20M LES detector gamma (high-pass spanwise stress + Otsu, band policy,')
    P('y/D +3 and -3 averaged, existing data of fig_spots); RANS 50M model gamma (gamma-Re_theta variable, probe y/D 2.91).')
    P('run        x/D 5   10      15      20')
    for n, tag in (('193M DNS', 'c193b'), ('20M LES', 'c20bw')):
        g = load_z010(tag)['gamma']
        gl = 0.5 * (g[:, 0] + g[:, -1])
        P(f'{n:9s} ' + ' '.join(f'{np.interp(x, XG, gl):.2f}   ' for x in (5, 10, 15, 20)))
    o = L[('RANS 50M', 'm')]
    P('RANS 50M  ' + ' '.join(f'{float(np.interp(x, o["x"], o["gam"])):.2f}   ' for x in (5, 10, 15, 20)))
    P('')
    P('== Blasius check, max |H - 2.59| for -12 <= x/D < -6 (approach layer)')
    P('run        mid-pitch  centreline')
    for n in ORDER_ALL:
        r = []
        for kind in ('m', 'c'):
            o = L[(n, kind)]
            m = (o['x'] >= XMIN) & (o['x'] < -6.0)
            r.append(f'{np.abs(o["H"][m] - 2.59).max():.3f}' if m.any() else '-')
        P(f'{n:9s} {r[0]:>9s}  {r[1]:>10s}')
    P('')
    P('== Re_theta (mid-pitch) at x/D -6 and -1 (upstream edge of the hole exit; Re_x is common, see header)')
    for n in ORDER_ALL:
        o = L[(n, 'm')]
        P(f'{n:9s} x/D -6: {f(at(o, "ret", -6.0), ".0f")}   x/D -1: {f(at(o, "ret", -1.0), ".0f")}')
    open(os.path.join(OUTD, 'bl_transition_table.txt'), 'w').write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == '--extract':
        extract(sys.argv[2])
    else:
        main(True)
        L, STY, ref, rex, cflam = main(False)
        table(L, ref, rex, cflam)
