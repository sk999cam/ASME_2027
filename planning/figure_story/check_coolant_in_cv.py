"""check_coolant_in_cv: coolant held in the control volume of the coolant-budget figure (check figure, not a paper figure).

Usage: python3 check_coolant_in_cv.py     (writes check_coolant_in_cv.pdf and check_coolant_in_cv_table.txt next to this file)

Coolant identification and integration exactly as the budget (analysis/wall_layer_balance/balance.py, analysis/jk193_combined/n7_swap_lateral.py):
  c = (h0_inf - <rho h0>/<rho>) / (h0_inf - h0_c)   (h0_inf = cp 300 K, h0_c = cp 199.02 K, cp 1005 J/kg/K), no threshold, every cell counts with its c,
  coolant mass flow density  m = <rho u> c   (kg m^-2 s^-1, the streamwise mean flux of c),
  Phi(x; z_top) = Int_{y=-3D}^{3D} Int_{z=0}^{z_top} m dz dy   (trapezoid in y on the 121 sample points, cumulative trapezoid in z, linear in z to z_top),
  in g s^-1 over one pitch (|y| <= 3 D), not divided by the span. Its x-derivative is the quantity the vertical flux J_w of the budget balances.
(a) control volume: z_top = z_x(x) (figures/code/data/near_wall_boundary_zx.txt, linear in x), as the budget.
(b) the whole cross-section: z_top = 2 D (solid), the top of the extended samples (BAL_ZMAX = 2), for the 193M DNS (b010) and RANS 50M; and z_top = 1 D (dashed)
    for all three runs. The 20M LES has no sample above z/D 1, so only its dashed curve exists. The domain top is above 2 D and is not sampled.
(c) fraction (a) / (b), solid for the integral to 2 D, dashed for the integral to 1 D (like for like across the three runs).
Data (full record of each run, the same sampled fields as the budget): 193M b010 jk193_combined/out/n7_samples.npz (z <= 1 D) and ext2/n7ext_samples.npz (z <= 2 D),
RANS 50M wall_layer_balance/sampled_rans.npz (z <= 1 D) and ext2/sampled_rans.npz (z <= 2 D), 20M LES wall_layer_balance/sampled_c20bw.npz (z <= 1 D).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cycler import cycler
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
from functions import set_mpl_params  # noqa: E402

OUT = os.path.join(HERE, 'check_coolant_in_cv.pdf')
TAB = os.path.join(HERE, 'check_coolant_in_cv_table.txt')
CACHE = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/s3/cv_cache.npz'
ZXF = '/home/sk999/Documents/ASME_2027/figures/code/data/near_wall_boundary_zx.txt'
T = '/mnt/Tank/DNS/analysis/'
E = '/mnt/Elements/DNS/analysis/asme2027_figs/wall_balance/ext2/'
SRC = {'193': {1: T + 'jk193_combined/out/n7_samples.npz', 2: E + 'n7ext_samples.npz'},
       'rans': {1: T + 'wall_layer_balance/sampled_rans.npz', 2: E + 'sampled_rans.npz'},
       'les': {1: T + 'wall_layer_balance/sampled_c20bw.npz'}}
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
C193, CRANS, CLES = OKABE_ITO[0], OKABE_ITO[5], OKABE_ITO[1]
ZO = {'193': 2.0, 'rans': 3.0, 'les': 4.0}                  # lighter colours on top of darker ones
COL = {'193': C193, 'rans': CRANS, 'les': CLES}
NAME = {'193': '193M DNS', 'rans': 'RANS 50M', 'les': '20M LES'}
D, CP, T0I, T0C = 0.00775, 1005.0, 300.0, 199.02
HI, DH = CP * T0I, CP * (T0I - T0C)
EPS = 1e-4
XS = np.arange(-1.0, 25.0 + 1e-9, 0.25)
XS[-1] = 25.0 - EPS
YS = np.linspace(-3 + EPS, 3 - EPS, 121)


def zgrid(nz):
    zmax = 1.0 if nz == 101 else 2.0
    return np.concatenate([[1e-5], np.arange(0.01, zmax + 1e-9, 0.01)])


def load(path, shape_key=None):
    """rho, rho u, rho h0 of the full record on (nx, ny, nz); NaN where the point is not found."""
    z = np.load(path)
    if 'W' in z.files:                                  # cumulative sums of 10 batches: full mean = S_10 / W_10
        shp = tuple(z['p0_shape'])
        f = z['p0_found']
        W = z['W'][-1]
        g = lambda k: np.where(f, z['p0_' + k][-1] / W, np.nan).reshape(shp)      # noqa: E731
    else:
        g = lambda k: z['p0_' + k]      # noqa: E731
    return g('rho'), g('rhou'), g('rhoh0')


def phi(rho, rhou, rhoh0, zs, ztops):
    """Phi (g/s, one pitch) for each z_top in ztops, array (nz_tops, nx): cumulative trapezoid in z, interpolation to z_top(x)."""
    c = (HI - rhoh0 / rho) / DH
    m = rhou * c
    ty = lambda a: np.trapz(a, YS * D, axis=1)      # noqa: E731
    my = ty(m)                                       # (nx, nz)  kg s^-1 m^-1 per metre of z ... integrated in y only
    cz = np.zeros_like(my)
    cz[:, 1:] = np.cumsum(0.5 * (my[:, 1:] + my[:, :-1]) * (np.diff(zs) * D), axis=1)
    out = []
    for zt in ztops:
        out.append(np.array([np.interp(zt[i], zs, cz[i]) for i in range(len(XS))]) * 1e3)
    return np.array(out)


def compute():
    tab = np.loadtxt(ZXF)
    zx = np.interp(XS, tab[:, 0], tab[:, 1])
    R = {}
    for r in ('193', 'rans', 'les'):
        R[r] = {}
        for lev, path in SRC[r].items():
            rho, rhou, rhoh0 = load(path)
            zs = zgrid(rho.shape[2])
            ztops = [zx, np.full(len(XS), zs[-1])]
            cv, top = phi(rho, rhou, rhoh0, zs, ztops)
            R[r][lev] = (cv, top, float(zs[-1]), int(np.isnan(rho).sum()))
            print(r, 'level', lev, 'zmax', zs[-1], 'nan', R[r][lev][3], flush=True)
    return zx, R


def main():
    if os.path.exists(CACHE):
        z = np.load(CACHE, allow_pickle=True)
        zx, R = z['zx'], z['R'].item()
    else:
        zx, R = compute()
        np.savez(CACHE, zx=zx, R=np.array(R, dtype=object))
    sel = (XS >= 4 - 1e-9) & (XS <= 20 + 1e-9)
    x = XS[sel]
    # cv: control volume z < z_x; w1: z < 1 D (all three runs); w2: z < 2 D (193M, RANS)
    cv = {r: R[r][1][0][sel] for r in R}
    w1 = {r: R[r][1][1][sel] for r in R}
    w2 = {r: R[r][2][1][sel] for r in R if 2 in R[r]}
    set_mpl_params(10 / 22, grid_on=True)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    fig, axs = plt.subplots(1, 3, figsize=(7.5, 2.6))
    for r in ('193', 'rans', 'les'):                 # drawing order: darker first, lighter on top
        axs[0].plot(x, cv[r], '-', color=COL[r], zorder=ZO[r])
        axs[1].plot(x, w1[r], '--', color=COL[r], zorder=ZO[r])
        axs[2].plot(x, cv[r] / w1[r], '--', color=COL[r], zorder=ZO[r])
        if r in w2:
            axs[1].plot(x, w2[r], '-', color=COL[r], zorder=ZO[r])
            axs[2].plot(x, cv[r] / w2[r], '-', color=COL[r], zorder=ZO[r])
    axs[0].set_ylabel(r'coolant flow, $z<z_x$ / g s$^{-1}$')
    axs[1].set_ylabel(r'coolant flow, whole section / g s$^{-1}$')
    axs[2].set_ylabel(r'fraction inside $z<z_x$')
    for a, t in zip(axs, 'abc'):
        a.set_xlim(4, 20)
        a.set_xticks([5, 10, 15, 20])
        a.set_xlabel(r'$x/D$')
        a.text(0.0, 1.02, '(%s)' % t, transform=a.transAxes, ha='left', va='bottom')
    axs[0].set_ylim(0, 7)
    axs[1].set_ylim(0, 7)
    axs[2].set_ylim(0, 1.05)
    fs = plt.rcParams['font.size'] - 1
    fig.tight_layout(pad=0.3, w_pad=0.6, rect=(0, 0.1, 1, 1))
    handles = [Line2D([], [], color=COL[r], ls='-', label=NAME[r]) for r in ('193', 'rans', 'les')]
    handles += [Line2D([], [], color='gray', ls='-', label=r'to $z/D=2$'), Line2D([], [], color='gray', ls='--', label=r'to $z/D=1$')]
    fig.legend(handles=handles, loc='lower center', ncol=5, frameon=False, fontsize=fs, handlelength=1.8, columnspacing=1.5, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(OUT)
    plt.close(fig)
    L = ['# check_coolant_in_cv: streamwise coolant mass flow Phi = Int Int <rho u> c dy dz, g s^-1 over one pitch (|y| <= 3 D), c as the budget.',
         '# CV = z < z_x(x) (near_wall_boundary_zx.txt). Whole section: to z/D 2 (193M, RANS; extended samples) and to z/D 1 (all three; the 20M LES has no sample above z/D 1).',
         f'{"x/D":>5s} {"case":>9s} {"z_x/D":>6s} {"Phi_CV":>8s} {"Phi_z<1":>8s} {"Phi_z<2":>8s} {"CV/z<1":>7s} {"CV/z<2":>7s}']
    for q in (5, 10, 20):
        i = int(np.argmin(np.abs(x - q)))
        for r in ('193', 'rans', 'les'):
            a2 = f'{w2[r][i]:8.3f}' if r in w2 else f'{"-":>8s}'
            f2 = f'{cv[r][i] / w2[r][i]:7.3f}' if r in w2 else f'{"-":>7s}'
            L.append(f'{q:5d} {NAME[r]:>9s} {zx[sel][i]:6.3f} {cv[r][i]:8.3f} {w1[r][i]:8.3f} {a2} {cv[r][i] / w1[r][i]:7.3f} {f2}')
    open(TAB, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
