"""Feedback 30 Nov 2026, item N11 (OPEN G3): check of the statement on the cross-planes at x/D 4, 10, 20 (Section 4.2)
at x/D = 5, 10, 20: near-wall k of the 193M DNS spreads from the jet to mid-pitch; the RANS has little turbulence
outside the jet and a thicker band of short length along the wall.

Usage: python3 fb1130_n11_crossplanes.py            (statistics of the cached planes x/D 4, 10, 20 and, if built, 5)
       python3 fb1130_n11_crossplanes.py build5     (samples x/D = 5 with the code of meff_planes_common.py;
                                                     writes only into SCR, not into the shared cache)
Method, as fig_cross_planes.py: k/U_inf^2 and L_eff/D on y-z planes (193M b010 from the stat3 means; RANS 50M p0dns,
L = mu_t/(rho k^1/2)); same plane points on both meshes.
Statistics: k/U_inf^2 at z/D 0.1 (nearest plane row) at y/D = 0, |y/D| = 1.5, 2.91 (mean of the two sides, nearest
columns). Band of short length: at each |y/D|, the height z_L of the first point above the wall with
L_eff/D >= LTHR (0.05), counted from the wall; the band thickness is z_L (median over |y/D| <= 0.5, 1.0-2.0, >= 2.5).
Previews 9C_*.png: k and L_eff maps of both runs, inferno, no titles (CLAUDE.md figure rules).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from cycler import cycler

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
sys.path.insert(0, '/home/sk999/Documents/ASME_2027/figures/code')
import meff_planes_common as mc

SCR = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/planes5'
PREV = '/home/sk999/Documents/ASME_2027/planning/review'
LTHR = 0.05
ZK = 0.1
D, U = mc.D, mc.U_INF


def build5():
    os.makedirs(SCR, exist_ok=True)
    mc.XPL = [5]
    mc.NAMES = ['x5']
    mc.CACHE = SCR
    mc.CACHE_REF = os.path.join(SCR, 'ref193_b010_x5.npz')

    def planes(case, blocks, log=print):
        import plane_locate as pl
        return [pl.plane('x', case, blocks, 5 * D, z1=3 * D, n=600, log=log)]
    mc.define_planes = planes
    mc.build_rans()
    mc.build_ref()


def stats(d, p, tag):
    Y, Z = d[f'{p}_A'] / D, d[f'{p}_B'] / D
    k = d[f'{p}_k'].astype(float) / U ** 2
    L = d[f'{p}_L'].astype(float) / D
    iz = int(np.argmin(np.abs(Z[:, 0] - ZK)))
    zs = Z[:, 0]
    out = {}

    def col(y0):
        i = int(np.argmin(np.abs(Y[0] - y0)))
        return i
    for lab, ys in (('0', [0.0]), ('1.5', [1.5, -1.5]), ('2.91', [2.91, -2.91])):
        out['k' + lab] = np.nanmean([k[iz, col(y)] for y in ys])
    # band of short length: first height with L >= LTHR
    zL = np.full(Y.shape[1], np.nan)
    for i in range(Y.shape[1]):
        c = L[:, i]
        ok = np.where(c >= LTHR)[0]
        zL[i] = zs[ok[0]] if len(ok) else np.nan
    ay = np.abs(Y[0])
    for lab, m in (('<=0.5', ay <= 0.5), ('1-2', (ay >= 1) & (ay <= 2)), ('>=2.5', ay >= 2.5)):
        out['zL' + lab] = np.nanmedian(zL[m])
    out['L0.1@0'] = np.nanmean([L[iz, col(0.0)]])
    out['L0.1@2.91'] = np.nanmean([L[iz, col(y)] for y in (2.91, -2.91)])
    print(f'{tag}: z row {zs[iz]:.3f}; k/U^2 at z/D 0.1: y0 {out["k0"]:.2e}, |y| 1.5 {out["k1.5"]:.2e}, '
          f'2.91 {out["k2.91"]:.2e}; L/D at z 0.1: y0 {out["L0.1@0"]:.3f}, 2.91 {out["L0.1@2.91"]:.3f}; '
          f'band z_L(L/D>={LTHR}) median |y|<=0.5 {out["zL<=0.5"]:.3f}, 1-2 {out["zL1-2"]:.3f}, '
          f'>=2.5 {out["zL>=2.5"]:.3f}')
    return out


def preview(R, F, p, x):
    from functions import set_mpl_params
    set_mpl_params(10.0 / 22.0, grid_on=False)
    plt.rcParams['axes.prop_cycle'] = cycler(color=['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442',
                                                    '#0072B2', '#D55E00', '#CC79A7'])
    fig, axs = plt.subplots(2, 2, figsize=(7, 4.2), constrained_layout=True)
    for r, q in enumerate(('k', 'L')):
        for c, (nm, d) in enumerate((('RANS 50M', R), ('193M DNS', F))):
            Y, Z = d[f'{p}_A'] / D, d[f'{p}_B'] / D
            v = d[f'{p}_{q}'].astype(float)
            ok = d[f'{p}_k'] > 0
            v = np.where(ok & (v > 0), v / (U ** 2 if q == 'k' else D), np.nan)
            if q == 'k':
                norm = Normalize(0, 0.01)
            else:
                norm = LogNorm(0.01, 1)
            im = axs[r, c].pcolormesh(Y, Z, np.ma.masked_invalid(v), cmap='inferno', norm=norm, shading='auto',
                                      rasterized=True)
            axs[r, c].set_aspect('equal')
            axs[r, c].set_xlim(3, -3)
            axs[r, c].set_ylim(0, 3)
            axs[r, c].text(0.02, 0.94, f'{nm}, $x/D={x}$', transform=axs[r, c].transAxes,
                           color='white' if q == 'k' else 'black', va='top')
            axs[r, c].set_xlabel(r'$y/D$')
            axs[r, c].set_ylabel(r'$z/D$')
        fig.colorbar(im, ax=axs[r, :], label=r'$k/U_\infty^2$' if q == 'k' else r'$L_\mathrm{eff}/D$',
                     extend='max' if q == 'k' else 'both')
    out = os.path.join(PREV, f'9C_cross_x{x}.png')
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print('saved', out)


def main():
    R = dict(np.load(os.path.join(mc.CACHE, 'rans50_p0dns.npz')))
    F = dict(np.load(mc.CACHE_REF))
    for x in (4, 10, 20):
        p = f'x{x}'
        stats(R, p, f'RANS x/D {x}')
        stats(F, p, f'193M  x/D {x}')
        preview(R, F, p, x)
    r5 = os.path.join(SCR, 'rans50_p0dns.npz')
    f5 = os.path.join(SCR, 'ref193_b010_x5.npz')
    if os.path.exists(r5) and os.path.exists(f5):
        R5, F5 = dict(np.load(r5)), dict(np.load(f5))
        stats(R5, 'x5', 'RANS x/D 5')
        stats(F5, 'x5', '193M  x/D 5')
        preview(R5, F5, 'x5', 5)
    else:
        print('x/D 5 planes not built:', os.path.exists(r5), os.path.exists(f5))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'build5':
        build5()
    else:
        main()
