"""Overview cross-planes: mean streamwise vorticity at x/D = 2, 4, 10 for the 193M 3DNS, the 20M LES and the RANS 50M.

Usage: python3 fig_overview_planes.py
Output: figures/fig_overview_planes.png (7.5 in wide, 600 dpi, drawn at printed width, 10 pt text).

Rows: 193M DNS, 20M LES, RANS 50M. Columns: x/D = 2, 4, 10. Colour: omega_x D/U_inf, bwr, symmetric limits = 99th percentile of
|omega_x D/U| over all plotted planes (|y/D| <= 3, z/D <= 1.5), rounded to one significant figure. Overlays: in-plane streamlines of the
mean (V, W), thinned to about half the density of the earlier version (cell size x sqrt 2), dashed control volume of the coolant budget.
Control volume (fig_coolant_budget.py, n7_surface.py, n7_swap_lateral.py): wall to z = z_x(x) from data/near_wall_boundary_zx.txt (one table
for all simulations; defined for x/D 4-20, so not drawn at x/D 2); vertical flux through z_x over the full pitch |y/D| <= 3 (horizontal
dashed line), lateral flux through the planes |y/D| = 0.5 from the wall to z_x (vertical dashed lines).
Reuses inset_data of fig_overview_les_options.py without change of the algorithm.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
import numpy as np  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from cycler import cycler  # noqa: E402
from matplotlib import cm  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from functions import set_mpl_params  # noqa: E402
import fig_overview_3d as O  # noqa: E402
import fig_overview_les_options as L  # noqa: E402

OUT = os.path.join(HERE, '..', 'fig_overview_planes.png')
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
W = 7.5
ZMAX = 1.5
ZX_TAB = os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt')   # z_x(x) of the coolant budget (x/D 4-20), same table for every simulation
YE = 0.5                                                           # lateral limit of the budget control volume (|y/D|), key ye0.5 of n7_swap_lateral.py
X_BUDGET_MIN = 4.0                                                 # the budget starts at x/D 4; z_x is not defined at x/D 2
STREAM_THIN = 2.0 ** 0.5                                           # streamline cell size x sqrt 2 -> about half the lines


def zx_of(xp):
    t = np.loadtxt(ZX_TAB)
    return float(np.interp(xp, t[:, 0], t[:, 1])) if xp >= X_BUDGET_MIN else None


def draw_panel(ax, o_, paths_, y_, z_, lim):
    ax.pcolormesh(y_, z_, np.nan_to_num(o_).T, cmap='bwr', norm=Normalize(-lim, lim), shading='auto', rasterized=True)
    for pth in paths_:
        ax.plot(pth[:, 0], pth[:, 1], color='#202020', lw=0.6)
        m_ = len(pth) // 2
        dv = pth[min(m_ + 1, len(pth) - 1)] - pth[max(m_ - 1, 0)]
        dv = dv / (np.hypot(*dv) + 1e-12)
        ax.annotate('', xy=pth[m_] + 0.025 * dv, xytext=pth[m_] - 0.025 * dv, arrowprops=dict(arrowstyle='-|>', lw=0, color='#202020', mutation_scale=5))
    ax.set_xlim(3, -3)                                  # y/D increases to the left: looking downstream, as in the 3D view
    ax.set_ylim(0, ZMAX)
    ax.set_aspect('equal')


def build():
    set_mpl_params(10.0 / 22.0, grid_on=False)                  # font 10 pt at printed width
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    c = dict(O.CFG)
    c['inset_cell'] = c['inset_cell'] * STREAM_THIN
    rows = [(1, '193M DNS'), (2, '20M LES'), (0, 'RANS 50M')]   # resolution ladder, top to bottom
    data = {}
    allv = {2: [], 4: [], 10: []}
    for wh, nm in rows:
        for xp in (2, 4, 10):
            d = L.inset_data(wh, xp, c, ZMAX)
            data[(wh, xp)] = d
            o_, y_ = d[0], d[3]
            m = (np.abs(y_) <= 3.0)[:, None] & np.isfinite(o_)
            allv[xp].append(np.abs(o_[m]))
    lims = {}
    for xp in (2, 4, 10):                                       # per-column limits: p99 of |omega_x D/U| over the three planes of the column
        p99 = float(np.percentile(np.concatenate(allv[xp]), 99))
        lims[xp] = float('%.1g' % p99)
        print('x/D %d: p99 |omega_x D/U| %.4f -> colour limit %g' % (xp, p99, lims[xp]))
    xl0 = 0.95
    gx, gy = 0.10, 0.22
    wc = (W - xl0 - 2 * gx - 0.06) / 3.0                        # panel columns use the full page width
    hc = wc * ZMAX / 6.0
    top, bot = 0.78, 0.40                                       # top: colour bar, its tick labels and the x/D title of each column
    H = top + 3 * hc + 2 * gy + bot
    fig = plt.figure(figsize=(W, H))
    for ir, (wh, nm) in enumerate(rows):
        for ic, xp in enumerate((2, 4, 10)):
            x0 = xl0 + ic * (wc + gx)
            y0 = bot + (2 - ir) * (hc + gy)
            ax = fig.add_axes([x0 / W, y0 / H, wc / W, hc / H])
            o_, paths_, cs_, y_, z_ = data[(wh, xp)]
            draw_panel(ax, o_, paths_, y_, z_, lims[xp])
            zx = zx_of(xp)
            if zx is not None:
                ax.plot([3, -3], [zx, zx], color='k', ls='--', lw=0.8, zorder=5)
                for ys in (YE, -YE):
                    ax.plot([ys, ys], [0, zx], color='k', ls='--', lw=0.8, zorder=5)
                if ir == 0 and ic == 2:
                    ax.annotate('budget control volume', xy=(YE, zx), xytext=(-0.3, 1.2), ha='center', va='center', zorder=6,
                                bbox=dict(fc='w', ec='none', pad=0.5, alpha=0.85),
                                arrowprops=dict(arrowstyle='-', lw=0.6, color='k', shrinkA=0, shrinkB=0))
                    ax.plot([YE], [zx], 'o', color='k', ms=2, zorder=7)
            ax.set_xticks([-3, 0, 3])
            ax.set_yticks([0, 1])
            ax.tick_params(length=2, pad=1.5)
            if ir < 2:
                ax.set_xticklabels([])
            else:
                for lab_t, ha_t in zip(ax.get_xticklabels(), ('right', 'center', 'left')):
                    lab_t.set_ha(ha_t)
            if ic > 0:
                ax.set_yticklabels([])
            else:
                ax.set_ylabel(r'$z/D$', labelpad=1)
            if ir == 2 and ic == 1:
                ax.set_xlabel(r'$y/D$', labelpad=1)
            if ic == 0:
                fig.text(0.03 / W, (y0 + 0.5 * hc) / H, nm, ha='left', va='center')
    yb = bot + 3 * hc + 2 * gy + 0.10                           # bottom of the colour bars (above the top row)
    for ic, xp in enumerate((2, 4, 10)):
        lim = lims[xp]
        x0 = xl0 + ic * (wc + gx)
        cax = fig.add_axes([x0 / W, yb / H, wc / W, 0.09 / H])
        cb = fig.colorbar(cm.ScalarMappable(norm=Normalize(-lim, lim), cmap='bwr'), cax=cax, orientation='horizontal')
        cb.set_ticks([-lim, 0.0, lim])
        cb.set_ticklabels([r'$-%g$' % lim, r'$0$', r'$%g$' % lim])
        cb.ax.xaxis.set_ticks_position('top')
        cb.ax.tick_params(length=2, pad=1.5, top=True, bottom=False)
        for lab_t, ha_t in zip(cb.ax.get_xticklabels(), ('left', 'center', 'right')):
            lab_t.set_ha(ha_t)
        fig.text((x0 + 0.5 * wc) / W, (yb + 0.34) / H, r'$x/D=%d$' % xp, ha='center', va='bottom')
    fig.text((xl0 - 0.08) / W, (yb + 0.045) / H, r'$\bar{\omega}_x D/U_\infty$', ha='right', va='center')   # quantity label, once
    print('size %.2f x %.2f in; colour limits %s' % (W, H, lims))
    return fig


if __name__ == '__main__':
    fig = build()
    fig.savefig(OUT, dpi=600, facecolor='white')
    print('saved', os.path.abspath(OUT))
