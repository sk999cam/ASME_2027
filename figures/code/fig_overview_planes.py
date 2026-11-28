"""Overview cross-planes: mean streamwise vorticity at x/D = 2, 4, 10 for the 193M 3DNS, the 20M LES and the RANS 50M.

Usage: python3 fig_overview_planes.py
Output: figures/fig_overview_planes.png (7.5 in wide, 600 dpi, drawn at printed width, 10 pt text).

Rows: 193M 3DNS, 20M LES, RANS 50M. Columns: x/D = 2, 4, 10. Colour: omega_x D/U_inf, bwr, symmetric limits (CFG['omax'] of
fig_overview_3d.py). Overlays: in-plane streamlines of the mean (V, W), WV labels at the wall-vortex cores.
Reuses the functions of fig_overview_les_options.py (option A strip) without change of the algorithm.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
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
WV_LABELS = os.environ.get('PLANES_WV', '0') == '1'             # WV labels and arrows: off by default (added by hand); PLANES_WV=1 restores them


def build():
    set_mpl_params(10.0 / 22.0, grid_on=False)                  # font 10 pt at printed width
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    c = dict(O.CFG)
    wc, gx, gy = 1.70, 0.20, 0.12
    xl0 = 1.12                                                  # left margin: row name, z/D label, tick labels
    hc = wc * ZMAX / 6.0
    top, bot = 0.22, 0.36
    H = top + 3 * hc + 2 * gy + bot
    fig = plt.figure(figsize=(W, H))
    rows = [(1, '193M 3DNS'), (2, '20M LES'), (0, 'RANS 50M')]   # resolution ladder, top to bottom
    for ir, (wh, nm) in enumerate(rows):
        for ic, xp in enumerate((2, 4, 10)):
            x0 = xl0 + ic * (wc + gx)
            y0 = bot + (2 - ir) * (hc + gy)
            ax = fig.add_axes([x0 / W, y0 / H, wc / W, hc / H])
            L.draw_inset(ax, wh, xp, c, ZMAX, label=WV_LABELS, fs=10)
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
            if ir == 0:
                ax.text(0.5, 1.04, r'$x/D=%d$' % xp, transform=ax.transAxes, ha='center', va='bottom')
            if ic == 0:
                fig.text(0.03 / W, (y0 + 0.5 * hc) / H, nm, ha='left', va='center')
    cax = fig.add_axes([(xl0 + 3 * wc + 2 * gx + 0.14) / W, bot / H, 0.13 / W, (3 * hc + 2 * gy) / H])
    cb = fig.colorbar(cm.ScalarMappable(norm=Normalize(-c['omax'], c['omax']), cmap='bwr'), cax=cax, orientation='vertical')
    cb.set_ticks([-0.1, 0.0, 0.1])
    cb.set_ticklabels([r'$-0.1$', r'$0$', r'$0.1$'])
    cb.set_label(r'$\bar{\omega}_x D/U_\infty$', labelpad=2)
    cb.ax.tick_params(length=2, pad=1.5)
    print('size %.2f x %.2f in; omax %s' % (W, H, c['omax']))
    return fig


if __name__ == '__main__':
    fig = build()
    fig.savefig(OUT, dpi=600, facecolor='white')
    print('saved', os.path.abspath(OUT))
