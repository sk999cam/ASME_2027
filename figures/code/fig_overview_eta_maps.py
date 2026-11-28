"""Top-down view of the adiabatic effectiveness eta on the plate for the three rungs (preview of the figure placed before the 3D overview).

Usage: python3 fig_overview_eta_maps.py
Output: planning/review/63_overview_optionB1_eta_maps.png (7.5 in wide, 600 dpi, drawn at printed width, 10 pt text).

Rows (resolution ladder): 193M 3DNS, 20M LES, RANS 50M. x/D -2..20, y/D -3..3, equal aspect, jet 0-0.8, one colour bar, white hole exit with outline.
Data: the plate eta of fig_eta_wall.py, same gridding (grid_eta, 0.05 D, gaps wider than 0.25 D left white): 193M batch b010 (plate_points_b010),
20M LES batch b006 and RANS 50M wall_plate.csv (fig_eta_x.plate_points / rans_points). Also provides draw_map() for the combined layout of
fig_overview_3d.py (OVERVIEW_LAYOUT=optA).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from cycler import cycler  # noqa: E402
from matplotlib import cm  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402
from functions import set_mpl_params  # noqa: E402
import fig_eta_x as F  # noqa: E402
import fig_eta_wall as FW  # noqa: E402
from hole_exit_outline import load as load_outline  # noqa: E402

OUT = '/home/sk999/Documents/ASME_2027/planning/review/63_overview_optionB1_eta_maps.png'
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
SF = 10.0 / 22.0                                                # font 10 pt at printed width, included at scale 1
ROWS = [('193M 3DNS', '193M'), ('20M LES', 'LES'), ('RANS 50M', 'RANS')]
_M = {}


def maps():
    """{'193M' | 'LES' | 'RANS': masked eta grid on (FW.YG, FW.XG)}."""
    if not _M:
        x, y, e = FW.plate_points_b010()
        _M['193M'] = FW.grid_eta(x, y, e)
        _M['LES'] = FW.grid_eta(*F.plate_points('20M LES'))
        _M['RANS'] = FW.grid_eta(*F.rans_points('RANS 50M'))
    return _M


def draw_map(ax, key, xticks=(0, 5, 10, 15, 20), xmin=-2):
    """Eta map of one rung on `ax` (no labels); returns the QuadMesh. xmin: left limit (x/D)."""
    hx, hy = load_outline()
    im = ax.pcolormesh(FW.XG, FW.YG, maps()[key], cmap='jet', vmin=0, vmax=FW.VMAX, shading='auto', rasterized=True)
    ax.add_patch(Polygon(np.c_[hx, hy], closed=True, fc='w', ec='k', lw=0.5, zorder=3))
    ax.set_xlim(xmin, 20)
    ax.set_ylim(-3, 3)
    ax.set_aspect('equal')
    ax.set_xticks(list(xticks))
    ax.set_yticks([-3, 0, 3])
    ax.tick_params(length=2, pad=1.5)
    return im


def build(W=7.5):
    set_mpl_params(SF, grid_on=False)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    xl0, xr = 1.12, 0.80                                        # left margin: row name, y/D label, tick labels; right: colour bar
    wm = W - xl0 - xr
    hm = wm * 6.0 / 22.0
    gy, top, bot = 0.12, 0.08, 0.42
    H = top + 3 * hm + 2 * gy + bot
    fig = plt.figure(figsize=(W, H))
    im = None
    for ir, (nm, key) in enumerate(ROWS):
        y0 = bot + (2 - ir) * (hm + gy)
        ax = fig.add_axes([xl0 / W, y0 / H, wm / W, hm / H])
        im = draw_map(ax, key)
        if ir < 2:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel(r'$x/D$', labelpad=1)
        ax.set_ylabel(r'$y/D$', labelpad=1)
        fig.text(0.03 / W, (y0 + 0.5 * hm) / H, nm, ha='left', va='center')
    cax = fig.add_axes([(xl0 + wm + 0.14) / W, bot / H, 0.13 / W, (3 * hm + 2 * gy) / H])
    cb = fig.colorbar(im, cax=cax, orientation='vertical')
    cb.set_ticks([0, 0.2, 0.4, 0.6, 0.8])
    cb.set_label(r'$\eta$', labelpad=2)
    cb.ax.tick_params(length=2, pad=1.5)
    print('size %.2f x %.2f in' % (W, H))
    return fig


if __name__ == '__main__':
    fig = build()
    fig.savefig(OUT, dpi=600, facecolor='white')
    print('saved', OUT)
