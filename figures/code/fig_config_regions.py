"""Configuration, boundary conditions and analysis regions in the centre plane, to scale (paper Fig. F1).

Usage: python3 fig_config_regions.py [OUT.pdf]
       default OUT: /home/sk999/Documents/ASME_2027/figures/fig_config_regions.pdf
       copy of this script: ASME_2027/figures/code/fig_config_regions.py
(a) whole domain: boundary conditions and the five regions above the plate, x/D axis on top.
(b) plan view of the hole: silhouette of the whole hole, exit footprint on the plate, coolant inlet face
    (hole_exit_outline.py: wall_hole.csv of the RANS 50M case, the CAD geometry as meshed).
(c) enlarged side view of the hole: metering, diffuser and exit regions, coolant inlet face; same x scale as (b).
Hole outline: straight-line centre-plane outline from write_up/methods/01_configuration.tex (to be replaced by
cl_outline.npy). Region bounds: dns/python/resolution_regions.py. Downstream regions are the near film and far film.
Style: set_mpl_params, Okabe-Ito fills, no titles (CLAUDE.md figure rules).
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, ConnectionPatch, Polygon, Rectangle
from cycler import cycler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
from functions import set_mpl_params
from hole_exit_outline import load, silhouette

OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
K, ORA, SKY, GRN, YEL, BLU, VER, PUR = OKABE_ITO
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/sk999/Documents/ASME_2027/figures/fig_config_regions.pdf'

HOLE = [(-5.446, -2.567), (-4.946, -3.433), (-2.781, -2.183), (2.36, 0.0), (-1.0, 0.0)]
METER = [(-5.446, -2.567), (-4.946, -3.433), (-2.781, -2.183), (-3.281, -1.317)]
DIFF = [(-3.281, -1.317), (-2.781, -2.183), (1.182, -0.5), (-1.866, -0.5)]
EXIT = [(-1.866, -0.5), (1.182, -0.5), (2.36, 0.0), (2.36, 0.5), (-1.0, 0.5), (-1.0, 0.0)]
X_LE, X_TE, XB, Z_FS = -1.00, 2.36, 10.25, 4.0
BUF_IN, BUF_OUT = -12.1, 22.1


def draw_geometry(ax, labels):
    """Region fills, region boundaries, buffers, walls and the coolant inlet face, in D."""
    regions = [  # (polygon, colour, label, label position)
        ([(-15, Z_FS), (25, Z_FS), (25, 10), (-15, 10)], GRN, 'freestream', (5.0, 7.0)),
        ([(-15, 0), (X_LE, 0), (X_LE, Z_FS), (-15, Z_FS)], SKY, 'approach layer', (-6.5, 2.0)),
        ([(X_LE, 0.5), (X_TE, 0.5), (X_TE, Z_FS), (X_LE, Z_FS)], VER, 'jet', (0.68, 2.25)),
        ([(X_TE, 0), (XB, 0), (XB, Z_FS), (X_TE, Z_FS)], BLU, 'near film', (6.3, 2.0)),
        ([(XB, 0), (25, 0), (25, Z_FS), (XB, Z_FS)], PUR, 'far film', (17.5, 2.0)),
        (METER, YEL, None, None),
        (DIFF, ORA, None, None),
        (EXIT, K, None, None),
    ]
    for poly, c, lab, pos in regions:
        ax.add_patch(Polygon(poly, closed=True, fc=c, ec='none', alpha=0.18 if c == K else 0.30))
        if lab and labels:
            ax.text(*pos, lab, ha='center', va='center', fontsize=plt.rcParams['font.size'])
    for x in (X_LE, X_TE, XB):
        ax.plot([x, x], [0.5 if x != XB else 0, Z_FS], color='0.45', lw=0.6)
    ax.plot([-15, 25], [Z_FS, Z_FS], color='0.45', lw=0.6)
    ax.plot([-1.0, 2.36], [0.5, 0.5], color='0.45', lw=0.6)
    ax.plot([-1.866, 1.182], [-0.5, -0.5], color='0.45', lw=0.6)
    ax.plot([-1.0, -1.0], [0, 0.5], color='0.45', lw=0.6)
    ax.plot([2.36, 2.36], [0, 0.5], color='0.45', lw=0.6)
    ax.plot([-3.281, -2.781], [-1.317, -2.183], color='0.3', lw=0.8, ls='--')
    # buffers (3DNS), excluded from all data
    for x0, x1 in ((-15, BUF_IN), (BUF_OUT, 25)):
        ax.add_patch(Rectangle((x0, 0), x1 - x0, 10, fc='white', ec='none'))
        ax.add_patch(Rectangle((x0, 0), x1 - x0, 10, fc='none', ec='0.55', hatch='////', lw=0))
    # walls, domain, coolant inlet face
    ax.plot([-15, -1.0], [0, 0], color=K, lw=1.6)
    ax.plot([2.36, 25], [0, 0], color=K, lw=1.6)
    hx, hz = zip(*HOLE)
    ax.plot([hx[0], hx[4]], [hz[0], hz[4]], color=K, lw=1.6)
    ax.plot(hx[1:4], hz[1:4], color=K, lw=1.6)
    ax.plot([hx[0], hx[1]], [hz[0], hz[1]], color=GRN, lw=2.2)
    ax.plot([-15, -15, 25, 25], [0, 10, 10, 0], color=K, lw=0.8)


def leader(ax, xy, xytext, text, color='0.3', ha='center', va='center', fs=None, dot=2.2):
    """Label with a thin leader line that ends in a small dot at the point xy."""
    ax.annotate(text, xy, xytext, ha=ha, va=va, fontsize=fs or plt.rcParams['font.size'], color=color,
                arrowprops=dict(arrowstyle='-', color=color, lw=0.6, shrinkA=1, shrinkB=0))
    ax.plot([xy[0]], [xy[1]], 'o', color=color, ms=dot, mew=0, zorder=5, clip_on=False)


def mark_origin(axx, ms):
    """Origin of the coordinate system (x = z = 0, y = 0): the metering-hole axis meets the plate z = 0 there. Axis: through the
    centre of the inlet face (mean of METER[0], METER[1]) along the metering wall METER[1] -> METER[2]. Light dashed centreline to
    the inlet face, red dot on top."""
    ic = 0.5 * (np.array(METER[0]) + np.array(METER[1]))
    ad = (np.array(METER[2]) - np.array(METER[1]))
    ad /= np.hypot(*ad)
    t = -ic[1] / ad[1]                                  # axis parameter at z = 0
    o = ic + t * ad
    assert abs(o[0]) < 1e-3 and abs(o[1]) < 1e-9, o     # the axis meets the plate at x/D = 0
    axx.plot([o[0], ic[0]], [o[1], ic[1]], color='0.72', lw=0.6, ls='--', zorder=2.2)
    axx.plot([o[0]], [o[1]], 'o', color=VER, ms=ms, mew=0, zorder=10, clip_on=False)


def main():
    # Drawn at the printed size, 6.75 in = 0.9 text width (figure* with width=0.9\textwidth, scale 1); body text 10 pt.
    # Left: whole domain (a) with its x/D axis on top. Right, from the top: plan view of the hole (b), side view (c), same x scale.
    set_mpl_params(10 / 22, grid_on=False)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    FW = 6.75
    XL, XR_ = -20.0, 30.5
    YL, YH = -7.8, 15.2
    BX0, BX1, BZ0, BZ1 = -5.8, 4.0, -5.7, 0.6     # extent of the side view = zoom box in (a)
    PY = 1.9                                      # plan view y/D range -PY..PY
    zoom_w = 1.8
    gap = 0.2
    main_w = FW - zoom_w - gap
    m_sc = main_w / (XR_ - XL)         # inches per D in the main view
    z_sc = zoom_w / (BX1 - BX0)        # inches per D in the side and plan views
    zoom_h = (BZ1 - BZ0) * z_sc
    plan_h = 2 * PY * z_sc
    fh = (YH - YL) * m_sc
    fw = FW
    fig = plt.figure(figsize=(fw, fh))
    ax = fig.add_axes([0, 0, main_w / fw, 1.0])
    mrg, vgap = 0.04, 0.22
    px_ = (main_w + gap) / fw
    px = fig.add_axes([px_, (fh - mrg - plan_h) / fh, zoom_w / fw, plan_h / fh])
    bx = fig.add_axes([px_, (fh - mrg - plan_h - vgap - zoom_h) / fh, zoom_w / fw, zoom_h / fh])
    fs = plt.rcParams['font.size']
    fs_s = fs - 1
    # (a) whole domain with boundary conditions
    draw_geometry(ax, labels=True)
    mark_origin(ax, 3.2)
    # boundary-condition notes (top, plate, span) removed: they are in the paper text
    ax.text(25.6, Z_FS, '$z/D=4$', ha='left', va='center', fontsize=fs, color='0.3')
    # x/D axis above the domain; the buffer segments are named over the axis
    ZA = 10.9
    ticks = [(-15.0, '$-15$'), (-12.1, '$-12.1$'), (-1.0, '$-1$'), (2.36, '2.36'), (10.25, '10.25'),
             (22.1, '22.1'), (25.0, '25')]
    ax.plot([-15, 25], [ZA, ZA], color='0.3', lw=0.7, solid_capstyle='butt')
    for x, s in ticks:
        ax.plot([x, x], [ZA - 0.4, ZA], color='0.3', lw=0.7)
        ha, dx = {-12.1: ('left', -0.3), 22.1: ('right', 0.3)}.get(x, ('center', 0.0))   # keep close labels apart
        ax.text(x + dx, ZA + 0.35, s, ha=ha, va='bottom', fontsize=fs, color='0.3')
    for x in (-1.0, 2.36, 10.25):
        ax.plot([x, x], [Z_FS, ZA - 0.4], color='0.5', lw=0.5, ls='--', zorder=0.5)
    for x0, x1 in ((-15.0, -12.1), (22.1, 25.0)):
        ax.text(0.5 * (x0 + x1), ZA + 2.15, 'buffer', ha='center', va='bottom', fontsize=fs, color='0.3')
        ax.plot([x0, x1], [ZA + 2.05, ZA + 2.05], color='0.3', lw=0.5)
    ax.text(27.0, ZA + 0.35, '$x/D$', ha='left', va='bottom', fontsize=fs, color='0.3')
    # inflow and outflow boundaries
    leader(ax, (-15.0, 6.5), (-16.4, 6.5), 'inlet', ha='right')
    leader(ax, (25.0, 6.5), (26.4, 6.5), 'exit', ha='left')
    ax.annotate('', (-15, -7.0), (25, -7.0), arrowprops=dict(arrowstyle='<->', lw=0.7))
    ax.text(5, -7.0, '$40D$', ha='center', va='center', fontsize=fs, bbox=dict(fc='white', ec='none', pad=1))
    # coordinate triad, right-handed: x right, z up, y = z cross x points into the page (circle with a cross)
    cx, cz, r_c, L_a = -12.5, -4.6, 0.4, 1.4
    ax.add_patch(Circle((cx, cz), r_c, fc='white', ec=K, lw=0.6))
    for sgn in (1, -1):
        ax.plot([cx - r_c / 2 ** 0.5, cx + r_c / 2 ** 0.5], [cz - sgn * r_c / 2 ** 0.5, cz + sgn * r_c / 2 ** 0.5],
                color=K, lw=0.6)
    arr = dict(arrowstyle='-|>', color=K, lw=0.6, mutation_scale=5, shrinkA=0, shrinkB=0)
    ax.annotate('', (cx + L_a, cz), (cx + r_c, cz), arrowprops=arr)
    ax.annotate('', (cx, cz + L_a), (cx, cz + r_c), arrowprops=arr)
    ax.text(cx + L_a + 0.3, cz, '$x$', fontsize=fs, ha='left', va='center')
    ax.text(cx, cz + L_a + 0.3, '$z$', fontsize=fs, ha='center', va='bottom')
    ax.text(cx - r_c - 0.3, cz, '$y$', fontsize=fs, ha='right', va='center')
    ax.add_patch(Rectangle((BX0, BZ0), BX1 - BX0, BZ1 - BZ0, fc='none', ec='0.3', lw=0.7, ls=':'))
    ax.text(BX0 - 0.2, BZ0, '(c)', ha='right', va='bottom', fontsize=fs)
    ax.text(XL + 0.2, YH - 0.2, '(a)', fontsize=fs, va='top')
    ax.set_xlim(XL, XR_)
    ax.set_ylim(YL, YH)
    ax.set_aspect('equal')
    ax.axis('off')
    # (b) plan view of the hole: silhouette of the whole hole, exit footprint on the plate, metering inlet face
    sx, sy = silhouette()
    ex, ey = load()
    xs = -3.031                                   # centre of the split plane (METER/DIFF corners), projected on x
    for xlo, xhi, c in ((sx.min() - 1, xs, YEL), (xs, sx.max() + 1, ORA)):
        clip = Polygon(np.c_[sx, sy], closed=True, fc='none', ec='none')
        px.add_patch(clip)
        r = Rectangle((xlo, -3), xhi - xlo, 6, fc=c, ec='none', alpha=0.30)
        px.add_patch(r)
        r.set_clip_path(clip)
    px.add_patch(Polygon(np.c_[ex, ey], closed=True, fc='white', ec='none'))
    px.add_patch(Polygon(np.c_[ex, ey], closed=True, fc=K, ec='none', alpha=0.18))
    px.plot(sx, sy, color=K, lw=0.8)
    px.plot(ex, ey, color=K, lw=1.2)
    xc_in = 0.5 * (METER[0][0] + METER[1][0])
    th = np.linspace(0, 2 * np.pi, 120)
    px.plot(xc_in + 0.25 * np.cos(th), 0.5 * np.sin(th), color=GRN, lw=1.6)   # inlet face: disc of diameter D, axis at 30 deg
    px.plot([xs, xs], [-0.52, 0.52], color='0.3', lw=0.6, ls='--')
    px.plot([0.0, xc_in - 0.25], [0.0, 0.0], color='0.72', lw=0.6, ls='--', zorder=2.2)     # metering axis, origin to the inlet ellipse
    px.plot([0.0], [0.0], 'o', color=VER, ms=4.0, mew=0, zorder=10, clip_on=False)           # origin
    leader(px, (0.0, 0.0), (0.95, 1.5), 'origin', color=VER)
    leader(px, (-4.2, -0.2), (-4.2, -1.45), 'metering')
    leader(px, (-1.9, 0.25), (-1.5, 1.4), 'diffuser')
    leader(px, (1.6, 0.2), (3.0, 1.45), 'exit')
    px.text(BX0 + 0.1, PY - 0.1, '(b)', fontsize=fs, va='top')
    px.set_xlim(BX0, BX1)
    px.set_ylim(-PY, PY)
    px.set_aspect('equal')
    px.axis('off')
    for xv in (min(ex), max(ex)):                 # links between the hole exit in the plan view and the side view
        fig.add_artist(ConnectionPatch((xv, 0.0), (X_LE if xv < 0.5 else X_TE, 0.0), 'data', 'data', axesA=px, axesB=bx,
                                       color='0.45', lw=0.5, ls='--'))
    # (c) side view of the hole
    draw_geometry(bx, labels=False)
    mark_origin(bx, 4.0)
    # only what is not labelled in (a): metering, diffuser, exit, coolant inlet, split note
    leader(bx, (-4.0, -3.0), (-3.0, -4.0), 'metering')
    leader(bx, (-0.5, -1.4), (1.6, -2.0), 'diffuser')
    leader(bx, (1.0, 0.0), (3.2, -0.9), 'exit')
    leader(bx, (-5.3, -3.3), (-5.7, -5.2), 'coolant inlet', color=GRN, ha='left')
    leader(bx, (-3.0, -1.9), (2.0, -3.9), 'split at $3.5D$\nalong the axis', fs=fs_s)
    # metering diameter D: dimension normal to the axis, from the METER corners (inlet face is one D long)
    p_up, p_lo = np.array(METER[0]), np.array(METER[1])
    ax_dir = (np.array(METER[2]) - p_lo) / np.hypot(*(np.array(METER[2]) - p_lo))   # unit vector along the axis
    nrm = (p_up - p_lo) / np.hypot(*(p_up - p_lo))                                  # unit normal, lower wall -> upper wall
    s_dim = 1.6                                                                   # distance along the axis from the inlet face, D
    d_lo, d_up = p_lo + s_dim * ax_dir, p_up + s_dim * ax_dir
    bx.annotate('', d_up, d_lo, arrowprops=dict(arrowstyle='<|-|>', color=K, lw=0.6, mutation_scale=5,
                                                shrinkA=0, shrinkB=0))
    bx.plot(*zip(d_up, d_up + 0.15 * nrm), color=K, lw=0.6)
    bx.text(*(d_up + 0.15 * nrm + np.array([-0.05, 0.0])), '$D$', fontsize=fs, color=K, ha='right', va='center')
    bx.text(BX0 + 0.1, -0.75, '(c)', fontsize=fs, va='center')
    bx.set_xlim(BX0, BX1)
    bx.set_ylim(BZ0, BZ1)
    bx.set_aspect('equal')
    bx.axis('off')
    fig.savefig(OUT)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
