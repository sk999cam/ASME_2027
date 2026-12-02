"""Three drawing variants of Figure 10 (ratio form) for the cells of Figure 8's valid region where the least-squares Pr_t ratio is not positive
(Pr_t <= 0 in the 193M or the LES): previews planning/review/76a, 76b, 76c. Present sums (exact-station sums are used upstream of x/D 10.25 where the files exist).
  76a  those cells drawn saturated at an end of the colour scale. Convention (a choice, not a physical result): the sign of the Pr_t is ignored and the cell is
       coloured by the magnitude |Pr_t,X| / |Pr_t,193M|, saturated at the red end (10) where it is >= 1 and at the blue end (0.1) where it is < 1. The sign
       (counter-gradient flux) is lost in this picture; for the LES the signed Pr_t is interpolated linearly (not in ln) onto the 193M cells.
  76b  those cells left white with a fine black hatch (no grey).
  76c  wall-layer cells merged in z: from the wall upward, the sums A, B, C, E of neighbouring 193M z levels (and, for the LES, of the LES levels inside the
       same height interval, the LES sums interpolated linearly in x onto the 193M columns) are added until the merged Pr_t of both runs is positive; the merged
       cell is drawn as one cell. Applied below z/D = ZM; above, native cells.
usage: python3 prt_ratio_variants.py
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from cycler import cycler
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from scipy.interpolate import RegularGridInterpolator as RGI

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from functions import set_mpl_params
import prt_ratio_maps as PM

REV = '/home/sk999/Documents/ASME_2027/planning/review/'
ZM = 0.35                      # merging is applied below this height only
OKABE_ITO = PM.OKABE_ITO


def setup():
    set_mpl_params(10.0 / 22.0, grid_on=False)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    AXL, AXW, GAP, CBW, AXB, AXT = 0.55, 6.3, 0.12, 0.11, 0.45, 0.08
    AXH = AXW * PM.ZMAX / (20.0 - PM.XMIN) * 1.34       # z stretch 1.34 and gap 0.16 in: as fig_meff_maps.py, figure 2.8 in tall (owner 2026-12-02)
    FW, GAPV = 7.5, 0.16
    FH = AXB + 2 * AXH + GAPV + AXT
    fig = plt.figure(figsize=(FW, FH))
    axa = fig.add_axes([AXL / FW, (AXB + AXH + GAPV) / FH, AXW / FW, AXH / FH])
    axb = fig.add_axes([AXL / FW, AXB / FH, AXW / FW, AXH / FH], sharex=axa)
    cax = fig.add_axes([(AXL + AXW + GAP) / FW, AXB / FH, CBW / FW, (2 * AXH + GAPV) / FH])
    return fig, axa, axb, cax


def finish(fig, axa, axb, cax, im, out):
    plt.setp(axa.get_xticklabels(), visible=False)
    axb.set_xlabel(r'$x/D$', labelpad=1)
    cb = fig.colorbar(im, cax=cax)
    rt = [0.1, 0.2, 0.5, 1, 2, 5, 10]
    cb.set_ticks(np.log10(rt))
    cb.set_ticklabels([str(t) for t in rt])
    cb.set_label('ratio to 193M DNS', labelpad=2)
    fig.savefig(out, dpi=600)
    plt.close(fig)
    print('saved', out)


def frame(ax, lab, zx):
    ax.plot([PM.XMIN, 20], [0, 0], 'k', lw=1.2, clip_on=False)
    ax.set_xlim(PM.XMIN, 20)
    ax.set_ylim(0, PM.ZMAX)
    ax.set_ylabel(r'$z/D$')
    ax.plot(zx[0], zx[1], 'k', lw=0.6, zorder=5)
    ax.text(0.992, 0.08, lab, transform=ax.transAxes, ha='right', va='bottom', bbox=dict(fc='w', ec='none', pad=1.0, alpha=0.75))


def main():
    D, L, P_D, P_L0, P_L = PM.native()
    xf, zf, Fc, M8 = PM.fig8_masks()
    xc, zc, xe, ze = D['x_D'], D['z_D'], D['x_edges'], D['z_edges']
    X, Z = np.meshgrid(xc, zc, indexing='ij')
    dr = {k: PM.lookup(xf, zf, v, xc, zc) for k, v in M8.items()}
    with np.errstate(all='ignore'):
        ra, rb = PM.PRT_RANS / P_D, P_L / P_D
        va = dr['a'] & np.isfinite(ra) & (P_D > 0)
        vb = dr['b'] & np.isfinite(rb) & (P_D > 0) & (P_L > 0)
    box = (X >= PM.XMIN) & (X <= 20) & (Z <= PM.ZMAX) & (Z > 0)
    zx = np.loadtxt(PM.ZXF)
    zx = (zx[:, 0], zx[:, 1])
    ze1 = ze[1:].copy()
    ze1[0] = 0.0
    GREYC = matplotlib.colors.ListedColormap(['#d9d9d9'])
    # signed LES Pr_t on the 193M cells (linear), for 76a
    xl, zl = L['x_D'], L['z_D'][1:]
    PLs = RGI((xl, zl), PM.prt(L)[:, 1:], bounds_error=False, fill_value=None)(
        np.stack(np.meshgrid(np.clip(xc, xl[0], xl[-1]), np.clip(zc, zl[0], zl[-1]), indexing='ij'), -1))
    nrm = Normalize(-1, 1)
    # ---------- 76a, 76b
    for tag in ('a', 'b'):
        fig, axa, axb, cax = setup()
        im = None
        for ax, k, v, r, lab, PX in ((axa, 'a', va, ra, '(a) RANS 50M', np.full_like(P_D, PM.PRT_RANS)), (axb, 'b', vb, rb, '(b) 20M LES', PLs)):
            exc = dr[k] & ~v & box
            ax.pcolormesh(xe, ze1, np.ma.masked_where(dr[k][:, 1:], np.ones(v[:, 1:].shape)).T, cmap=GREYC, rasterized=True)   # not valid in Figure 8: grey
            lg = np.where(v, np.log10(np.where(v, r, 1.0)), np.nan)
            if tag == 'a':
                with np.errstate(all='ignore'):
                    mag = np.abs(PX) / np.abs(P_D)
                ok = exc & np.isfinite(mag) & (mag > 0)
                lg = np.where(ok, np.where(mag >= 1, 1.0, -1.0), lg)
                print(f'76a panel ({k}): exception cells {exc.sum()}, drawn saturated {ok.sum()} (red {(ok & (mag >= 1)).sum()}, blue {(ok & (mag < 1)).sum()}), undefined (|Pr_t,193M| = 0 or non-finite) {(exc & ~ok).sum()}')
            im = ax.pcolormesh(xe, ze1, np.ma.masked_invalid(lg[:, 1:]).T, cmap='bwr', norm=nrm, rasterized=True)
            if tag == 'b':
                ax.pcolormesh(xe, ze1, np.ma.masked_where(~exc[:, 1:], np.ones(v[:, 1:].shape)).T,
                              cmap=matplotlib.colors.ListedColormap(['white']), rasterized=True)
                cs = ax.contourf(xc, zc, exc.T.astype(float), levels=[0.5, 1.5], colors=['none'], hatches=['//////'])
                for c in cs.collections if hasattr(cs, 'collections') else [cs]:
                    c.set_edgecolor('k')
                    c.set_linewidth(0.0)
            frame(ax, lab, zx)
        finish(fig, axa, axb, cax, im, REV + f'76{tag}_fig_prt_ratio_' + ('saturated' if tag == 'a' else 'hatched') + '.png')
    # ---------- 76c
    fig, axa, axb, cax = setup()
    # LES sums interpolated linearly in x onto the 193M columns
    LS = {k: np.stack([np.interp(xc, xl_all := L['x_D'], L[k][:, j]) for j in range(L[k].shape[1])], 1) for k in ('A', 'B', 'C', 'E')}
    zlc, zle = L['z_D'], L['z_edges']
    nxd, nzd = P_D.shape
    for ax, k, lab in ((axa, 'a', '(a) RANS 50M'), (axb, 'b', '(b) 20M LES')):
        polys, cols, heights, nfail, nmerged_rows, nwall_rows = [], [], [], 0, 0, 0
        iM = int(np.searchsorted(zc, ZM))                     # first row not merged
        cs = {q: np.cumsum(D[q], axis=1) for q in 'ABCE'}
        for i in range(nxd):
            if not (xe[i] >= PM.XMIN - 1e-9 and xe[i + 1] <= 20 + 1e-9):
                continue
            j = 1
            while j < iM:
                if not dr[k][i, j]:
                    j += 1
                    continue
                j1 = j
                done = False
                while j1 < iM:
                    sD = [cs[q][i, j1] - cs[q][i, j - 1] for q in 'ABCE']
                    with np.errstate(all='ignore'):
                        pD = (sD[0] / sD[1]) / (sD[2] / sD[3])
                    zlo, zhi = (0.0 if j == 1 else ze[j]), ze[j1 + 1]
                    if k == 'a':
                        ok = np.isfinite(pD) and pD > 0
                        val = PM.PRT_RANS / pD if ok else np.nan
                    else:
                        sel = np.where((zlc[:] > 0) & (zlc >= zlo - 1e-12) & (zlc < zhi))[0]
                        if sel.size == 0:
                            sel = np.array([np.abs(zlc[1:] - 0.5 * (zlo + zhi)).argmin() + 1])
                        sL = [LS[q][i, sel].sum() for q in 'ABCE']
                        with np.errstate(all='ignore'):
                            pL = (sL[0] / sL[1]) / (sL[2] / sL[3])
                        ok = np.isfinite(pD) and pD > 0 and np.isfinite(pL) and pL > 0
                        val = pL / pD if ok else np.nan
                    if ok:
                        done = True
                        break
                    j1 += 1
                if done:
                    zlo = 0.0 if j == 1 else ze[j]
                    polys.append([(xe[i], zlo), (xe[i + 1], zlo), (xe[i + 1], ze[j1 + 1]), (xe[i], ze[j1 + 1])])
                    cols.append(np.log10(val))
                    if j1 > j:
                        heights.append(ze[j1 + 1] - zlo)
                        nmerged_rows += j1 - j + 1
                    j = j1 + 1
                else:
                    nfail += 1
                    break
        ax.pcolormesh(xe, ze1, np.ma.masked_where(dr[k][:, 1:], np.ones((nxd, nzd - 1))).T, cmap=GREYC, rasterized=True)
        rowsel = np.zeros_like(P_D, bool)
        rowsel[:, iM:] = True
        vv = (va if k == 'a' else vb) & rowsel
        lg = np.where(vv, np.log10(np.where(vv, ra if k == 'a' else rb, 1.0)), np.nan)
        im = ax.pcolormesh(xe, ze1, np.ma.masked_invalid(lg[:, 1:]).T, cmap='bwr', norm=nrm, rasterized=True)
        pc = PolyCollection(polys, array=np.array(cols), cmap='bwr', norm=nrm, edgecolors='face', linewidths=0.0, rasterized=True)
        ax.add_collection(pc)
        frame(ax, lab, zx)
        h = np.array(heights)
        base = int(((dr[k] & box & (Z < 0.1)).sum()))
        print(f'76c panel ({k}): {len(polys)} cells below z/D {ZM}; merged cells (more than one 193M level): {h.size}, rows merged {nmerged_rows}; '
              f'merged cell thickness z/D: median {np.median(h):.3f}, 90 % {np.percentile(h, 90):.3f}, max {h.max():.3f}; '
              f'columns left undefined (no positive merged value below z/D {ZM}): {nfail}; wall-layer (z/D < 0.1) native rows in the region {base}')
    finish(fig, axa, axb, cax, im, REV + '76c_fig_prt_ratio_merged.png')


RHO_INF, P_EXIT, R_GAS = 0.88918, 76596.2, 287.143
U_INF, DT0 = 86.2812, 300.0 - 199.02
D_M = 0.00775                                              # hole diameter, m
WALLDIR = '/mnt/Elements/DNS/analysis/asme2027_figs'
ZPLUS = 11.0
OUTLINE_LEVEL = 3.0            # ratio level of the dashed outline round the near-hole region in panel (a) of Figure 10


def zplus_limit(xq, width=1.0):
    """z/D of z+ = 11 of the 193M DNS at the x/D values xq. Viscous length l_nu = nu_w / u_tau from the mean wall shear (C_f, u_e) and the wall temperature (eta of the
    plate) of the 193M b010, averaged per x slab of `width` D over the span with equal weight per 0.1 D x 0.2 D cell (as wall_units() of fig_prt_classic_span.py, which
    gives one value per region x/D 3-10 and 10-20), then interpolated linearly in x to the slab centres."""
    b = np.load(f'{WALLDIR}/bl_extract/c193b_b010.npz')
    p = np.load(f'{WALLDIR}/fig_eta_wall/plate_193M_b010.npz')
    Tw = 300.0 - p['e'] * DT0
    c1 = 2.5e-4 * 296.296 ** -1.5 * (296.296 + 110.4)
    mu = c1 * Tw ** 1.5 / (Tw + 110.4)
    rho = P_EXIT / (R_GAS * Tw)
    tau = b['cf'] * 0.5 * RHO_INF * (b['ue'] * U_INF) ** 2
    xs, ls = [], []
    for lo in np.arange(2.0, 20.0, width):
        s = (b['x'] >= lo) & (b['x'] < lo + width) & (b['cf'] > 0)
        inv = np.unique(np.floor(b['x'][s] * 10).astype(int) * 100 + np.floor((b['y'][s] + 3) * 5).astype(int), return_inverse=True)[1]
        cnt = np.bincount(inv)
        mean = lambda a: (np.bincount(inv, a[s]) / cnt).mean()
        t_, r_, m_ = mean(tau), mean(rho), mean(mu)
        xs.append(lo + 0.5 * width)
        ls.append(m_ / r_ / np.sqrt(t_ / r_) / D_M)
    return ZPLUS * np.interp(xq, xs, ls)


def final_figure(out):
    """Default Figure 10: ratio maps, no merging. A native cell is drawn where it lies in Figure 8's valid region, Pr_t is positive in the 193M DNS (and, in panel b,
    in the LES) and its centre lies above z+ = 11 of the 193M DNS (zplus_limit()). Every other cell is grey (the grey of Figure 8)."""
    D, L, P_D, P_L0, P_L = PM.native()
    xf, zf, Fc, M8 = PM.fig8_masks()
    xc, zc, xe, ze = D['x_D'], D['z_D'], D['x_edges'], D['z_edges']
    X, Z = np.meshgrid(xc, zc, indexing='ij')
    dr = {k: PM.lookup(xf, zf, v, xc, zc) for k, v in M8.items()}
    f8 = PM.lookup(xf, zf, Fc, xc, zc)
    with np.errstate(all='ignore'):
        ra, rb = PM.PRT_RANS / P_D, P_L / P_D
        va = dr['a'] & np.isfinite(ra) & (P_D > 0)
        vb = dr['b'] & np.isfinite(rb) & (P_D > 0) & (P_L > 0)
    box = (X >= PM.XMIN) & (X <= 20) & (Z <= PM.ZMAX) & (Z > 0)
    zx = np.loadtxt(PM.ZXF)
    zx = (zx[:, 0], zx[:, 1])
    ze1 = ze[1:].copy()
    ze1[0] = 0.0
    xl = L['x_D']
    zlc = L['z_D']
    LS = {k: np.stack([np.interp(xc, xl, L[k][:, j]) for j in range(L[k].shape[1])], 1) for k in ('A', 'B', 'C', 'E')}
    cs = {q: np.cumsum(D[q], axis=1) for q in 'ABCE'}
    nxd, nzd = P_D.shape
    ZPL = zplus_limit(xc)                                   # z/D of z+ = 11 of the 193M DNS at each cell column
    GREYC = matplotlib.colors.ListedColormap(['#d9d9d9'])
    nrm = Normalize(-1, 1)
    fig, axa, axb, cax = setup()
    stats, cells = {}, {}
    for ax, k, lab, v0, r0, PX0 in ((axa, 'a', '(a) RANS 50M', va, ra, np.full_like(P_D, PM.PRT_RANS)), (axb, 'b', '(b) 20M LES', vb, rb, P_L)):
        polys, cols, cell = [], [], []
        covered = np.zeros(P_D.shape, bool)
        heights, nfail, heights_ext = [], 0, []
        for i in range(nxd):
            if not (xc[i] >= PM.XMIN and xc[i] <= 20):
                continue
            j = 1
            while j < nzd and zc[j] <= PM.ZMAX:
                if not dr[k][i, j]:
                    j += 1
                    continue
                zlo = 0.0 if j == 1 else ze[j]
                if v0[i, j] and zc[j] >= ZPL[i]:      # drawn: Pr_t > 0 in the 193M DNS (and the LES in panel b) and cell centre above z+ = 11
                    polys.append([(xe[i], zlo), (xe[i + 1], zlo), (xe[i + 1], ze[j + 1]), (xe[i], ze[j + 1])])
                    cols.append(np.log10(r0[i, j]))
                    cell.append((i, 0.5 * (zlo + ze[j + 1]), (ze[j + 1] - zlo), PX0[i, j], P_D[i, j], f8[i, j], (i, j, j, None, False)))
                    covered[i, j] = True
                j += 1
        # no merging: every cell that is not drawn stays grey (Pr_t not positive, or centre below z+ = 11 of the 193M DNS)
        grey = box & ~covered
        npos = int((dr[k] & ~v0 & box).sum())
        nzp = int((dr[k] & v0 & (Z < ZPL[:, None]) & box).sum())
        stats[k] = dict(n=len(polys), grey=int(grey.sum()), valid=int((dr[k] & box).sum()), nan=int(np.sum(~np.isfinite(cols))))
        print(f'panel ({k}): cells in x/D 4-20, z/D 0-2: {int(box.sum())}; of Figure 8 valid region {stats[k]["valid"]}; drawn {len(polys)}; grey {stats[k]["grey"]} '
              f'(of the valid region: Pr_t not positive {npos}, below z+ = 11 {nzp}); NaN colour values {stats[k]["nan"]}')
        ax.set_facecolor(GREYC.colors[0])
        ax.pcolormesh(xe, ze1, np.ma.masked_where(dr[k][:, 1:], np.ones((nxd, nzd - 1))).T, cmap=GREYC, rasterized=True)     # Figure 8's own grey
        pc = PolyCollection(polys, array=np.array(cols), cmap='bwr', norm=nrm, edgecolors='face', linewidths=0.15, rasterized=True)
        ax.add_collection(pc)
        frame(ax, lab, zx)
        if k == 'a':
            # thin dashed contour of the ratio at OUTLINE_LEVEL round the near-hole region of high ratio (connected region of drawn cells
            # with ratio >= level that contains the ratio maximum); the mean ratio inside (area-weighted over the drawn cells) is printed
            from scipy import ndimage
            rr = np.where(covered, r0, 0.0)
            lab_, _ = ndimage.label(rr >= OUTLINE_LEVEL)
            seed = np.unravel_index(np.nanargmax(np.where(covered, r0, -np.inf)), rr.shape)
            comp = lab_ == lab_[seed]
            ax.contour(xc, zc, np.where(comp, 1.0, 0.0).T, levels=[0.5], colors='k', linewidths=0.5, linestyles='--', zorder=6)
            xw = np.diff(xe)
            dzr = np.r_[0.0, ze[2:nzd + 1] - np.r_[0.0, ze[2:nzd]]]      # thickness of row j (row 1 starts at the wall); row 0 has no area
            w_in = comp * xw[:, None] * dzr[None, :]
            m_in = (w_in * np.where(comp, r0, 0.0)).sum() / w_in.sum()
            print(f'OUTLINE panel (a): level {OUTLINE_LEVEL}; region x/D {xc[comp.any(1)].min():.2f}-{xc[comp.any(1)].max():.2f}, '
                  f'z/D {zc[comp.any(0)].min():.2f}-{zc[comp.any(0)].max():.2f}; area {w_in.sum():.3f} D^2; cells {int(comp.sum())}; '
                  f'area-weighted mean ratio {m_in:.2f}; geometric mean {np.exp((w_in * np.log(np.where(comp, r0, 1.0))).sum() / w_in.sum()):.2f}')
        cells[k] = cell
        im = pc
    finish(fig, axa, axb, cax, im, out)
    # table on the final cells (ratio of sums over the drawn cells of the layer, w = dx dz f)
    T = ['# Pr_t of the RANS 50M and the 20M LES against the 193M reference (b010): ratio below and above z_x, x/D 4-20  (Figure 10, final cells)',
         '# Cells: 193M native cells (exact-station sums upstream of x/D 10.25, mesh-bin sums downstream); no merging: cells with Pr_t not positive (193M or LES) or',
         '# with the centre below z+ = 11 of the 193M DNS (zplus_limit()) are not drawn and are dropped from the sums. RANS 50M: Pr_t = 0.9.',
         '# ratio = sum(w Pr_X) / sum(w Pr_193) over the cells of the layer (cell centre below / above z_x), w = dx dz f (dz = cell thickness, f = Figure 8 valid fraction),',
         '# slabs of 1 D in x (|x - centre| < 0.5 D); mean 4-20 = one slab. z_x = data/near_wall_boundary_zx.txt.',
         '# SE = delete-one jackknife, SE = sqrt((n-1)/n sum (theta_i - mean)^2), theta = the ratio recomputed per delete-one sample with the cell set, merged cells, w and z_x of the',
         '# full record held fixed. 193M: 10 flow-through records (SE from the 193M samples, RANS value fixed at 0.9 and LES at its full record). 20M LES: 6 records (SE from the',
         '# LES samples, 193M at its full record). SE(total) of the LES/193M ratio = sqrt(SE(193M)^2 + SE(LES)^2): ASSUMES the 193M and LES records independent (no covariance term).',
         '# A cell whose sample Pr_t (193M, or LES in the LES samples) is not finite and positive is dropped from both sums of that sample; counts printed on stdout.']
    below_of = {k: np.array([c[1] < np.interp(xc[c[0]], *zx) for c in cells[k]]) for k in cells}
    wts = {k: np.array([(xe[c[0] + 1] - xe[c[0]]) * c[2] * (c[5] if np.isfinite(c[5]) else 0.0) for c in cells[k]]) for k in cells}
    xcell = {k: np.array([xc[c[0]] for c in cells[k]]) for k in cells}
    ROWS = (('5.0', 5.0, 0.5), ('10.0', 10.0, 0.5), ('19.5', 19.5, 0.5), ('mean 4-20', 12.0, 8.0))

    def cell_values(k, Ds, Ls, P_Ds, P_Ls, LSs):
        """(pX, pD) of every cell of panel k for the sums Ds (193M) and Ls (LES); cell structure fixed."""
        csd = {q: np.cumsum(Ds[q], axis=1) for q in 'ABCE'}
        pX = np.empty(len(cells[k]))
        pD = np.empty(len(cells[k]))
        with np.errstate(all='ignore'):
            for n, c in enumerate(cells[k]):
                i, j, j1, sel, merged = c[6]
                if not merged:
                    pD[n] = P_Ds[i, j]
                    pX[n] = PM.PRT_RANS if k == 'a' else P_Ls[i, j]
                else:
                    sD = [csd[q][i, j1] - csd[q][i, j - 1] for q in 'ABCE']
                    pD[n] = (sD[0] / sD[1]) / (sD[2] / sD[3])
                    if k == 'a':
                        pX[n] = PM.PRT_RANS
                    else:
                        sL = [LSs[q][i, sel].sum() for q in 'ABCE']
                        pX[n] = (sL[0] / sL[1]) / (sL[2] / sL[3])
        return pX, pD

    def ratios(k, pX, pD):
        """{(below, label): ratio of sums}, cells with non-finite or non-positive pX or pD dropped; also the number dropped per row."""
        ok = np.isfinite(pX) & np.isfinite(pD) & (pX > 0) & (pD > 0)
        res, nd = {}, {}
        for below in (True, False):
            for lab, c, hw in ROWS:
                m = (np.abs(xcell[k] - c) < hw) & (below_of[k] == below)
                mm = m & ok
                res[(below, lab)] = (wts[k][mm] * pX[mm]).sum() / (wts[k][mm] * pD[mm]).sum()
                nd[(below, lab)] = int(m.sum() - mm.sum())
        return res, nd

    def jk_se(vals):
        v = np.array(vals)
        n = len(v)
        return np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))

    def les_ls(Ls):
        return {q: np.stack([np.interp(xc, Ls['x_D'], Ls[q][:, j]) for j in range(Ls[q].shape[1])], 1) for q in 'ABCE'}

    full, se193, seles, dropped = {}, {}, {}, {}
    for k in ('a', 'b'):
        pX0, pD0 = cell_values(k, D, L, P_D, P_L, LS)
        full[k], nd0 = ratios(k, pX0, pD0)
        assert sum(nd0.values()) == 0, 'full-record cells must all be valid'
        th, nds = [], []
        for s in range(D['jk']['A'].shape[0]):                       # 193M delete-one samples (LES, RANS fixed)
            Ds = PM.sample(D, s)
            r, nd = ratios(k, *cell_values(k, Ds, L, PM.prt(Ds), P_L, LS))
            th.append([r[key] for key in full[k]])
            nds.append(nd)
        se193[k] = dict(zip(full[k], jk_se(th)))
        dropped[(k, '193M')] = {key: max(n_[key] for n_ in nds) for key in full[k]}
        if k == 'b':
            th, nds = [], []
            for s in range(L['jk']['A'].shape[0]):                   # LES delete-one samples (193M fixed)
                Ls = PM.sample(L, s)
                P_Ls = PM.fields(D, Ls)[2]
                r, nd = ratios(k, *cell_values(k, D, Ls, P_D, P_Ls, les_ls(Ls)))
                th.append([r[key] for key in full[k]])
                nds.append(nd)
            seles[k] = dict(zip(full[k], jk_se(th)))
            dropped[(k, 'LES')] = {key: max(n_[key] for n_ in nds) for key in full[k]}
    for lay, below in (('BELOW z_x (near-wall layer)', True), ('ABOVE z_x (to z/D = 2)', False)):
        T += ['', f'{lay}: ratio of sums, jackknife SE',
              '        x/D        RANS 50M / 193M      SE   20M LES / 193M   SE(193M)   SE(LES)   SE(total)   max cells dropped in a sample: RANS-193M, LES-193M, LES-LES']
        for lab, c, hw in ROWS:
            key = (below, lab)
            st = float(np.hypot(se193['b'][key], seles['b'][key]))
            T.append(f'  {lab:>10}   {full["a"][key]:14.3f}   {se193["a"][key]:6.3f}   {full["b"][key]:14.3f}   {se193["b"][key]:8.3f}   '
                     f'{seles["b"][key]:7.3f}   {st:9.3f}   {dropped[("a", "193M")][key]:6d} {dropped[("b", "193M")][key]:6d} {dropped[("b", "LES")][key]:6d}')
    # regional Pr_t of the masked mesh-bin sums (193M and LES), z/D >= 0.3, same selection as the volume-summed Pr_t of fig_prt_classic_span.py
    T += ['', '# Regional Pr_t = (sum A / sum B) / (sum C / sum E) of the masked mesh-bin sums, all bins (no f cut), z/D >= 0.3; delete-one jackknife SE (193M n = 10, 20M LES n = 6)',
          'region          193M     SE(193M)    20M LES  SE(LES)']
    for lo, hi in ((3, 10), (10, 20)):
        r = PM.regional(lo, hi)
        T.append(f'x/D {lo:>2}-{hi:<2}   {r["193M"][0]:8.3f}   {r["193M"][1]:8.3f}   {r["LES"][0]:8.3f}   {r["LES"][1]:8.3f}')
    open(PM.TAB, 'w').write('\n'.join(T) + '\n')
    print('\n'.join(T))
    return stats


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'variants':
        main()
    else:
        final_figure(sys.argv[1] if len(sys.argv) > 1 else '/home/sk999/Documents/ASME_2027/figures/fig_prt_classic_span.png')
