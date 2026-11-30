"""Feedback 30 Nov 2026, item N8: turbulent Prandtl number on the standard regions and stations.

Usage: python3 fb1130_n8.py [out_txt]        (reads only; writes no figure and not data/prt_ratio_table.txt)

(1) Regional least-squares Pr_t (Equation prtR; z/D >= 0.3, masked mesh-bin sums, all bins) of the 193M DNS (b010, delete-one
    jackknife n = 10) and of the 20M LES (b006, n = 6) over x/D 4-10, 10-20 and 4-20: prt_ratio_maps.regional(lo, hi),
    the function behind the 3-10 and 10-20 values of the text (x/D in [lo, hi)).
(2) Ratio of the RANS 50M setting (0.9) and of the 20M LES Pr_t to the 193M Pr_t above z_x (z_x = data/near_wall_boundary_zx.txt) at
    x/D 5, 10, 20 and the means over 4-10, 10-20, 4-20, with delete-one jackknife standard errors: the calculation of
    prt_ratio_variants.final_figure() (final cells: Figure 8 valid region, Pr_t > 0, cell centre above z+ = 11 of the
    193M; ratio of sums with w = dx dz f over the cells of a slab |x - c| < half width) with only the ROWS changed.
    The slab of x/D = 20 is |x - 20| < 0.5; the cells end at x/D 20, so it holds the cells of x/D 19.5-20 (extent printed).
"""
import sys

import numpy as np

import prt_ratio_maps as PM
import prt_ratio_variants as V

ROWS = (('5', 5.0, 0.5), ('10', 10.0, 0.5), ('20', 20.0, 0.5), ('19.5 (text)', 19.5, 0.5),
        ('mean 4-10', 7.0, 3.0), ('mean 10-20', 15.0, 5.0), ('mean 4-20', 12.0, 8.0))


def main():
    D, L, P_D, P_L0, P_L = PM.native()
    xf, zf, Fc, M8 = PM.fig8_masks()
    xc, zc, xe, ze = D['x_D'], D['z_D'], D['x_edges'], D['z_edges']
    dr = {k: PM.lookup(xf, zf, v, xc, zc) for k, v in M8.items()}
    f8 = PM.lookup(xf, zf, Fc, xc, zc)
    with np.errstate(all='ignore'):
        ra, rb = PM.PRT_RANS / P_D, P_L / P_D
        va = dr['a'] & np.isfinite(ra) & (P_D > 0)
        vb = dr['b'] & np.isfinite(rb) & (P_D > 0) & (P_L > 0)
    zx = np.loadtxt(PM.ZXF)
    zx = (zx[:, 0], zx[:, 1])
    xl = L['x_D']
    LS = {k: np.stack([np.interp(xc, xl, L[k][:, j]) for j in range(L[k].shape[1])], 1) for k in ('A', 'B', 'C', 'E')}
    nxd, nzd = P_D.shape
    ZPL = V.zplus_limit(xc)
    cells = {}
    for k, v0, r0, PX0 in (('a', va, ra, np.full_like(P_D, PM.PRT_RANS)), ('b', vb, rb, P_L)):
        cell = []
        for i in range(nxd):
            if not (xc[i] >= PM.XMIN and xc[i] <= 20):
                continue
            j = 1
            while j < nzd and zc[j] <= PM.ZMAX:
                if dr[k][i, j]:
                    zlo = 0.0 if j == 1 else ze[j]
                    if v0[i, j] and zc[j] >= ZPL[i]:
                        cell.append((i, 0.5 * (zlo + ze[j + 1]), (ze[j + 1] - zlo), PX0[i, j], P_D[i, j], f8[i, j]))
                j += 1
        cells[k] = cell
    below_of = {k: np.array([c[1] < np.interp(xc[c[0]], *zx) for c in cells[k]]) for k in cells}
    wts = {k: np.array([(xe[c[0] + 1] - xe[c[0]]) * c[2] * (c[5] if np.isfinite(c[5]) else 0.0) for c in cells[k]]) for k in cells}
    xcell = {k: np.array([xc[c[0]] for c in cells[k]]) for k in cells}

    # per-cell (i, j) indices kept explicitly
    idx = {k: [] for k in cells}
    for k, v0 in (('a', va), ('b', vb)):
        for i in range(nxd):
            if not (xc[i] >= PM.XMIN and xc[i] <= 20):
                continue
            j = 1
            while j < nzd and zc[j] <= PM.ZMAX:
                if dr[k][i, j] and v0[i, j] and zc[j] >= ZPL[i]:
                    idx[k].append((i, j))
                j += 1
        assert len(idx[k]) == len(cells[k])
    ii = {k: np.array([a for a, _ in idx[k]]) for k in idx}
    jj = {k: np.array([b for _, b in idx[k]]) for k in idx}

    def values(k, P_Ds, P_Ls):
        pD = P_Ds[ii[k], jj[k]]
        pX = np.full(len(pD), PM.PRT_RANS) if k == 'a' else P_Ls[ii[k], jj[k]]
        return pX, pD

    def ratios(k, pX, pD):
        ok = np.isfinite(pX) & np.isfinite(pD) & (pX > 0) & (pD > 0)
        res = {}
        for below in (True, False):
            for lab, c, hw in ROWS:
                m = (np.abs(xcell[k] - c) < hw) & (below_of[k] == below) & ok
                res[(below, lab)] = (wts[k][m] * pX[m]).sum() / (wts[k][m] * pD[m]).sum()
        return res

    def jk_se(vals):
        v = np.array(vals)
        n = len(v)
        return np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))

    def les_ls(Ls):
        return {q: np.stack([np.interp(xc, Ls['x_D'], Ls[q][:, j]) for j in range(Ls[q].shape[1])], 1) for q in 'ABCE'}

    full, se193, seles = {}, {}, {}
    for k in ('a', 'b'):
        full[k] = ratios(k, *values(k, P_D, P_L))
        th = []
        for s in range(D['jk']['A'].shape[0]):
            Ds = PM.sample(D, s)
            th.append([ratios(k, *values(k, PM.prt(Ds), P_L))[key] for key in full[k]])
        se193[k] = dict(zip(full[k], jk_se(th)))
        if k == 'b':
            th = []
            for s in range(L['jk']['A'].shape[0]):
                Ls = PM.sample(L, s)
                P_Ls = PM.fields(D, Ls)[2]
                th.append([ratios(k, *values(k, P_D, P_Ls))[key] for key in full[k]])
            seles[k] = dict(zip(full[k], jk_se(th)))
    O = []
    P = O.append
    P('N8a regional Pr_t (z/D >= 0.3), masked mesh-bin sums, all bins; delete-one jackknife SE (193M n = 10, 20M LES n = 6); bins with x/D in [lo, hi)')
    P('  region        193M DNS     SE      20M LES     SE')
    for lo, hi in ((4, 10), (10, 20), (4, 20), (3, 10)):
        r = PM.regional(lo, hi)
        P(f'  x/D {lo:2d}-{hi:<2d}   {r["193M"][0]:8.3f}  {r["193M"][1]:7.3f}  {r["LES"][0]:8.3f}  {r["LES"][1]:7.3f}')
    P('N8b ratio of Pr_t to the 193M DNS above z_x (ratio of sums, final cells): RANS 50M (0.9) | SE(193M) ; 20M LES | SE(193M) SE(LES) SE(total, quadrature, records assumed independent)')
    below = False
    for lab, c, hw in ROWS:
        key = (below, lab)
        sel = (np.abs(xcell['a'] - c) < hw) & (~below_of['a'])
        st = float(np.hypot(se193['b'][key], seles['b'][key]))
        P(f'  {lab:12s} RANS/193M {full["a"][key]:.3f} +- {se193["a"][key]:.3f}   LES/193M {full["b"][key]:.3f} (SE193 {se193["b"][key]:.3f}, SE_LES {seles["b"][key]:.3f}, total {st:.3f})'
          f'   cells x/D {xcell["a"][sel].min():.2f}-{xcell["a"][sel].max():.2f}')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
