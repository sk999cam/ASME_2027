"""Figure 10, ratio form (counterpart of Figure 8 = fig_meff_maps.py): Pr_t of a simulation divided by the Pr_t of the 193M 3DNS.

Called by fig_prt_classic_span.py when PRT_RATIO=1 (default); also runnable alone: python3 prt_ratio_maps.py [OUT.png]

Quantity: per cell, Pr_t = (A/B)/(C/E) of the masked least-squares sums (193M |S*| D/U_inf > 0.05 applied point by point before the y-sum),
  193M b010: n8_lsq_c193b_b010_meshbins_smask_jk.npz (full record = ..._smask_full_jk.npz, plus ten delete-one samples jk_A..jk_E),
  20M LES b006: n8_lsq_c20bw_b006_meshbins_smask_jk.npz.
  (a) RANS 50M: Pr_t = 0.9 everywhere (base run) divided by Pr_t of the 193M, on the native 193M cells (no interpolation).
  (b) 20M LES / 193M: Pr_t of the LES on its native bins, interpolated bilinearly in x and z (in ln Pr_t) onto the native 193M cell centres
      (query clamped to the LES z levels above the wall), ratio formed there. Native cells: 193M mesh bins (0.02 D upstream of x/D 10.25, one per
      mesh line downstream) by the 163 mesh levels; the thin merged 193M bin at x/D 10.15 is replaced by its neighbours (as Figure 8). No smoothing.
Grey = exactly the grey of Figure 8 for the same panel, rebuilt from the arrays of fig_meff_maps.py (point-file conditional valid fraction f >= 0.2
with complete span, manual jet-edge wedge, ratio of ITS quantity > 0: RANS/193M eddy viscosity for (a), 20M LES/193M eddy viscosity (cy_mu_mean on
0.1 D bins, exact-station means at x/D 3.4-10.2) for (b)), looked up at the cell centres. Single exception: a cell with Pr_t <= 0 in the 193M or the
LES (or a ln interpolation that touches such a value) has no defined ratio (Figure 8's own rule 'mean <= 0') and is grey.
z_x: data/near_wall_boundary_zx.txt. Table (data/prt_ratio_table.txt): ratio = sum(w Pr_X) / sum(w Pr_193) over the drawn cells of the layer,
w = dx dz f (f = Figure 8's valid fraction), as data/meff_les_table.txt.
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from cycler import cycler
from matplotlib.colors import Normalize
from scipy.interpolate import RegularGridInterpolator as RGI

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from functions import set_mpl_params
import _meff_factor_cond as FC
import _meff_span_split as SS2

N8 = '/mnt/Elements/DNS/analysis/asme2027_figs/n8_lsq/'
F193 = N8 + 'n8_lsq_c193b_b010_meshbins_smask_jk.npz'      # full-record arrays identical to ..._smask_full_jk.npz; adds jk_A..jk_E [10, nx, nz]
FLES = N8 + 'n8_lsq_c20bw_b006_meshbins_smask_jk.npz'
JKQ = ('A', 'B', 'C', 'E')
ZXF = os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt')
TAB = os.path.join(HERE, 'data', 'prt_ratio_table.txt')
FMIN = 0.2
XMIN, ZMAX = 4.0, 2.0
PRT_RANS = 0.9
JET = (3.0, 1.15, 4.25, 1.41)
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
KEYS = ('A', 'B', 'C', 'E', 'N', 'N_all')


def load(path, fix=False):
    d = np.load(path)
    out = {k: d[k].astype(np.float64) for k in KEYS}
    out.update(x_edges=d['x_edges'].astype(np.float64), z_D=d['z_D'], z_edges=d['z_edges'].astype(np.float64), x_D=d['x_D'])
    if 'jk_A' in d.files:                                  # delete-one sums [n_sample, nx, nz]
        out['jk'] = {q: d['jk_' + q].astype(np.float64) for q in JKQ}
    if fix:
        xs = out['x_D']
        jb = int(np.abs(xs - 10.15).argmin())
        wid = np.diff(out['x_edges'])
        if wid[jb] > 0.035:           # merged thin bin at the block interface (0.04 D wide, interface nodes counted twice): replace by the neighbours
            t = (xs[jb] - xs[jb - 1]) / (xs[jb + 1] - xs[jb - 1])
            for k in KEYS:
                a = out[k]
                a[jb] = ((1 - t) * a[jb - 1] / wid[jb - 1] + t * a[jb + 1] / wid[jb + 1]) * wid[jb]
            for a in out.get('jk', {}).values():
                a[:, jb] = ((1 - t) * a[:, jb - 1] / wid[jb - 1] + t * a[:, jb + 1] / wid[jb + 1]) * wid[jb]
    return out


def sample(R, s):
    """copy of a sums dict R with A, B, C, E replaced by delete-one sample s (needs R['jk'])."""
    o = dict(R)
    for q in JKQ:
        o[q] = R['jk'][q][s]
    return o


def prt(o):
    with np.errstate(all='ignore'):
        return (o['A'] / o['B']) / (o['C'] / o['E'])


def rebin(d, dx):
    xe = np.arange(-2.0 - dx / 2, 20.0 + dx, dx)
    W = SS2._rebin_matrix(d['x_edges'], xe)
    o = {k: W @ d[k] for k in KEYS}
    o['xe'], o['xc'] = xe, 0.5 * (xe[1:] + xe[:-1])
    return o


def z_interp(P, zl, zq):
    """linear in z (axis 1) of P[nx, nzl] onto zq, query clamped to the range of zl (coarse-cell route, used only for the resolution comparison)."""
    q = np.clip(zq, zl[0], zl[-1])
    i1 = np.clip(np.searchsorted(zl, q), 1, len(zl) - 1)
    i0 = i1 - 1
    t = (q - zl[i0]) / (zl[i1] - zl[i0])
    return (1 - t)[None, :] * P[:, i0] + t[None, :] * P[:, i1]


def with_exact(d, run):
    """Upstream of x/D 10.25 replace the mesh-bin columns by exact-station sums when the data session's files are present:
    <N8>/n8_lsq_<run>_exact_x_smask*_jk.npz (stations x/D 3.4-10.25; sums A, B, C, E (+ N, N_all or f) per station and z level).
    Falls back to the mesh-bin sums with a printed notice if the file is absent or its keys are not recognised.
    The key names are a guess until the first file lands (x_D / x / x_st / stations for the coordinates; arrays [nstation, nz] or [nz, nstation])."""
    import glob
    fs = sorted(glob.glob(os.path.join(os.environ.get('PRT_EXACT_DIR', N8), f'n8_lsq_{run}_exact_x_smask*_jk.npz')))
    if not fs:
        print(f'NOTICE: no exact-station sums for {run} (n8_lsq_{run}_exact_x_smask*_jk.npz); mesh-bin sums used upstream of x/D 10.25 (aliasing present)')
        return d
    fs = [f for f in fs if 'full' not in os.path.basename(f)] or fs
    e = np.load(fs[0])
    xk = next((k for k in ('x_st', 'x_D', 'x', 'stations', 'x_station') if k in e.files), None)
    if xk is None or not all(k in e.files for k in ('A', 'B', 'C', 'E')):
        print(f'NOTICE: {os.path.basename(fs[0])} has keys {e.files}: not recognised, mesh-bin sums used')
        return d
    xs = e[xk].astype(np.float64)
    nz = len(d['z_D'])
    ze = e['z_D'].astype(np.float64) if 'z_D' in e.files else d['z_D']
    iz = np.abs(ze[:, None] - d['z_D'][None, :]).argmin(1)                  # the exact files hold the z levels up to z/D 2.4 only: map by value
    assert np.abs(ze - d['z_D'][iz]).max() < 1e-6, 'z levels of the exact-station file are not levels of the mesh-bin file'
    arr = {}
    for k in ('A', 'B', 'C', 'E', 'N', 'N_m', 'N_all', 'f'):
        if k in e.files:
            a = e[k].astype(np.float64)
            a = a if a.shape == (len(xs), len(ze)) else a.T
            full = np.full((len(xs), nz), np.nan if k in ('A', 'B', 'C', 'E') else 0.0)
            full[:, iz] = a
            arr[k] = full
    if 'N_m' in arr:
        arr['N'] = arr.pop('N_m')
    if 'N' not in arr:
        arr['N'] = arr.pop('f') if 'f' in arr else np.ones_like(arr['A'])
        arr['N_all'] = np.ones_like(arr['A'])
    arr.pop('f', None)
    keep = (d['x_D'] < xs.min() - 1e-6) | (d['x_D'] > xs.max() + 1e-6)
    xc = np.concatenate([d['x_D'][keep], xs])
    o = np.argsort(xc)
    out = dict(d)
    out.pop('jk', None)
    if 'jk' in d and all('jk_' + q in e.files for q in JKQ):      # delete-one sums: exact-station columns spliced the same way
        out['jk'] = {}
        for q in JKQ:
            a = e['jk_' + q].astype(np.float64)
            a = a if a.shape[1:] == (len(xs), len(ze)) else a.transpose(0, 2, 1)
            full = np.full((a.shape[0], len(xs), nz), np.nan)
            full[:, :, iz] = a
            out['jk'][q] = np.concatenate([d['jk'][q][:, keep], full], axis=1)[:, o]
    for k in KEYS:
        out[k] = np.concatenate([d[k][keep], arr[k]], axis=0)[o]
    out['x_D'] = xc[o]
    out['x_edges'] = np.r_[d['x_edges'][0], 0.5 * (out['x_D'][1:] + out['x_D'][:-1]), d['x_edges'][-1]]
    print(f'exact-station sums for {run}: {os.path.basename(fs[0])}, {len(xs)} stations x/D {xs.min():.2f}-{xs.max():.2f} replace {int((~keep).sum())} mesh-bin columns')
    return out


def native():
    D = with_exact(load(F193, fix=True), 'c193b_b010')
    L = with_exact(load(FLES), 'c20bw_b006')
    return (D, L) + fields(D, L)


def fields(D, L):
    """193M Pr_t on its native cells, LES Pr_t on its native cells, and the LES interpolated onto the 193M cell centres (used for the full record and per delete-one sample)."""
    P_D = prt(D)
    P_L0 = prt(L)                                          # LES native, [nx_L, nz_L]
    lnP = np.where(np.isfinite(P_L0) & (P_L0 > 0), np.log(np.where(P_L0 > 0, P_L0, 1.0)), np.nan)
    xl, zl = L['x_D'], L['z_D'][1:]
    ip = RGI((xl, zl), lnP[:, 1:], bounds_error=False, fill_value=None)
    xq, zq = D['x_D'], D['z_D']
    q = np.stack(np.meshgrid(np.clip(xq, xl[0], xl[-1]), np.clip(zq, zl[0], zl[-1]), indexing='ij'), -1)
    with np.errstate(all='ignore'):
        P_L = np.exp(ip(q))                                # NaN where a contributing corner is not positive
    return P_D, P_L0, P_L


def regional(lo, hi, zmin=0.3):
    """Regional Pr_t of the masked mesh-bin sums (all bins, no f cut), z/D >= zmin, x/D in [lo, hi), and its delete-one jackknife SE
    (SE = sqrt((n-1)/n sum (theta_i - mean)^2), Pr_t recomputed per sample). Returns {'193M': (value, SE, n), 'LES': (...)}.
    Same selection as the volume-summed Pr_t printed by fig_prt_classic_span.py."""
    out = {}
    for nm, path in (('193M', F193), ('LES', FLES)):
        d = np.load(path)
        sx = (d['x_D'] >= lo) & (d['x_D'] < hi)
        sz = d['z_D'] >= zmin
        t = [d[q].astype(np.float64)[np.ix_(sx, sz)].sum() for q in JKQ]
        v = (t[0] / t[1]) / (t[2] / t[3])
        s = [d['jk_' + q].astype(np.float64)[:, sx][:, :, sz].sum((1, 2)) for q in JKQ]
        th = (s[0] / s[1]) / (s[2] / s[3])
        n = len(th)
        out[nm] = (v, float(np.sqrt((n - 1) / n * ((th - th.mean()) ** 2).sum())), n)
    return out


def fig8_masks():
    """grey/drawn masks of Figure 8 per panel on its (x, z) grid (point-file grid 0.05 D x 0.01 D), rebuilt from the arrays of fig_meff_maps.py."""
    xf, zf, Fc, nfc, nvc, CC = FC.get(0.05)
    XF, ZF = np.meshgrid(xf, zf)
    avail = (nfc >= 119) & (ZF > 0)
    zline = JET[1] + (JET[3] - JET[1]) * (XF - JET[0]) / (JET[2] - JET[0])
    JETM = (XF >= JET[0] - 1e-9) & (XF <= JET[2]) & (ZF > zline)
    ab = (avail & (Fc < FMIN)) | (JETM & avail)
    with np.errstate(all='ignore'):
        RMU = CC['muR'] / CC['muD']
    # panel (b): ratio of cy_mu_mean (20M LES / 193M) on 0.1 D bins with exact-station means at x/D 3.4-10.2, interpolated onto this grid
    k0 = dict(SS2.KEYS)
    SS2.KEYS = dict(mu='cy_mu_mean', rho='cy_rho_mean', k='cy_sqrtk_mean', L='cy_Leff_mean', c='cy_cos_mean')
    try:
        G = SS2.load(case='C20bW', exact=os.environ.get('F14_EXACT', '1') == '1')
    finally:
        SS2.KEYS = k0
    with np.errstate(all='ignore'):
        rl = G['R']['mu'] / G['D']['mu']
    ip = RGI((G['zc'], G['xc']), rl, bounds_error=False, fill_value=None, method='linear')
    RLES = ip(np.stack(np.meshgrid(np.clip(zf, G['zc'][0], G['zc'][-1]), np.clip(xf, G['xc'][0], G['xc'][-1]), indexing='ij'), -1))
    out = {}
    for nm, r in (('a', RMU), ('b', RLES)):
        defined = np.isfinite(r) & (r > 0)
        grey = avail & (ab | ~defined)
        out[nm] = avail & ~grey
    return xf, zf, Fc, out


def lookup(xf, zf, arr, xc, zc):
    ix = np.abs(xf[:, None] - xc[None, :]).argmin(0)
    iz = np.abs(zf[:, None] - zc[None, :]).argmin(0)
    return arr[np.ix_(iz, ix)].T                           # [nx, nz]


def roughness(lnr, x, z, xr, zr=(0.3, 1.5)):
    """rms second difference in x (index) of ln ratio at fixed z over the columns in xr, rows with 5 consecutive finite values."""
    sel = np.nonzero((x >= xr[0]) & (x < xr[1]))[0]
    zs = (z >= zr[0]) & (z <= zr[1])
    a = lnr[sel][:, zs]
    d2 = a[:-2] - 2 * a[1:-1] + a[2:]
    d2 = d2[np.isfinite(d2)]
    return np.sqrt((d2 ** 2).mean()), len(d2), float(np.median(np.diff(x[sel])))


def make(out, check=None):
    D, L, P_D, P_L0, P_L = native()
    xf, zf, Fc, M8 = fig8_masks()
    xc, zc = D['x_D'], D['z_D']
    xe, ze = D['x_edges'], D['z_edges']
    ze1 = ze[1:].copy()
    ze1[0] = 0.0
    X, Z = np.meshgrid(xc, zc, indexing='ij')
    drawn8 = {k: lookup(xf, zf, v, xc, zc) for k, v in M8.items()}      # Figure 8 drawn cells
    f8 = lookup(xf, zf, Fc, xc, zc)
    ra, rb = PRT_RANS / P_D, P_L / P_D
    with np.errstate(all='ignore'):
        va = drawn8['a'] & np.isfinite(ra) & (P_D > 0)
        vb = drawn8['b'] & np.isfinite(rb) & (P_D > 0) & (P_L > 0)
    zx = np.loadtxt(ZXF)
    zx = (zx[:, 0], zx[:, 1])
    facts(D, L, P_D, P_L0, P_L, xf, zf, M8, drawn8, va, vb, X, Z, ra, rb)
    table(D, f8, X, Z, P_D, P_L, va, vb, zx)

    set_mpl_params(10.0 / 22.0, grid_on=False)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    AXL, AXW, GAP, CBW, AXB, AXT = 0.55, 6.3, 0.12, 0.11, 0.45, 0.08
    AXH = AXW * ZMAX / (20.0 - XMIN) * 2.0
    FW, GAPV = 7.5, 0.12
    FH = AXB + 2 * AXH + GAPV + AXT
    GREYC = matplotlib.colors.ListedColormap(['#d9d9d9'])
    for chk in ((False, True) if check else (False,)):
        fig = plt.figure(figsize=(FW, FH))
        axa = fig.add_axes([AXL / FW, (AXB + AXH + GAPV) / FH, AXW / FW, AXH / FH])
        axb = fig.add_axes([AXL / FW, AXB / FH, AXW / FW, AXH / FH], sharex=axa)
        cax = fig.add_axes([(AXL + AXW + GAP) / FW, AXB / FH, CBW / FW, (2 * AXH + GAPV) / FH])
        im = None
        for ax, r, v, k, lab in ((axa, ra, va, 'a', '(a) RANS 50M'), (axb, rb, vb, 'b', '(b) 20M LES')):
            ax.plot([XMIN, 20], [0, 0], 'k', lw=1.2, clip_on=False)
            ax.pcolormesh(xe, ze1, np.ma.masked_where(v[:, 1:], np.ones(v[:, 1:].shape)).T, cmap=GREYC, rasterized=True)
            lg = np.where(v, np.log10(np.where(v, r, 1.0)), np.nan)
            im = ax.pcolormesh(xe, ze1, np.ma.masked_invalid(lg[:, 1:]).T, cmap='bwr', norm=Normalize(-1, 1), rasterized=True)
            ax.set_xlim(XMIN, 20)
            ax.set_ylim(0, ZMAX)
            ax.set_ylabel(r'$z/D$')
            ax.plot(zx[0], zx[1], 'k', lw=0.6, zorder=5)
            if chk:
                ax.contour(xf, zf, M8[k].astype(float), levels=[0.5], colors='#FF00FF', linewidths=0.8, linestyles='-')
            ax.text(0.992, 0.08, lab, transform=ax.transAxes, ha='right', va='bottom', bbox=dict(fc='w', ec='none', pad=1.0, alpha=0.75))
        plt.setp(axa.get_xticklabels(), visible=False)
        axb.set_xlabel(r'$x/D$', labelpad=1)
        cb = fig.colorbar(im, cax=cax)
        rt = [0.1, 0.2, 0.5, 1, 2, 5, 10]
        cb.set_ticks(np.log10(rt))
        cb.set_ticklabels([str(t) for t in rt])
        cb.set_label('ratio to 193M DNS', labelpad=2)
        fig.savefig(check if chk else out, dpi=600 if not chk else 300)
        plt.close(fig)
    print(f'figsize {FW} x {FH:.2f} in, axes {AXW} x {AXH:.2f} in each; saved', out)


def facts(D, L, P_D, P_L0, P_L, xf, zf, M8, drawn8, va, vb, X, Z, ra, rb):
    box = (X >= XMIN) & (X <= 20) & (Z <= ZMAX) & (Z > 0)
    P = print
    P('--- FACTS ---')
    # (1) mask agreement: Figure 8's drawn cells against the drawn cells here, per panel
    for k, v in (('a', va), ('b', vb)):
        d8 = drawn8[k] & box
        P(f'panel ({k}): cells drawn by Figure 8 at the cell centres {d8.sum()}; drawn here {(v & box).sum()}; Figure 8 drawn but grey here (Pr_t <= 0 exception) '
          f'{(d8 & ~v).sum()} = {100 * (d8 & ~v).sum() / d8.sum():.2f} %; drawn here but not by Figure 8: {(v & ~drawn8[k] & box).sum()}')
        m = d8 & ~v
        if m.any():
            P(f'   exception cells: x/D {X[m].min():.2f}-{X[m].max():.2f}, z/D {Z[m].min():.3f}-{Z[m].max():.3f}; z/D < 0.1: {(m & (Z < 0.1)).sum()}, 0.1-0.2: {(m & (Z >= 0.1) & (Z < 0.2)).sum()}, >= 0.2: {(m & (Z >= 0.2)).sum()}')
    # (2) non-positive share by resolution, over the cells drawn by Figure 8 (same mask looked up at the cell centres)
    P('share of non-positive Pr_t among the cells drawn by Figure 8 (x/D 4-20, z/D 0-2), by cell size:')
    for lab, dx in (('native (193M mesh bins; LES bilinear in ln Pr_t)', None), ('0.1 D', 0.1), ('0.2 D', 0.2)):
        if dx is None:
            pd, pl, xc, zc = P_D, P_L, D['x_D'], D['z_D']
        else:
            Dr, Lr = rebin(load(F193, fix=True), dx), rebin(load(FLES), dx)
            pd = prt(Dr)
            pl = z_interp(prt(Lr)[:, 1:], load(FLES)['z_D'][1:], D['z_D'])
            xc, zc = Dr['xc'], D['z_D']
        Xc, Zc = np.meshgrid(xc, zc, indexing='ij')
        bx = (Xc >= XMIN) & (Xc <= 20) & (Zc <= ZMAX) & (Zc > 0)
        out = []
        for k in ('a', 'b'):
            d8 = lookup(xf, zf, M8[k], xc, zc) & bx
            bad = ~(pd > 0) if k == 'a' else ~((pd > 0) & (pl > 0))
            out.append(f'({k}) {100 * (bad & d8).sum() / d8.sum():.2f} % of {d8.sum()} cells; z/D < 0.1: {100 * (bad & d8 & (Zc < 0.1)).sum() / (d8 & (Zc < 0.1)).sum():.1f} %')
        P(f'  {lab}: ' + '; '.join(out))
    # (3) streaks in x: rms second difference of ln ratio at fixed z
    P('roughness (rms second difference in x of ln ratio at fixed z, z/D 0.3-1.5; x spacing = median bin width):')
    with np.errstate(all='ignore'):
        lr_b = np.log(rb)
        lr_a = np.log(ra)
        lnL = np.log(np.where(P_L0 > 0, P_L0, np.nan))
        lnD = np.log(np.where(P_D > 0, P_D, np.nan))
    for nm, arr, x, z in (('ln Pr_t 193M native', lnD, D['x_D'], D['z_D']), ('ln Pr_t LES native', lnL, L['x_D'], L['z_D']),
                          ('ln ratio panel (a)', lr_a, D['x_D'], D['z_D']), ('ln ratio panel (b)', lr_b, D['x_D'], D['z_D'])):
        r1, n1, d1 = roughness(arr, x, z, (5, 10))
        r2, n2, d2 = roughness(arr, x, z, (12, 20))
        P(f'  {nm}: x/D 5-10 {r1:.4f} (n {n1}, spacing {d1:.3f} D); x/D 12-20 {r2:.4f} (n {n2}, spacing {d2:.3f} D)')


def table(D, f8, X, Z, P_D, P_L, va, vb, zx):
    dxw = np.diff(D['x_edges'])[:, None]
    dzw = np.diff(D['z_edges'])[None, :]
    w = dxw * dzw * np.where(np.isfinite(f8), f8, 0.0)
    ZXc = np.interp(X, zx[0], zx[1])
    T = []
    P = T.append
    P('# Pr_t of the RANS 50M and the 20M LES against the 193M reference (b010): ratio below and above z_x, x/D 4-20  (Figure 10, ratio form)')
    P('# Pr_t = (A/B)/(C/E) per native cell of the masked least-squares sums (193M |S*| D/U_inf > 0.05 point by point before the y-sum), 193M mesh bins;')
    P('# LES Pr_t interpolated bilinearly in x and z (in ln Pr_t) onto the 193M cell centres. RANS 50M: Pr_t = 0.9 (constant, base run).')
    P('# ratio = sum(w Pr_X) / sum(w Pr_193) over the cells drawn in the panel (Figure 8 mask of that panel looked up at the cell centres, Pr_t > 0 in both runs),')
    P('# w = dx dz f (f = Figure 8 valid fraction), 0 < z/D <= 2; slabs of 1 D in x (|x - centre| < 0.5 D); mean 4-20 = one slab x/D 4-20. z_x = data/near_wall_boundary_zx.txt.')
    P('# 193M: full-record sums (INTERIM: no 193M delete-one set yet). SE of the LES/193M ratio: not computed (needs both delete-one sets).')
    for lay, sel in (('BELOW z_x (near-wall layer)', Z < ZXc), ('ABOVE z_x (to z/D = 2)', Z >= ZXc)):
        P('')
        P(f'{lay}: ratio of sums')
        P('        x/D        RANS 50M / 193M   20M LES / 193M')
        for lab, c, hw in (('5.0', 5.0, 0.5), ('10.0', 10.0, 0.5), ('19.5', 19.5, 0.5), ('mean 4-20', 12.0, 8.0)):
            row = []
            for v, px in ((va, PRT_RANS * np.ones_like(P_D)), (vb, P_L)):
                m = sel & v & (np.abs(X - c) < hw) & (Z <= ZMAX + 1e-9)
                row.append((w * np.where(m, px, 0)).sum() / (w * np.where(m, P_D, 0)).sum())
            P(f'  {lab:>10}   {row[0]:14.3f}   {row[1]:14.3f}')
    open(TAB, 'w').write('\n'.join(T) + '\n')
    print('\n'.join(T))


if __name__ == '__main__':
    make(sys.argv[1] if len(sys.argv) > 1 else '/home/sk999/Documents/ASME_2027/figures/fig_prt_classic_span.png',
         sys.argv[2] if len(sys.argv) > 2 else None)
