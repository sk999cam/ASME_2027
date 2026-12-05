"""placeholder_values: values for the placeholders (X) of manuscript/main.tex (commit 10e4fdc) and checks of the neighbouring numbers.

Usage: python3 placeholder_values.py   (writes figures/code/data/placeholder_values.txt; reads only, never writes to /mnt or to other data files)

Every value comes from the data of the paper figure that the sentence cites, through the figure scripts' own definitions:
  1. CRVP circulation of fig:budget (a): data/coolant_budget_les_table.txt, section B (fine planes, fig_coolant_budget.py / fig_mean_features.crvp_fine).
  2-3. Fluxes per unit length of fig:budget (b), (d): the npz files that fig_coolant_budget.py plots (x/D every 0.25).
  3b. Net lateral flux of the 193M DNS from the wall to z/D 2 at x/D 5: the extended samples ext2/n7ext_samples.npz with the definitions of
      4dns_filmcooled/analysis/jk193_combined/n7_swap_lateral.py (lat_z2_193 was never stored in n7_swap_lateral.npz); checked against the stored
      lat_zx_193 values to z_x.
  4. Eddy-viscosity split of fig:meffsplit: _meff_split_nearfar.compute_curve (slabs of 1 D), as fig_meff_split_film.py.
  5. Pr_t ratio of fig:prtmap (a): cells of prt_ratio_variants.final_figure (panel a), ratio of sums sum(w 0.9)/sum(w Pr_193), w = dx dz f.
  6. Span-averaged effectiveness windows: fig_eta_x.lateral (eta_lateral.txt of the stat3 batch) and the low-FST map id727.
  7. Film width: eta half width per 0.1 D x bin (fig_eta_lateral.profiles / halfwidth definitions).
Nothing beyond x/D 20.
"""
import os
import sys
import re
import warnings

import numpy as np

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
OUT = os.path.join(HERE, 'data', 'placeholder_values.txt')
WB = '/mnt/Elements/DNS/analysis/asme2027_figs/wall_balance/'
L = ['# Values for the placeholders of manuscript/main.tex (10e4fdc) and checks of neighbouring numbers. Written by figures/code/placeholder_values.py.',
     '# Ratios are RANS 50M / 193M DNS unless stated. Fluxes per unit length in g s^-1 m^-1. Nothing beyond x/D 20.', '']


def interp_cross(x, a, b):
    """first x where a - b changes sign from negative to positive (a overtakes b), linear between samples; nan if never."""
    d = a - b
    for i in range(1, len(x)):
        if d[i - 1] < 0 <= d[i]:
            return x[i - 1] + (0 - d[i - 1]) / (d[i] - d[i - 1]) * (x[i] - x[i - 1])
    return np.nan


# ---------------------------------------------------------------- 1. CRVP circulation, fig:budget (a)
txt = open(os.path.join(HERE, 'data', 'coolant_budget_les_table.txt')).read()
secB = txt.split('B. Fine planes')[1].split('CHECK against')[0]
rows = {}
for ln in secB.splitlines():
    m = re.match(r'\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+[\d.]+\s+\|', ln)
    if m:
        rows[int(m.group(1))] = tuple(float(m.group(k)) for k in (2, 3, 4))
L += ['1. CRVP circulation Gamma/(U_inf D) of fig:budget (a) (fine planes; contour 0.2 of the local peak, box +-0.8 D, mean of the two sides)',
      f'{"x/D":>5s} {"193M":>8s} {"20M LES":>8s} {"RANS 50M":>9s} {"R/DNS":>7s} {"R/LES":>7s} {"LES/DNS":>8s} {"R-DNS":>8s} {"R-LES":>8s} {"LES-DNS":>8s} {"(R-DNS)/DNS4":>13s} {"(R-LES)/DNS4":>13s}']
g4 = rows[4][0]
for x in sorted(rows):
    d, r, l_ = rows[x]
    L.append(f'{x:5d} {d:8.4f} {l_:8.4f} {r:9.4f} {r / d:7.3f} {r / l_:7.3f} {l_ / d:8.3f} {r - d:+8.4f} {r - l_:+8.4f} {l_ - d:+8.4f} '
             f'{100 * (r - d) / g4:12.1f}% {100 * (r - l_) / g4:12.1f}%')
L += ['  HV legs of the RANS 50M (fine planes, fig_mean_features.pick): detected at x/D 4 (Gamma 0.0211), not detected at x/D 5, 6, 8, 10, 12, 15, 20',
      '  (data/mean_features_table.txt). Plane spacing 1 D near x/D 4-5: the last detection is x/D 4, the first non-detection x/D 5; no finer location exists.', '']

# ---------------------------------------------------------------- 2-3. Fluxes of fig:budget (b), (d)
S = np.load(WB + 'n7_surface_c193b_b010_rans50_zxpt.npz')
SL = np.load(WB + 'n7_surface_c193b_b010_les20_zxpt.npz')
SW = np.load(WB + 'n7_swap_lateral.npz')
SWL = np.load(WB + 'n7_swap_lateral_les20.npz')
x = S['x_D']
ix = lambda q: int(np.argmin(np.abs(x - q)))  # noqa: E731
L += ['2. Vertical flux through z_x, fig:budget (b): J_w^t and J_w^m',
      f'{"x/D":>5s} {"Jt 193M":>8s} {"Jt RANS":>8s} {"ratio":>7s} {"deficit":>8s} {"Jm 193M":>8s} {"Jm RANS":>8s} {"Jt LES":>8s} {"Jm LES":>8s}']
for q in (4, 5, 10, 15, 20):
    i = ix(q)
    a, b = S['193_Jt_w'][i], S['rans_Jt_w'][i]
    L.append(f'{q:5d} {a:8.2f} {b:8.2f} {b / a:7.3f} {100 * (1 - b / a):7.1f}% {S["193_Jm_w"][i]:8.2f} {S["rans_Jm_w"][i]:8.2f} '
             f'{SL["les20_Jt_w_tot"][i]:8.2f} {SL["les20_Jm_w"][i]:8.2f}')
m4 = x >= 4.0 - 1e-9
c193 = interp_cross(x, S['193_Jt_w'], S['193_Jm_w'])
cles = interp_cross(x, SL['les20_Jt_w_tot'], SL['les20_Jm_w'])
crans = interp_cross(x, S['rans_Jt_w'], S['rans_Jm_w'])
L += [f'  J_w^t > J_w^m from x/D (linear between the 0.25 D samples, search from x/D 3): 193M {c193:.2f}; 20M LES {cles:.2f}; RANS 50M '
      + ('never (x/D 3-20)' if np.isnan(crans) else f'{crans:.2f}'),
      f'  At x/D 4: 193M Jt {S["193_Jt_w"][ix(4)]:.2f} < Jm {S["193_Jm_w"][ix(4)]:.2f}; LES Jt {SL["les20_Jt_w_tot"][ix(4)]:.2f} > Jm {SL["les20_Jm_w"][ix(4)]:.2f}',
      f'  RANS Jt/Jm max over x/D 4-20: {np.max(S["rans_Jt_w"][m4] / S["rans_Jm_w"][m4]):.3f}', '']

xs = SW['x_D']
jx = lambda q: int(np.argmin(np.abs(xs - q)))  # noqa: E731
tD, tR = SW['lat_zx_193_turb_ye0.5'], SW['lat_zx_rans_turb_ye0.5']
mD, mR = SW['lat_zx_193_mean_ye0.5'], SW['lat_zx_rans_mean_ye0.5']
L += ['3. Lateral flux through |y| = 0.5 D below z_x, fig:budget (d) (+ = away from the centreline)',
      f'{"x/D":>5s} {"Jt 193M":>8s} {"Jt RANS":>8s} {"Jt R/D":>7s} {"Jm 193M":>8s} {"Jm RANS":>8s} {"Jm R/D":>7s}']
for q in (4, 5, 10, 15, 17.5, 20):
    i = jx(q)
    L.append(f'{q:5.1f} {tD[i]:8.2f} {tR[i]:8.2f} {tR[i] / tD[i]:7.3f} {mD[i]:8.2f} {mR[i]:8.2f} {mR[i] / mD[i]:7.3f}')
m4s = xs >= 4.0 - 1e-9
xm = xs[m4s]
cr = interp_cross(xm, tR[m4s], tD[m4s])
L += [f'  RANS J_y^t reaches the 193M J_y^t at x/D {cr:.2f} (linear between samples)',
      f'  most inward (most negative) J_y^m over x/D 4-20: RANS {mR[m4s].min():.2f} at x/D {xm[np.argmin(mR[m4s])]:.2f}; 193M {mD[m4s].min():.2f} at x/D {xm[np.argmin(mD[m4s])]:.2f}',
      f'  J_y^m ratio RANS/193M over x/D 4-20: min {np.min(mR[m4s] / mD[m4s]):.3f}, max {np.max(mR[m4s] / mD[m4s]):.3f} (always > 1: {bool(np.all(mR[m4s] / mD[m4s] > 1))})']

# net lateral flux, wall to z_x and wall to z/D 2, 193M at x/D 5 (extended samples)
D, CP, T0I, T0C = 0.00775, 1005.0, 300.0, 199.02
HI, DH = CP * T0I, CP * (T0I - T0C)
EPS = 1e-4
XS = np.arange(-1.0, 25.0 + 1e-9, 0.25)
XS[-1] = 25.0 - EPS
YS = np.linspace(-3 + EPS, 3 - EPS, 121)
ZS = np.concatenate([[1e-5], np.arange(0.01, 2.0 + 1e-9, 0.01)])
try:
    Z = np.load(WB + 'ext2/n7ext_samples.npz')
    shp = tuple(Z['p0_shape'])
    f = Z['p0_found']
    W = Z['W'][-1]
    g = lambda k: np.where(f, Z['p0_' + k][-1] / W, np.nan).reshape(shp)  # noqa: E731
    rho, rv, rh, rhv = g('rho'), g('rhov'), g('rhoh0'), g('rhoh0v')
    h0t = rh / rho
    cm = (HI - h0t) / DH
    Fm = rv * cm                                  # <rho v> c~
    Ft = -(rhv - rv * h0t) / DH                   # <rho v'' c''>
    zx_tab = np.loadtxt(os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt'))
    iyp, iym = int(np.argmin(np.abs(YS - 0.5))), int(np.argmin(np.abs(YS + 0.5)))

    def lat(F, i, ztop):
        out = []
        for iy in (iyp, iym):
            pr = np.nan_to_num(F[i, iy, :])
            zz = np.r_[ZS[ZS < ztop], ztop]
            pp = np.r_[pr[ZS < ztop], np.interp(ztop, ZS, pr)]
            out.append(np.trapz(pp, zz * D))
        return 0.5 * (out[0] - out[1]) * 1e3      # g s^-1 m^-1, + away from the centreline

    L += ['  193M DNS net lateral flux through |y| = 0.5 D (extended samples n7ext_samples.npz, full record b010; definitions of n7_swap_lateral.py):',
          f'  {"x/D":>5s} {"z_top":>8s} {"mean":>8s} {"turb":>8s} {"net":>8s}   check: stored lat_zx_193 mean, turb']
    for q in (4, 5, 10, 20):
        i = int(np.argmin(np.abs(XS - q)))
        zx = float(np.interp(q, zx_tab[:, 0], zx_tab[:, 1]))
        for zt, lab in ((zx, f'z_x={zx:.3f}'), (2.0, 'z/D 2')):
            a, b = lat(Fm, i, zt), lat(Ft, i, zt)
            chk = f'   {mD[jx(q)]:+.2f}, {tD[jx(q)]:+.2f}' if zt != 2.0 else ''
            L.append(f'  {q:5.1f} {lab:>8s} {a:+8.2f} {b:+8.2f} {a + b:+8.2f}{chk}')
    i5 = jx(5)
    L.append(f'  RANS 50M to z/D 2 at x/D 5 (stored lat_z2_rans): mean {SW["lat_z2_rans_mean_ye0.5"][i5]:+.2f}, turb {SW["lat_z2_rans_turb_ye0.5"][i5]:+.2f}, '
             f'net {SW["lat_z2_rans_mean_ye0.5"][i5] + SW["lat_z2_rans_turb_ye0.5"][i5]:+.2f}')
except Exception as e:  # noqa: BLE001
    L.append(f'  193M net lateral flux to z/D 2: NOT COMPUTED ({e!r})')
L.append('')

# ---------------------------------------------------------------- 4. Eddy-viscosity split, fig:meffsplit
try:
    import _meff_split_nearfar as SP
    zt = np.loadtxt(os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt'))
    ZXT = (zt[:, 0], zt[:, 1])
    CEN = np.arange(4.5, 19.5 + 1e-9, 0.25)
    L.append('4. Eddy-viscosity split below z_x (slabs of 1 D, _meff_split_nearfar.compute_curve; RANS 50M / 193M)')
    for lay in ('near', 'above'):
        cur = SP.compute_curve(ZXT, CEN, layer=lay)
        mu = np.array([np.exp(r['tot']) for r in cur])
        kr = np.array([r['vmean']['k'][0] / r['vmean']['k'][1] for r in cur])
        lr = np.array([r['vmean']['L'][0] / r['vmean']['L'][1] for r in cur])
        ic = np.array([1 / r['vmean']['c'][1] for r in cur])
        xx = np.array([r['x'] for r in cur])
        fm = SP.compute_curve(ZXT, [12.0], 16.0, layer=lay)[0]
        va = fm['vmean']
        L += [f'  layer {"below" if lay == "near" else "above"} z_x, window x/D 4-20 (one slab): mu {np.exp(fm["tot"]):.3f}, k^1/2 {va["k"][0] / va["k"][1]:.3f}, '
              f'L {va["L"][0] / va["L"][1]:.3f}, 1/cos193 {1 / va["c"][1]:.3f}',
              f'    slab curves x/D 4.5-19.5: mu {mu.min():.3f}-{mu.max():.3f}; k^1/2 {kr.min():.3f}-{kr.max():.3f}; L {lr.min():.3f}-{lr.max():.3f}; 1/cos193 {ic.min():.3f}-{ic.max():.3f}',
              f'    1/cos193 at the first slab (x/D 4-5) {ic[0]:.3f}, max {ic.max():.3f} at x/D {xx[np.argmax(ic)]:.2f}, at the last slab (x/D 19-20) {ic[-1]:.3f}']
except Exception as e:  # noqa: BLE001
    L.append(f'4. NOT COMPUTED ({e!r})')
L.append('')

# ---------------------------------------------------------------- 5. Pr_t ratio, fig:prtmap (a)
try:
    from scipy import ndimage
    import prt_ratio_maps as PM
    import prt_ratio_variants as PV
    Dd, Ll, P_D, P_L0, P_L = PM.native()
    xf, zf, Fc, M8 = PM.fig8_masks()
    xc, zc, xe, ze = Dd['x_D'], Dd['z_D'], Dd['x_edges'], Dd['z_edges']
    dr = {k: PM.lookup(xf, zf, v, xc, zc) for k, v in M8.items()}
    f8 = PM.lookup(xf, zf, Fc, xc, zc)
    ra = PM.PRT_RANS / P_D
    va_ = dr['a'] & np.isfinite(ra) & (P_D > 0)
    zx = np.loadtxt(PM.ZXF)
    ZPL = PV.zplus_limit(xc)
    nxd, nzd = P_D.shape
    cells = []
    covered = np.zeros(P_D.shape, bool)
    for i in range(nxd):
        if not (xc[i] >= PM.XMIN and xc[i] <= 20):
            continue
        j = 1
        while j < nzd and zc[j] <= PM.ZMAX:
            if dr['a'][i, j]:
                zlo = 0.0 if j == 1 else ze[j]
                if va_[i, j] and zc[j] >= ZPL[i]:
                    cells.append((i, j, 0.5 * (zlo + ze[j + 1]), ze[j + 1] - zlo, f8[i, j]))
                    covered[i, j] = True
            j += 1
    rr = np.where(covered, ra, 0.0)
    lab_, _ = ndimage.label(rr >= PV.OUTLINE_LEVEL)
    seed = np.unravel_index(np.nanargmax(np.where(covered, ra, -np.inf)), rr.shape)
    comp = lab_ == lab_[seed]
    ci = np.array([c[0] for c in cells])
    cj = np.array([c[1] for c in cells])
    zcen = np.array([c[2] for c in cells])
    w = np.array([(xe[c[0] + 1] - xe[c[0]]) * c[3] * (c[4] if np.isfinite(c[4]) else 0.0) for c in cells])
    wa = np.array([(xe[c[0] + 1] - xe[c[0]]) * c[3] for c in cells])
    xcl = xc[ci]
    pD = P_D[ci, cj]
    below = zcen < np.interp(xcl, zx[:, 0], zx[:, 1])
    inA = comp[ci, cj]
    win = np.abs(xcl - 12.0) < 8.0
    ok = np.isfinite(pD) & (pD > 0)

    def rs(m):
        m = m & ok & win
        return (w[m] * 0.9).sum() / (w[m] * pD[m]).sum(), int(m.sum())

    def am(m):
        m = m & ok & win
        r = 0.9 / pD[m]
        return (wa[m] * r).sum() / wa[m].sum(), np.exp((wa[m] * np.log(r)).sum() / wa[m].sum()), (w[m] * r).sum() / w[m].sum()
    L += ['5. Pr_t ratio RANS 0.9 / Pr_t,193M on the drawn cells of fig:prtmap (a), x/D 4-20',
          '   averaging (i) = ratio of sums sum(w 0.9)/sum(w Pr_193), w = dx dz f (the averaging of data/prt_ratio_table.txt, 1.333 above z_x);',
          '   (ii) area-weighted mean of the cell ratio (dx dz, printed by final_figure for the dashed region); (iii) geometric mean (dx dz); (iv) w-weighted mean of the cell ratio']
    for nm, m in (('below z_x', below), ('above z_x', ~below), ('dashed region A', inA), ('below z_x outside A', below & ~inA)):
        a, n = rs(m)
        b, c, d = am(m)
        L.append(f'  {nm:20s} cells {n:6d}: (i) {a:6.3f}   (ii) {b:6.3f}   (iii) {c:6.3f}   (iv) {d:6.3f}')
except Exception as e:  # noqa: BLE001
    L.append(f'5. NOT COMPUTED ({e!r})')
L.append('')

# ---------------------------------------------------------------- 6. Span-averaged effectiveness windows
import fig_eta_x as FX  # noqa: E402
REG = ((4, 10), (10, 20), (4, 20))
wm = lambda xx, ee: [np.nanmean(ee[(xx >= a) & (xx <= b)]) for a, b in REG]  # noqa: E731
vals = {}
for r in ('193M', '100M', '50M', '20M LES', 'RANS 50M', 'RANS 5M'):
    xb, lat_ = FX.lateral(r)
    vals[FX.LABEL.get(r, r)] = wm(xb, lat_)
xe_ = np.loadtxt(FX.EXP + 'x_D.txt')[0]
for nm, fn in (('experiment, low FST', FX.EXP_FILE), ('experiment, high FST', FX.EXP_FILE_HI)):
    vals[nm] = wm(xe_, np.nanmean(np.loadtxt(FX.EXP + fn), axis=0))
ref = vals['193M DNS']
L += ['6. Span-averaged effectiveness, window means of the 0.1 D values (fig_eta_x.lateral; experiment: mean over the map rows)',
      f'{"run":22s} {"4-10":>7s} {"10-20":>7s} {"4-20":>7s} | {"d4-10":>7s} {"d10-20":>7s} {"d4-20":>7s} | {"%4-10":>6s} {"%10-20":>6s} {"%4-20":>6s}']
for nm, v in vals.items():
    dd = [a - b for a, b in zip(v, ref)]
    L.append(f'{nm:22s} {v[0]:7.4f} {v[1]:7.4f} {v[2]:7.4f} | {dd[0]:+7.4f} {dd[1]:+7.4f} {dd[2]:+7.4f} | '
             + ' '.join(f'{100 * a / b:+6.1f}' for a, b in zip(dd, ref)))
sr = ('20M LES', '50M ILES', '100M DNS')
mx = max(abs(vals[n][k] - ref[k]) for n in sr for k in range(3))
L += [f'  largest |run - 193M| of the 20M LES, 50M ILES, 100M DNS over the three windows: {mx:.4f}',
      '  against the low-FST experiment (run - exp)/exp, windows 4-10, 10-20, 4-20:']
ex = vals['experiment, low FST']
for nm in ('193M DNS',) + sr:
    L.append(f'    {nm:10s} ' + ' '.join(f'{100 * (a - b) / b:+6.1f} %' for a, b in zip(vals[nm], ex)))
L += ['  RANS rows: mean of the finite 0.1 D bins only (the RANS line has empty bins; not used for any placeholder).', '']

# ---------------------------------------------------------------- 7. Film width (eta half width per 0.1 D x bin)
import fig_eta_lateral as EL  # noqa: E402


def hw_curve(xp, yp, ep):
    xcb = 0.5 * (FX.XE[1:] + FX.XE[:-1])
    ixb = np.digitize(xp, FX.XE) - 1
    iyb = np.digitize(yp, EL.YE) - 1
    okb = (ixb >= 0) & (ixb < len(xcb)) & (iyb >= 0) & (iyb < len(EL.YC)) & np.isfinite(ep)
    n = len(xcb) * len(EL.YC)
    flat = ixb[okb] * len(EL.YC) + iyb[okb]
    s = np.bincount(flat, ep[okb], n).reshape(len(xcb), len(EL.YC))
    k = np.bincount(flat, None, n).reshape(len(xcb), len(EL.YC))
    gg = np.where(k > 0, s / np.maximum(k, 1), np.nan)
    return xcb, np.array([EL.halfwidth(EL.sym(p)) for p in gg])


H = {}
for r in ('193M', '20M LES', 'RANS 50M'):
    xp, yp, ep = FX.rans_points(r) if r in FX.RANS else FX.plate_points(r)
    H[r] = hw_curve(xp, yp, ep)
xcb = H['193M'][0]
sel = (xcb >= 4) & (xcb <= 20)
rat = H['RANS 50M'][1][sel] / H['193M'][1][sel]
ratl = H['20M LES'][1][sel] / H['193M'][1][sel]
L += ['7. Film width: eta half width (|y/D| where the symmetrised profile falls to half its centreline value), per 0.1 D x bin, x/D 4-20',
      f'  RANS 50M / 193M: mean of the bin ratios {np.nanmean(rat):.3f} (narrower by {100 * (1 - np.nanmean(rat)):.1f} %); ratio of the mean half widths '
      f'{np.nanmean(H["RANS 50M"][1][sel]) / np.nanmean(H["193M"][1][sel]):.3f}; range {np.nanmin(rat):.3f}-{np.nanmax(rat):.3f}',
      f'  windows 4-10 / 10-20: mean bin ratio {np.nanmean(rat[xcb[sel] <= 10]):.3f} / {np.nanmean(rat[xcb[sel] >= 10]):.3f}',
      f'  20M LES / 193M: mean of the bin ratios {np.nanmean(ratl):.3f}',
      '  stations (single 0.1 D bin nearest): ' + ', '.join(f'x/D {q}: {rat[np.argmin(np.abs(xcb[sel] - q))]:.3f}' for q in (4.05, 10.05, 19.95)),
      '  Coolant-plume half width (fig_mean_features "half width", z-integrated theta, data/mean_features_table.txt) RANS/193M: 0.909, 0.862, 0.797, 0.764, 0.750 at x/D 4, 6, 10, 15, 20.']

open(OUT, 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
