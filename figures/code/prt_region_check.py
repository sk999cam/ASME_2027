"""Why is the 193M DNS Pr_t lowest inside the dashed ratio-3 region of the Pr_t map (fig_prt_classic_span.png, panel a)?

Usage: python3 prt_region_check.py     (writes data/prt_region_check.txt; read-only on /mnt)

Same masked mesh-bin / exact-station sums as the map (prt_ratio_maps.native), same drawn cells and z+ = 11 limit, same region A as prt_ratio_variants.final_figure
(connected region of drawn cells with ratio RANS 0.9 / Pr_t,193M >= 3 containing the ratio maximum), z_x table of the base RANS.
Per cell (x, z) the cache holds y-summed sums over the points of the cell that pass the 193M strain mask:
  A = sum V rho u''w'' dU/dz,  B = sum V (dU/dz)^2,  C = sum V rho w''T'' dT/dz,  E = sum V (dT/dz)^2,  V = sum V (volume of the valid points).
Map definitions: dynamic nu_t = -A/B, alpha_t = -C/E (kg m^-1 s^-1, rho included), Pr_t = (A/B)/(C/E); the minus signs make both positive in the film.
Region values: ratio of sums over the cells of the region (A, B, C, E, V summed first). The ingredients are the factorisation of the same ratios:
  g_U = sqrt(B/V) (rms shear), tau = -A/sqrt(V B) (stress weighted with the gradient, = nu_t g_U), g_T = sqrt(E/V), q = -C/sqrt(V E) (= alpha_t g_T);
  nu_t = tau/g_U exactly, alpha_t = q/g_T exactly. Normalisation: rho_inf U_inf^2, U_inf/D, rho_inf U_inf DeltaT, DeltaT/D; nu_t, alpha_t by rho_inf U_inf D.
Signs and weak shear (counter-gradient test): the cell sums hold only the y-sum, so the sign of dU/dz per point is taken from the stored node-point fields of the
directional pass (directional_c193b/fields_<n>.npz, sample 0, every 2nd node, regions x/D 3-25), points assigned to the cell they fall in.
"""
import glob
import inspect
import os
import sys

import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
import prt_ratio_maps as PM  # noqa: E402
import prt_ratio_variants as PV  # noqa: E402

OUT = os.path.join(HERE, 'data', 'prt_region_check.txt')
RHO_INF, U_INF, DT0 = 0.88918, 86.2812, 300.0 - 199.02
D = 0.00775
LEVEL = PV.OUTLINE_LEVEL

# add V (volume of the valid points) to the arrays read and spliced by prt_ratio_maps (the map itself does not use it)
PM.KEYS = ('A', 'B', 'C', 'E', 'V', 'N', 'N_all')
src = inspect.getsource(PM.with_exact).replace("('A', 'B', 'C', 'E', 'N', 'N_m', 'N_all', 'f')", "('A', 'B', 'C', 'E', 'V', 'N', 'N_m', 'N_all', 'f')")
exec(src, PM.__dict__)
Dd, L, P_D, P_L0, P_L = PM.native()
xf, zf, Fc, M8 = PM.fig8_masks()
xc, zc, xe, ze = Dd['x_D'], Dd['z_D'], Dd['x_edges'], Dd['z_edges']
X, Z = np.meshgrid(xc, zc, indexing='ij')
dr = {k: PM.lookup(xf, zf, v, xc, zc) for k, v in M8.items()}
with np.errstate(all='ignore'):
    ra = PM.PRT_RANS / P_D
    va = dr['a'] & np.isfinite(ra) & (P_D > 0)
ZPL = PV.zplus_limit(xc)
zx = np.loadtxt(PM.ZXF)
box = (X >= PM.XMIN) & (X <= 20) & (Z <= PM.ZMAX) & (Z > 0)
covered = va & (Z >= ZPL[:, None]) & box                       # drawn cells of panel (a)
rr = np.where(covered, ra, 0.0)
lab_, _ = ndimage.label(rr >= LEVEL)
seed = np.unravel_index(np.nanargmax(np.where(covered, ra, -np.inf)), rr.shape)
RA = lab_ == lab_[seed]
ZXC = np.interp(xc, zx[:, 0], zx[:, 1])
RB = covered & (Z >= ZXC[:, None])
RC = covered & (Z < ZXC[:, None]) & ~RA
dzr = np.r_[0.0, ze[2:len(zc) + 1] - np.r_[0.0, ze[2:len(zc)]]]
AREA = np.diff(xe)[:, None] * dzr[None, :]
print(f'region A: cells {int(RA.sum())}, area {AREA[RA].sum():.3f} D^2, x/D {xc[RA.any(1)].min():.2f}-{xc[RA.any(1)].max():.2f}, z/D {zc[RA.any(0)].min():.2f}-{zc[RA.any(0)].max():.2f}')


def stats(S, m):
    """region quantities from the summed A, B, C, E, V over the cells of the mask m (S: dict of [nx, nz] arrays)."""
    A, B, C, E, V = (np.nansum(S[k][m]) for k in 'ABCEV')
    nu, al = -A / B, -C / E
    gU, gT = np.sqrt(B / V), np.sqrt(E / V)
    tau, q = -A / np.sqrt(V * B), -C / np.sqrt(V * E)
    return dict(n=int(m.sum()), nu=nu / (RHO_INF * U_INF * D), al=al / (RHO_INF * U_INF * D), pr=nu / al,
                tau=tau / (RHO_INF * U_INF ** 2), gU=gU * D / U_INF, q=q / (RHO_INF * U_INF * DT0), gT=gT * D / DT0, V=V)


R = {'A': stats(Dd, RA), 'B': stats(Dd, RB), 'C': stats(Dd, RC)}
# LES on the cells of region A: LES native cells whose centre lies in a 193M cell of region A, drawn in panel (b) (LES Pr_t > 0, Figure 8 valid), z+ limit of the 193M
xl, zl = L['x_D'], L['z_D']
ix = np.abs(xc[:, None] - xl[None, :]).argmin(0)
iz = np.abs(zc[:, None] - zl[None, :]).argmin(0)
XL, ZL = np.meshgrid(xl, zl, indexing='ij')
inA = RA[np.ix_(ix, iz)]
vb = PM.lookup(xf, zf, M8['b'], xl, zl)
with np.errstate(all='ignore'):
    okL = vb & np.isfinite(P_L0) & (P_L0 > 0) & (ZL >= ZPL[ix][:, None]) & (ZL > 0)
RL = inA & okL
R['A, 20M LES'] = stats(L, RL)

# ---- signs and weak shear in region A: cell level (y-sums) and point level (node fields)
gUc = np.sqrt(Dd['B'] / Dd['V'])
with np.errstate(all='ignore'):
    cell = dict(nu_neg=AREA[RA & (Dd['A'] > 0)].sum() / AREA[RA].sum(), al_neg=AREA[RA & (Dd['C'] > 0)].sum() / AREA[RA].sum(),
                weak=AREA[RA & (gUc * D / U_INF < 0.05)].sum() / AREA[RA].sum())
FD = '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/'
tot = dict(V=0.0, neg=0.0, weak=0.0, cg=0.0, cgw=0.0, nA=0)
for f in sorted(glob.glob(FD + 'fields_*.npz')):
    z_ = np.load(f)
    xyz = z_['xyz'].astype(np.float64)
    sel = (z_['reg'] >= 4) & (xyz[:, 0] >= 4) & (xyz[:, 0] <= 20) & (np.abs(xyz[:, 2]) <= 2.0) & ~z_['cp']
    if not sel.any():
        continue
    px, pz = xyz[sel, 0], xyz[sel, 2]
    ii = np.clip(np.searchsorted(xe, px) - 1, 0, len(xc) - 1)
    jj = np.clip(np.searchsorted(ze, pz) - 1, 0, len(zc) - 1)
    inA_p = RA[ii, jj]
    if not inA_p.any():
        continue
    dV = z_['dV'][sel][inA_p].astype(np.float64)
    gU_ = z_['dUdz'][0, sel][inA_p].astype(np.float64)
    uw = z_['Rxz'][0, sel][inA_p].astype(np.float64)
    tot['V'] += dV.sum()
    tot['neg'] += dV[gU_ <= 0].sum()
    tot['weak'] += dV[np.abs(gU_) < 0.05 * U_INF / D].sum()
    tot['cg'] += dV[(uw * gU_) > 0].sum()
    tot['cgw'] += dV[((uw * gU_) > 0) & (np.abs(gU_) >= 0.05 * U_INF / D)].sum()
    tot['nA'] += int(inA_p.sum())
pt = {k: tot[k] / tot['V'] for k in ('neg', 'weak', 'cg', 'cgw')}

f3 = lambda v: f'{v:9.4f}'  # noqa: E731
Lr = ['# Why is the 193M DNS Pr_t lowest inside the dashed ratio-3 region of the Pr_t map (panel a, RANS 50M)? Written by figures/code/prt_region_check.py (193M DNS b010, 20M LES b006).',
      '# Regions (cells of the map: masked mesh-bin sums, exact stations upstream of x/D 10.25, drawn cells only = Figure 8 valid, Pr_t > 0, z+ >= 11, x/D 4-20, z/D <= 2):',
      f'#   A = connected region of drawn cells with ratio RANS 0.9 / Pr_t,193M >= {LEVEL:g} containing the maximum (the dashed contour of the map): {int(RA.sum())} cells, area {AREA[RA].sum():.3f} D^2, x/D {xc[RA.any(1)].min():.1f}-{xc[RA.any(1)].max():.1f}, z/D {zc[RA.any(0)].min():.2f}-{zc[RA.any(0)].max():.2f};',
      f'#   B = drawn cells above z_x (cell centre z >= z_x(x), data/near_wall_boundary_zx.txt) to z/D 2: {int(RB.sum())} cells, area {AREA[RB].sum():.3f} D^2;',
      f'#   C = drawn cells below z_x not in A: {int(RC.sum())} cells, area {AREA[RC].sum():.3f} D^2.',
      '# Definitions (as the map): per cell A = sum V rho u"w" dU/dz, B = sum V (dU/dz)^2, C = sum V rho w"T" dT/dz, E = sum V (dT/dz)^2, V = volume of the valid points; nu_t = -A/B, alpha_t = -C/E (dynamic, rho included),',
      '#   Pr_t = (A/B)/(C/E); region values = ratio of the sums over the cells. Ingredients: g_U = sqrt(B/V), tau = -A/sqrt(V B) (stress weighted with the gradient), g_T = sqrt(E/V), q = -C/sqrt(V E);',
      '#   nu_t = tau/g_U and alpha_t = q/g_T exactly. Normalisation: nu_t, alpha_t / (rho_inf U_inf D); tau / (rho_inf U_inf^2); g_U D/U_inf; q / (rho_inf U_inf DeltaT); g_T D/DeltaT; rho_inf 0.88918 kg/m3, U_inf 86.2812 m/s, DeltaT 100.98 K.',
      '# 20M LES, region A: LES native cells whose centre lies in a cell of region A, drawn in panel (b) (LES Pr_t > 0, Figure 8 valid, z+ limit of the 193M); LES sums of the same files (n8_lsq_c20bw_b006 masked).',
      '',
      f'{"region":14s} {"cells":>6s} {"nu_t":>9s} {"alpha_t":>9s} {"Pr_t":>9s} | {"tau":>9s} {"g_U":>9s} | {"q":>9s} {"g_T":>9s}']
for k, r in R.items():
    Lr.append(f'{k:14s} {r["n"]:6d} {f3(r["nu"])} {f3(r["al"])} {f3(r["pr"])} | {f3(r["tau"])} {f3(r["gU"])} | {f3(r["q"])} {f3(r["gT"])}')
a, b, cc, lr = R['A'], R['B'], R['C'], R['A, 20M LES']
Lr += ['', 'Region A relative to B (193M): ' + f'nu_t x{a["nu"] / b["nu"]:.3f}, alpha_t x{a["al"] / b["al"]:.3f}, Pr_t x{a["pr"] / b["pr"]:.3f}; ingredients: stress x{a["tau"] / b["tau"]:.3f}, shear x{a["gU"] / b["gU"]:.3f}, '
       f'heat flux x{a["q"] / b["q"]:.3f}, temperature gradient x{a["gT"] / b["gT"]:.3f}',
       'Region A relative to C (193M): ' + f'nu_t x{a["nu"] / cc["nu"]:.3f}, alpha_t x{a["al"] / cc["al"]:.3f}, Pr_t x{a["pr"] / cc["pr"]:.3f}; ingredients: stress x{a["tau"] / cc["tau"]:.3f}, shear x{a["gU"] / cc["gU"]:.3f}, '
       f'heat flux x{a["q"] / cc["q"]:.3f}, temperature gradient x{a["gT"] / cc["gT"]:.3f}',
       'Region A, 20M LES relative to 193M: ' + f'nu_t x{lr["nu"] / a["nu"]:.3f}, alpha_t x{lr["al"] / a["al"]:.3f}, Pr_t x{lr["pr"] / a["pr"]:.3f}; stress x{lr["tau"] / a["tau"]:.3f}, '
       f'shear x{lr["gU"] / a["gU"]:.3f}, heat flux x{lr["q"] / a["q"]:.3f}, temperature gradient x{lr["gT"] / a["gT"]:.3f}',
       f'Ratio RANS 0.9 / Pr_t: A {0.9 / a["pr"]:.2f}, B {0.9 / b["pr"]:.2f}, C {0.9 / cc["pr"]:.2f}',
       '', 'Signs and weak shear in region A (193M):',
       f'  cell level (y-summed cells, area weighted): nu_t < 0 (A > 0, momentum counter-gradient in the y-sum) {100 * cell["nu_neg"]:.2f} % of the area; alpha_t < 0 {100 * cell["al_neg"]:.2f} %; rms shear sqrt(B/V) < 0.05 U_inf/D {100 * cell["weak"]:.2f} %',
       f'  point level (stored node fields of the directional pass, {tot["nA"]} points of the 193M inside A, volume weighted): dU/dz <= 0 {100 * pt["neg"]:.2f} %; |dU/dz| < 0.05 U_inf/D {100 * pt["weak"]:.2f} %; '
       f'rho {{u"w"}} and dU/dz of the SAME sign (counter-gradient momentum flux) {100 * pt["cg"]:.2f} %, of which with |dU/dz| >= 0.05 U_inf/D {100 * pt["cgw"]:.2f} %',
       '  (dU/dz sign changes inside a cell show up as the share dU/dz <= 0 plus the weak-shear share; the cell sums alone cannot show them.)']
open(OUT, 'w').write('\n'.join(Lr) + '\n')
print('\n'.join(Lr))
