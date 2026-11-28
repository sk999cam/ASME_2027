#!/usr/bin/env python3
"""Spanwise (lateral over wall-normal) diffusivity ratios alpha_y/alpha_z and nu_y/nu_z, one definition for all rungs.

usage: python3 spanwise_diffusivity_table.py [--rebuild]

Reads (read-only) the stored point fields of the directional-diffusivity pass (4dns_filmcooled/analysis/directional,
dir_fields.py): per grid point of the film regions wake_3_10 and wake_10_25 (every 2nd node, plus the centre plane, which
is not used here), the Favre fluxes and gradients of one batch-mean sample and its delete-one-batch samples:
  193M 3DNS b010 : /mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/fields_<n>.npz  (11 samples, 10 batches)
  50M 3DNS  b006 : /mnt/Tank/DNS/analysis/directional/C50b/fields_<n>.npz                      (7 samples, 6 batches)
  20M LES   b006 : /mnt/Tank/DNS/analysis/directional/C20bW/fields_<n>.npz                     (7 samples, 6 batches;
                   the fluxes and stresses contain the WALE sub-grid parts, heat flux with Pr_sgs 0.9)
  RANS 50M p0dns : /mnt/Tank/DNS/analysis/meff_ransp0_c50b/fields_<n>.npz (mu_t = meff_r, alpha rho = aeff_r = mu_t/0.9)
No snapshot is averaged here. Axes: x streamwise, y lateral, z wall-normal. Points are binned in 0.25 D slabs of x/D
4-20 (the regions end at x/D 20) and in classes of (|y|, z); sums per slab are cached in data/spanwise_cache_<rung>.npz,
so windows of any multiple of 0.25 D are formed from them.

Estimators (per window and class; sample 0 = all batches, samples 1..N = delete-one batch):
  LSQ   (ratio of sums, the form of the cross-plane analysis of the manuscript, fig_prt_data.py):
        alpha_y = sum(-rho {v''T''} dT/dy dV) / sum((dT/dy)^2 dV), alpha_z likewise with w and z; nu_y with {u''v''},
        dU/dy; nu_z with {u''w''}, dU/dz. Every point with finite values; no gradient threshold, no sign condition.
  LOG   (the estimator of dir.txt, FINDINGS C24): exp of the dV-weighted mean of ln(alpha_y/alpha_z) of the point-wise
        diffusivities alpha_y = -{v''T''}/(dT/dy), ...; points where |dT/dy| and |dT/dz| > 0.05 DT0/D (momentum:
        |dU/dy|, |dU/dz| > 0.05 U/D) on the all-batch mean and both diffusivities positive in all samples.
  LSQg  LSQ restricted to the points kept by LOG (separates the effect of the point selection from that of the form).
Standard error: delete-one jackknife, SE^2 = (N-1)/N sum_i (t_i - mean t)^2, over the N delete-one samples.
"""
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
TABLE = os.path.join(DATA, 'spanwise_diffusivity_table.txt')
D = 0.00775
U_INF, DT0 = 86.2812, 300.0 - 199.02
SMIN, GMIN = 0.05 * U_INF / D, 0.05 * DT0 / D
RUNGS = {'193M': '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b',
         '50M 3DNS': '/mnt/Tank/DNS/analysis/directional/C50b',
         '20M LES': '/mnt/Tank/DNS/analysis/directional/C20bW'}
TAG = {'193M': 'c193b_b010', '50M 3DNS': 'c50b_b006', '20M LES': 'c20bw_b006'}
RANS_DIR = '/mnt/Tank/DNS/analysis/meff_ransp0_c50b'
X0, DX, NB = 4.0, 0.25, 64                       # slabs of 0.25 D over x/D 4-20
CLASSES = ['all', 'z>=0.3', 'wall z<0.3', 'centre |y|<1', 'flank |y|>=1.5', 'edge |y|>=1']
# per physical quantity (momentum, heat): LSQ sums, LSQ sums on LOG points, LOG sum and volumes
PQ = ['Ny', 'Dy', 'Nz', 'Dz', 'Ny_g', 'Dy_g', 'Nz_g', 'Dz_g', 'ln', 'V_g', 'V_guard', 'V_ok']
QN = ['m_' + q for q in PQ] + ['h_' + q for q in PQ] + ['V_all']
RQ = ['Ry_h', 'Rz_h', 'Ry_h_g', 'Rz_h_g', 'Ry_m', 'Rz_m', 'Ry_m_g', 'Rz_m_g']      # RANS scalar x (3DNS gradient)^2
IQ = {q: i for i, q in enumerate(QN + RQ)}


def parts(rho, Ry, Rz, gy, gz, thr):
    ok = np.all(np.isfinite(rho) & np.isfinite(Ry) & np.isfinite(Rz) & np.isfinite(gy) & np.isfinite(gz), 0)
    z = lambda a: np.where(ok, a, 0.0)                                   # noqa: E731
    rho, Ry, Rz, gy, gz = z(rho), z(Ry), z(Rz), z(gy), z(gz)
    with np.errstate(divide='ignore', invalid='ignore'):
        ny, nz = -Ry / gy, -Rz / gz
        pos = ok & np.all((ny > 0) & (nz > 0), 0)
        guard = ok & (np.abs(gy[0]) > thr) & (np.abs(gz[0]) > thr)
        gp = guard & pos
        ln = np.where(gp, np.log(np.where(gp, ny / nz, 1.0)), 0.0)
    Ny, Dy, Nz, Dz = -rho * Ry * gy, gy ** 2, -rho * Rz * gz, gz ** 2
    one = np.ones_like(rho)
    out = [Ny, Dy, Nz, Dz, Ny * gp, Dy * gp, Nz * gp, Dz * gp, ln, one * gp, one * guard, one * ok]
    return out, ok, gp


def block(args):
    f, rans = args
    z = np.load(f)
    reg, xyz = z['reg'], z['xyz']
    x = xyz[:, 0]
    sel = ((reg == 4) | (reg == 5)) & (x >= X0) & (x <= 20.0)
    if not sel.any():
        return None
    g = lambda q: z[q][:, sel].astype(np.float64)                        # noqa: E731
    rho = g('rho')
    dV = z['dV'][sel].astype(np.float64)
    xs, ys, zs = x[sel], np.abs(xyz[sel, 1]), xyz[sel, 2]
    m, okm, gpm = parts(rho, g('Rxy'), g('Rxz'), g('dUdy'), g('dUdz'), SMIN)
    h, okh, gph = parts(rho, g('fy'), g('fz'), g('dTdy'), g('dTdz'), GMIN)
    Q = m + h + [np.ones_like(rho)]
    if rans:
        r = np.load(os.path.join(RANS_DIR, os.path.basename(f)))
        idx = z['idx'][sel]
        am, ah = r['meff_r'].ravel()[idx].astype(np.float64), r['aeff_r'].ravel()[idx].astype(np.float64)
        gT = (g('dTdy') ** 2, g('dTdz') ** 2)
        gU = (g('dUdy') ** 2, g('dUdz') ** 2)
        Q += [np.where(okh, ah * gT[0], 0), np.where(okh, ah * gT[1], 0), np.where(gph, ah * gT[0], 0),
              np.where(gph, ah * gT[1], 0), np.where(okm, am * gU[0], 0), np.where(okm, am * gU[1], 0),
              np.where(gpm, am * gU[0], 0), np.where(gpm, am * gU[1], 0)]
    else:
        Q += [np.zeros_like(rho)] * len(RQ)
    Q = np.array(Q)
    bi = np.clip(np.floor((xs - X0) / DX).astype(int), 0, NB - 1)
    masks = [np.ones(len(xs), bool), zs >= 0.3, zs < 0.3, (zs >= 0.3) & (ys < 1), (zs >= 0.3) & (ys >= 1.5),
             (zs >= 0.3) & (ys >= 1)]
    ns = rho.shape[0]
    acc = np.zeros((len(CLASSES), len(IQ), ns, NB))
    for c, mk in enumerate(masks):
        w, b = dV[mk], bi[mk]
        Qm = Q[:, :, mk] * w
        for q in range(len(IQ)):
            for s in range(ns):
                acc[c, q, s] = np.bincount(b, weights=Qm[q, s], minlength=NB)
    return acc


def build(rung, rebuild=False):
    path = os.path.join(DATA, f'spanwise_cache_{TAG[rung]}.npz')
    if os.path.exists(path) and not rebuild:
        return np.load(path)['acc']
    files = sorted(glob.glob(os.path.join(RUNGS[rung], 'fields_*.npz')), key=lambda p: int(p.split('_')[-1][:-4]))
    with Pool(6) as p:
        res = [a for a in p.map(block, [(f, rung == '50M 3DNS') for f in files], chunksize=1) if a is not None]
    acc = np.sum(res, 0)
    np.savez_compressed(path, acc=acc)
    return acc


# ---------------------------------------------------------------- estimators on the cached sums
def win(acc, c, x0, x1):
    """Sums (nq, ns) of class c over the 0.25 D slabs between x0 and x1."""
    i0, i1 = int(round((x0 - X0) / DX)), int(round((x1 - X0) / DX))
    return acc[CLASSES.index(c), :, :, i0:i1].sum(-1)


def jk(t):
    """Jackknife SE of the all-batch estimate from the delete-one estimates t[1:]."""
    t = np.asarray(t)[1:]
    return np.sqrt((len(t) - 1) / len(t) * ((t - t.mean()) ** 2).sum())


def est(S, kind, est_name):
    """(value, SE) of the ratio y/z for kind 'm' (momentum) or 'h' (heat) and estimator LSQ, LSQg, LOG."""
    g = lambda q: S[IQ[kind + '_' + q]]                                  # noqa: E731
    with np.errstate(divide='ignore', invalid='ignore'):
        if est_name == 'LSQ':
            t = (g('Ny') / g('Dy')) / (g('Nz') / g('Dz'))
        elif est_name == 'LSQg':
            t = (g('Ny_g') / g('Dy_g')) / (g('Nz_g') / g('Dz_g'))
        else:
            t = np.exp(g('ln') / g('V_g'))
    return t[0], jk(t)


def frac(S, kind):
    return S[IQ[kind + '_V_g'], 0] / S[IQ['V_all'], 0]


def alpha_y(S, kind='h'):
    """Lateral LSQ diffusivity (value, SE) in kg m^-1 s^-1 (dynamic, rho included)."""
    t = S[IQ[kind + '_Ny']] / S[IQ[kind + '_Dy']]
    return t[0], jk(t)


def rans_alpha_y(S):
    """RANS mu_t/0.9 weighted by the squared lateral 3DNS gradient of the same points (50M rung only)."""
    t = S[IQ['Ry_h']] / S[IQ['h_Dy']]
    return t[0], jk(t)


def ratio_se(a, b):
    """Ratio a/b of two independent estimates (value, SE), first-order error propagation."""
    r = a[0] / b[0]
    return r, r * np.hypot(a[1] / a[0], b[1] / b[0])


def ln_log(S, kind):
    t = S[IQ[kind + '_ln']] / S[IQ[kind + '_V_g']]
    return t[0], jk(t)


def f2(v):
    return f'{v[0]:6.2f} ({v[1]:4.2f})'


# windows: (label, x0, x1); cross-planes as slabs of 1 D (the planes of the manuscript are x/D 10 and 20)
REGWIN = [('x/D 4-10', 4.0, 10.0), ('x/D 10-20', 10.0, 20.0)]
PLWIN = [('plane x/D 10 (9.5-10.5)', 9.5, 10.5), ('plane x/D 20 (19-20)', 19.0, 20.0)]
BINS = [(4 + 2 * i, 6 + 2 * i) for i in range(8)]


def main(rebuild=False):
    A = {r: build(r, rebuild) for r in RUNGS}
    L = []
    P = L.append
    P('# Spanwise diffusivity ratios of the 193M 3DNS (b010), the 20M LES (b006) and the 50M 3DNS (b006); RANS 50M p0dns.')
    P('# Script: figures/code/spanwise_diffusivity_table.py (numpy only). Sums cached in figures/code/data/spanwise_cache_*.npz.')
    P('# Sources: point fields of analysis/directional/dir_fields.py (4dns_filmcooled): 193M /mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/fields_<n>.npz')
    P('#   (full record + 10 delete-one batches); 50M 3DNS and 20M LES /mnt/Tank/DNS/analysis/directional/{C50b,C20bW}/fields_<n>.npz (6 batches, 7 samples);')
    P('#   RANS 50M p0dns /mnt/Tank/DNS/analysis/meff_ransp0_c50b/fields_<n>.npz (meff_r = mu_t, aeff_r = mu_t/0.9). Points: every 2nd node of the regions wake_3_10 and')
    P('#   wake_10_25 (0 <= z/D <= 2, all y, cut at x/D 20), x/D 4-20. The fields contain no cross-plane z/D > 2 (the cross-planes of the manuscript reach z/D 3).')
    P('# Quantities: Favre fluxes and stresses of stat3 (20M LES: plus the WALE sub-grid parts, heat flux with Pr_sgs 0.9); gradients of the Favre means T~, U~;')
    P('#   alpha_y = -{v"T"}/(dT/dy), alpha_z = -{w"T"}/(dT/dz), nu_y = -{u"v"}/(dU/dy), nu_z = -{u"w"}/(dU/dz) (Kaszeta and Simon form, only the mean gradient of U).')
    P('# Estimators (value (jackknife SE); SE^2 = (N-1)/N sum (t_i - mean)^2 over the delete-one samples, N = 10 for the 193M, 6 for the LES and the 50M):')
    P('#   LSQ  ratio of volume sums, as the cross-plane analysis of the manuscript (fig_prt_data.py): alpha_y = sum(-rho{v"T"} dT/dy dV)/sum((dT/dy)^2 dV), alpha_z likewise,')
    P('#        nu_y = sum(-rho{u"v"} dU/dy dV)/sum((dU/dy)^2 dV), nu_z with {u"w"}, dU/dz; every finite point, no threshold, no sign condition. THE DEFINITION OF THIS TABLE.')
    P('#   LOG  exp of the dV-weighted mean of ln(alpha_y/alpha_z) of the point-wise diffusivities (dir.txt, FINDINGS C24); points with |dT/dy| and |dT/dz| > 0.05 DT0/D')
    P('#        (momentum: |dU/dy|, |dU/dz| > 0.05 U/D) on the all-batch mean and both diffusivities positive in every sample; fV = volume kept / class volume.')
    P('#   LSQg LSQ on the points kept by LOG (separates the point selection from the form of the estimator).')
    P('# Classes (per x window): all (z/D 0-2); z>=0.3; wall z<0.3; centre |y|/D<1 and z>=0.3; flank |y|/D>=1.5 and z>=0.3 (film flanks); edge |y|/D>=1 and z>=0.3 (film edge).')
    P('# Windows: regions x/D 4-10 and 10-20; cross-plane slabs of 1 D, x/D 9.5-10.5 and 19-20 (one-sided, the domain is reported to x/D 20).')
    P('# RANS 50M (SST k-omega, gamma-Re_theta transition, linear Boussinesq stress, constant Pr_t 0.9; baseline p0dns has no QCR): heat flux = (mu_t/0.9) dT/dx_i, so the')
    P('#   point-wise alpha_y/alpha_z = 1 exactly. The point-wise nu_y/nu_z of the K&S form is 1 + (dV/dx)/(dU/dy) over 1 + (dW/dx)/(dU/dz) (cross-gradients not stored): ~1, not')
    P('#   evaluated. A gradient-weighted (LSQ) RANS ratio differs from 1 only through different weights in y and z (given below for the 50M gradients).')
    P('')

    P('=' * 130)
    P('A. Reconciliation, 193M b010: the same fields, three estimators, classes. Manuscript (cross-planes, flanks |y|/D>=1.5, z/D>=0.3, LSQ with bootstrap): alpha_y/alpha_z 3.16 (x/D 10), 1.71 (x/D 20);')
    P('   nu_y/nu_z 1.07 (x/D 10), 0.71 (x/D 20). Regional dir.txt (all points of the region, LOG): nu_y/nu_z 2.0 (film 3-10), 1.3 (film 10-20); alpha_y/alpha_z 1.5 and 1.5.')
    P(f'   {"window":26s} {"class":15s} | {"nu LSQ":>13s} {"nu LSQg":>13s} {"nu LOG":>13s} {"fV":>4s} | {"alpha LSQ":>13s} {"alpha LSQg":>13s} {"alpha LOG":>13s} {"fV":>4s}')
    for lab, a, b in PLWIN + REGWIN:
        for c in CLASSES:
            S = win(A['193M'], c, a, b)
            P(f'   {lab:26s} {c:15s} | ' + ' '.join(f2(est(S, "m", e)) for e in ('LSQ', 'LSQg', 'LOG')) + f' {frac(S, "m"):4.2f} | '
              + ' '.join(f2(est(S, "h", e)) for e in ('LSQ', 'LSQg', 'LOG')) + f' {frac(S, "h"):4.2f}')
    S = win(A['193M'], 'all', 10.0, 20.0)
    P(f'   Check against dir.txt (193M, film 10-20, all points, LOG, ln): nu {ln_log(S, "m")[0]:+.3f} ({ln_log(S, "m")[1]:.3f}) [dir.txt +0.288 (0.040)]; '
      f'alpha {ln_log(S, "h")[0]:+.3f} ({ln_log(S, "h")[1]:.3f}) [dir.txt +0.387 (0.030)].')
    P('')

    P('=' * 130)
    P('B. Counterparts under the LSQ definition (value (jackknife SE)). RANS: point-wise ratio 1 (see header); LSQ ratio with the 50M-3DNS gradient weights given in the last column.')
    P(f'   {"window":26s} {"class":15s} | {"nu_y/nu_z: 193M":>16s} {"20M LES":>14s} {"50M 3DNS":>14s} | {"alpha_y/alpha_z: 193M":>21s} {"20M LES":>14s} {"50M 3DNS":>14s} | RANS alpha LSQ (50M weights)')
    for lab, a, b in REGWIN + PLWIN:
        for c in ('z>=0.3', 'flank |y|>=1.5', 'edge |y|>=1', 'centre |y|<1'):
            row = f'   {lab:26s} {c:15s} |'
            for k in 'mh':
                for r in ('193M', '20M LES', '50M 3DNS'):
                    row += ' ' + f2(est(win(A[r], c, a, b), k, 'LSQ'))
                row += ' |'
            S50 = win(A['50M 3DNS'], c, a, b)
            ry = S50[IQ['Ry_h']] / S50[IQ['h_Dy']]
            rz = S50[IQ['Rz_h']] / S50[IQ['h_Dz']]
            row += f' {ry[0] / rz[0]:5.2f}'
            P(row)
    P('')
    P('   Same windows, LOG (dir.txt form; class all = every point of the region incl. the wall layer), for comparison with FINDINGS C24:')
    P(f'   {"window":26s} {"class":15s} | {"nu_y/nu_z: 193M":>16s} {"20M LES":>14s} {"50M 3DNS":>14s} | {"alpha_y/alpha_z: 193M":>21s} {"20M LES":>14s} {"50M 3DNS":>14s}')
    for lab, a, b in REGWIN + PLWIN:
        for c in ('all', 'z>=0.3', 'flank |y|>=1.5'):
            row = f'   {lab:26s} {c:15s} |'
            for k in 'mh':
                for r in ('193M', '20M LES', '50M 3DNS'):
                    row += ' ' + f2(est(win(A[r], c, a, b), k, 'LOG'))
                row += ' |'
            P(row)
    P('')

    P('=' * 130)
    P('C. Lateral heat diffusivity alpha_y (LSQ, kg m^-1 s^-1) at the film edge (|y|/D >= 1, z/D >= 0.3) and flanks (|y|/D >= 1.5), and ratios to the 193M.')
    P('   RANS: sum((mu_t/0.9) (dT/dy)^2)/sum((dT/dy)^2) with the lateral gradient of the 50M 3DNS at the same points (the manuscript used the RANS plane gradient: 0.54 and 0.63;')
    P('   its RANS gradients are steeper, which raises that ratio). SE of a ratio: first-order propagation of the two jackknife SE.')
    P(f'   {"window":26s} {"class":15s} | {"alpha_y 193M":>20s} | {"LES/193M":>14s} {"50M 3DNS/193M":>15s} {"RANS/193M":>14s}')
    for lab, a, b in REGWIN + PLWIN:
        for c in ('edge |y|>=1', 'flank |y|>=1.5'):
            S = {r: win(A[r], c, a, b) for r in A}
            a193 = alpha_y(S['193M'])
            ra = [ratio_se(alpha_y(S['20M LES']), a193), ratio_se(alpha_y(S['50M 3DNS']), a193), ratio_se(rans_alpha_y(S['50M 3DNS']), a193)]
            P(f'   {lab:26s} {c:15s} | {a193[0]:.3e} ({a193[1]:.1e}) | ' + ' '.join(f'{v[0]:6.3f} ({v[1]:5.3f})' for v in ra))
    P('')

    P('=' * 130)
    P('D. Series in 2 D bins of x/D (LSQ, class flank |y|/D>=1.5, z/D>=0.3; and class z>=0.3), value (jackknife SE); data of fig_spanwise_diffusivity.py.')
    for c in ('flank |y|>=1.5', 'z>=0.3'):
        P(f'   class {c}')
        P(f'   {"x/D bin":9s} | {"nu: 193M":>13s} {"20M LES":>13s} {"50M 3DNS":>13s} | {"alpha: 193M":>13s} {"20M LES":>13s} {"50M 3DNS":>13s}')
        for a, b in BINS:
            row = f'   {a:3d}-{b:<5d} |'
            for k in 'mh':
                for r in ('193M', '20M LES', '50M 3DNS'):
                    row += ' ' + f2(est(win(A[r], c, a, b), k, 'LSQ'))
                row += ' |'
            P(row)
    open(TABLE, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main('--rebuild' in sys.argv)
