#!/usr/bin/env python3
"""Stress-strain misalignment by location, 193M DNS (b010) or 20M LES (b006): accumulators from the stat3 files.

Usage: python3 -B dns_misalignment_extract.py c193b|c20bw
Output: figures/code/data/dns_misalignment_acc_<case>.npz (sums only; read by dns_misalignment_check.py).

Read-only on the run folders. Method as dns_fields.py (analysis/meff_c50b_c100b), Favre stress a = rho R - 2/3 rho k I, S* = deviatoric
symmetric part of grad U~ (solver operator fd_ops_f), 20M LES: a -= 2 <mu_t> S* (WALE), as dns_fields.py --les. Per node:
mu_eff = -a:S*/(2|S*|^2), cos = -a:S*/(|a||S*|), a_perp = a + 2 mu_eff S*, a_al = -2 mu_eff S*.
Valid nodes: stress not all zero, k > 0, |S*| D/U_inf > 0.05, wall nodes (z = 0) excluded, x/D 4-20, |y/D| <= 3, z/D <= 2.
Weights: cell volume |J| of the node (index spacing 1), halved on block faces i = 0, ni-1, j = 0, nj-1 (faces shared by two blocks:
x/D 10.25 between blocks 7-9 and 10-12, the y interfaces, the periodic planes y = +-3), so shared faces count once.
Only the k planes with z/D < 2.3 (plus 12 planes) are read; the gradient on the cropped slab uses the interior stencil except in the
4 planes at the cut, which are above z/D 2.3 and not used.
Classes: 0 |y/D| < 1 (film core), 1 1 <= |y/D| < 2.25 (flanks), 2 |y/D| >= 2.25 (mid-pitch).
Windows (x/D): 0 [4,10), 1 [10,20], 2 [4.75,5.25], 3 [19.5,20], 4 [4,20].
Bin sets: 'zb' z/D bins 0.05 from 0 to 2; 'lay' 0 = below z_x(x), 1 = z_x(x) to z/D 2; 'zp' z+ bins (u_tau and nu_w of the nearest plate node
of the wall file yp_<case>.npz made by wall_yplus_dns.py).
"""
import os
import sys
import json

import numpy as np

REPO = '/home/sk999/Documents/4dns_filmcooled'
sys.path.insert(0, REPO + '/dns/python')
import block_pool  # noqa: E402
from fd_ops_f import metrics, grad, volume  # noqa: E402
from tke_io_f import stat3_ncol, stat3_meta, IDX  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SCR = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/'
D, UINF = 0.00775, 86.2812
RUNS = {'c193b': ('/mnt/Elements/DNS/film_cooling/C193b_BR15', '_b010', False, SCR + 'yp_c193b.npz'),
        'c20bw': ('/mnt/Tank/DNS/film_cooling/C20bW_BR15', '_b006', True, SCR + 'yp_c20bw.npz')}
BLOCKS = (7, 8, 9, 10, 11, 12)
S0 = 0.05
WINS = [(4.0, 10.0), (10.0, 20.0 + 1e-9), (4.75, 5.25), (19.5, 20.0 + 1e-9), (4.0, 20.0 + 1e-9)]
YC = (1.0, 2.25)
ZB = np.arange(0, 2.0 + 1e-9, 0.05)
ZPE = np.array([0, 5, 10, 15, 20, 30, 40, 60, 80, 120, 160, 250, 400, 1e9])
SETS = {'zb': len(ZB) - 1, 'lay': 2, 'zp': len(ZPE) - 1}
QN = (['V', 'aS', 'aaSS', 'cos', 'cos2']
      + ['a_' + c for c in ('xx', 'yy', 'zz', 'xy', 'xz', 'yz')]
      + ['p_' + c for c in ('xx', 'yy', 'zz', 'xy', 'xz', 'yz')]
      + ['l_' + c for c in ('xx', 'yy', 'zz', 'xy', 'xz', 'yz')]
      + ['R_xx', 'R_yy', 'R_zz', 'R3k', 'rn_xx', 'rn_yy', 'rn_zz']
      + ['vang', 'vdot', 'vnorm', 'psi', 'apsi', 'psi2', 'sg_psi', 'W2', 'W2psi', 'W2apsi', 'W2psi2', 'W2sg', 'Vv'])
NQ = len(QN) + 1                    # last column: number of nodes
CH = 1 << 20


def zx_table():
    t = np.loadtxt(HERE + '/data/near_wall_boundary_zx.txt')
    return t[:, 0], t[:, 1]


def read_cols(run, b, suffix, names, kc):
    n, nk, nj, ni = b['n'], b['nk'], b['nj'], b['ni']
    ppp = nj * ni
    ncol = stat3_ncol(run, b, suffix)
    npt = (nk - kc) * ppp
    cols = [IDX[c] for c in names]
    out = {c: np.empty(npt) for c in names}
    with open(os.path.join(run, f'stat3_{n}{suffix}'), 'rb') as fh:
        fh.seek(kc * ppp * ncol * 8)
        for p0 in range(0, npt, 1 << 19):
            m = min(1 << 19, npt - p0)
            a = np.fromfile(fh, '<f8', m * ncol)
            assert a.size == m * ncol
            a = a.reshape(m, ncol)
            for c, i in zip(names, cols):
                out[c][p0:p0 + m] = a[:, i]
    return {c: v.reshape(nk - kc, nj, ni) for c, v in out.items()}, stat3_meta(run, n, suffix)['mean_time']


def slab_start(run, b):
    n, nk, nj, ni = b['n'], b['nk'], b['nj'], b['ni']
    zs = np.empty(nk)
    with open(os.path.join(run, f'grid_{n}'), 'rb') as fh:
        for k in range(nk):
            fh.seek(((k * nj + nj // 2) * ni + ni // 2) * 24 + 16)
            zs[k] = np.fromfile(fh, '<f8', 1)[0] / D
    return max(0, int(np.argmax(zs <= 2.3)) - 12)


def cost(key):
    return key[1]


def work(run, b, suffix, les, kc, ypf):
    from scipy.spatial import cKDTree
    n, nk, nj, ni = b['n'], b['nk'], b['nj'], b['ni']
    ks = nk - kc
    cols = ['rho', 'rhou', 'rhov', 'rhow', 'rhouu', 'rhovv', 'rhoww', 'rhouv', 'rhouw', 'rhovw',
            'txx', 'tyy', 'tzz', 'txy', 'txz', 'tyz'] + (['mut'] if les else [])
    C, mt = read_cols(run, b, suffix, cols, kc)
    m = {c: C[c] / mt for c in cols}
    del C
    mut = m.pop('mut', None)
    with open(os.path.join(run, f'grid_{n}'), 'rb') as fh:
        fh.seek(kc * nj * ni * 24)
        X = np.fromfile(fh, '<f8', ks * nj * ni * 3).reshape(ks, nj, ni, 3)
    M = metrics(X)
    dV = volume(M)
    buf = np.all(np.stack([m[c] for c in ('txx', 'tyy', 'tzz', 'txy', 'txz', 'tyz')], -1) == 0.0, -1)
    r = m['rho']
    U = np.stack([m['rhou'], m['rhov'], m['rhow']], -1) / r[..., None]
    a = np.empty(r.shape + (3, 3))
    for (i, j), c in {(0, 0): 'rhouu', (1, 1): 'rhovv', (2, 2): 'rhoww', (0, 1): 'rhouv', (0, 2): 'rhouw', (1, 2): 'rhovw'}.items():
        a[..., i, j] = a[..., j, i] = m[c] - r * U[..., i] * U[..., j]
    del m
    k = 0.5 * np.trace(a, axis1=-2, axis2=-1) / r
    for i in range(3):
        a[..., i, i] -= 2.0 / 3.0 * r * k
    G = grad(U, M)
    del M, U
    Sm = 0.5 * (G + np.swapaxes(G, -1, -2))
    del G
    tr = np.trace(Sm, axis1=-2, axis2=-1)
    for i in range(3):
        Sm[..., i, i] -= tr / 3
    if les:
        a -= 2.0 * mut[..., None, None] * Sm
    Sn = np.sqrt(np.einsum('...ij,...ij', Sm, Sm))
    x, y, z = X[..., 0] / D, X[..., 1] / D, X[..., 2] / D
    del X
    fw = np.ones((nj, ni))
    fw[0, :] *= 0.5
    fw[-1, :] *= 0.5
    fw[:, 0] *= 0.5
    fw[:, -1] *= 0.5
    w = dV * fw[None]
    with np.errstate(all='ignore'):
        ok = (~buf & np.isfinite(k) & (k > 0) & (Sn * D / UINF > S0) & (z > 1e-6) & (z <= 2.0) & (x >= 4.0)
              & (x <= 20.0) & (np.abs(y) <= 3.0 + 1e-6) & np.all(np.isfinite(a), axis=(-1, -2)))
    ntot = int(ok.sum())
    acc = {s: np.zeros((3, len(WINS), nb, NQ)) for s, nb in SETS.items()}
    if ntot == 0:
        return acc
    a, S, w, x, y, z, rk = a[ok], Sm[ok], w[ok], x[ok], y[ok], z[ok], (r * k)[ok]
    del Sm, r, k, buf, Sn, dV
    ypd = np.load(ypf)
    tree = cKDTree(np.c_[ypd['x'], ypd['y']])
    utn = np.sqrt(ypd['tau'] / ypd['rho']) / ypd['nuw']          # u_tau / nu_w (1/m) per plate node
    tx, tz = zx_table()
    for c0 in range(0, ntot, CH):
        sl = slice(c0, min(ntot, c0 + CH))
        A, Sx, W, xx, yy, zz, RK = a[sl], S[sl], w[sl], x[sl], y[sl], z[sl], rk[sl]
        aS = np.einsum('nij,nij->n', A, Sx)
        S2 = np.einsum('nij,nij->n', Sx, Sx)
        an = np.sqrt(np.einsum('nij,nij->n', A, A))
        mu = -aS / (2 * S2)
        P = A + 2 * mu[:, None, None] * Sx
        L = -2 * mu[:, None, None] * Sx
        cs = -aS / (an * np.sqrt(S2))
        ij = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
        va = np.c_[A[:, 0, 2], A[:, 1, 2]]
        vs = -np.c_[Sx[:, 0, 2], Sx[:, 1, 2]]
        na, ns = np.hypot(*va.T), np.hypot(*vs.T)
        okv = (na > 0) & (ns > 0)
        dot = (va * vs).sum(1)
        cross = vs[:, 0] * va[:, 1] - vs[:, 1] * va[:, 0]
        psi = np.where(okv, np.arctan2(cross, dot), 0.0)
        sg = np.where(yy < 0, -1.0, 1.0)
        w2 = np.where(okv, ns ** 2, 0.0)
        cols = [np.ones_like(aS), -aS, an * np.sqrt(S2), cs, cs ** 2]
        cols += [A[:, i, j] ** 2 for i, j in ij] + [P[:, i, j] ** 2 for i, j in ij] + [L[:, i, j] ** 2 for i, j in ij]
        cols += [A[:, i, i] + 2.0 / 3.0 * RK for i in range(3)] + [2.0 / 3.0 * RK]
        cols += [1.0 + A[:, i, i] / (2.0 / 3.0 * RK) for i in range(3)]
        cols += [np.where(okv, 1.0, 0.0), np.where(okv, dot, 0.0), np.where(okv, na * ns, 0.0), psi, np.abs(psi), psi ** 2,
                 psi * sg, w2, w2 * psi, w2 * np.abs(psi), w2 * psi ** 2, w2 * psi * sg, np.where(okv, 1.0, 0.0)]
        Q = np.stack(cols, 1) * W[:, None]
        Q = np.c_[Q, np.ones(len(W))]                             # last column: node count (unweighted)
        Q[:, -1] = 1.0
        cl = np.where(np.abs(yy) < YC[0], 0, np.where(np.abs(yy) < YC[1], 1, 2))
        zxp = np.interp(xx, tx, tz)
        zb = np.clip(np.floor(zz / 0.05 + 1e-9).astype(int), 0, len(ZB) - 2)
        lay = (zz >= zxp).astype(int)
        _, nn = tree.query(np.c_[xx, yy])
        zp = zz * D * utn[nn]
        zpb = np.clip(np.searchsorted(ZPE, zp, side='right') - 1, 0, len(ZPE) - 2)
        for wi, (x0, x1) in enumerate(WINS):
            sel = (xx >= x0) & (xx < x1)
            if not sel.any():
                continue
            for sname, bidx in (('zb', zb), ('lay', lay), ('zp', zpb)):
                nb = SETS[sname]
                flat = (cl[sel] * nb + bidx[sel])
                for q in range(NQ):
                    acc[sname][:, wi, :, q] += np.bincount(flat, weights=Q[sel, q], minlength=3 * nb).reshape(3, nb)
    return acc


def main():
    case = sys.argv[1]
    run, suffix, les, ypf = RUNS[case]
    info = json.load(open(run + '/case_info.json'))
    B = {b['n']: b for b in info['blocks']}
    jobs, costs = [], {}
    for n in BLOCKS:
        b = B[n]
        kc = slab_start(run, b)
        npt = (b['nk'] - kc) * b['nj'] * b['ni']
        key = (n, int(1.0 * block_pool.GB + 1500 * npt))
        costs[key] = key[1]
        jobs.append((key, (run, b, suffix, les, kc, ypf)))
        print(f'block {n}: slab k {kc}..{b["nk"]}, {npt / 1e6:.1f} M points', flush=True)
    tot = None
    for key, acc in block_pool.run(work, jobs, lambda k: k[1], nw=3):
        print(f'block {key[0]} done', flush=True)
        tot = acc if tot is None else {s: tot[s] + acc[s] for s in tot}
    np.savez(HERE + f'/data/dns_misalignment_acc_{case}.npz', qn=np.array(QN + ['N']), zedges=ZB, zpe=ZPE, wins=np.array(WINS),
             **{s: v for s, v in tot.items()})
    print('saved')


if __name__ == '__main__':
    main()
