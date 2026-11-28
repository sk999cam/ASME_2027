"""Span means of mu_eff evaluated at exact x stations (helper for fig_meff_maps.py, upstream blocks 7, 8, 9 only: x/D 3.22-10.25).

Why: upstream of x/D 10.25 the meff_span files bin the grid points in uniform x bins (0.05 D for the 20M LES, 0.02 D for the 193M).
The mesh x lines of blocks 7-9 are 0.026-0.045 D apart in the 20M LES (median 0.037 D) and 0.012-0.017 D in the 193M, and they curve across the
span (x spread of one i index over the span: 0.36 D). A 0.05 D bin therefore holds 1.1 to 2 mesh lines of different span subsets, which
alternates from bin to bin (aliasing of the mesh spacing with the bin width). Here the value of every (z level, span index) line is interpolated
linearly in x to the station and the span mean is formed at the station: same points of the span at every station, no bin edges.

Per station xt and z level k: sum_j w m mu / sum_j w m, w = |dy/dj| (central difference, as span_mean.py), m = 1 where |S*_193| D/U_inf > 0.05 (own
strain for the 193M; strain of the nearest 193M node for the LES, k-d tree over the 193M nodes of blocks 7-9 with z/D <= 2.4), mu = rho k^1/2 L cos
from the cached factor fields (same files and same formula as span_mean.py). m and w mu are interpolated, not mu alone, so the mask stays
consistent. Only stored mean fields are read; nothing is time-averaged. Interface nodes of blocks 7-9 count in both blocks, as in span_mean.py.

Usage: python3 _meff_span_exact.py   (writes data/span_exact_x.npz next to this file; reads /mnt read-only; about 5 min)
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/dns/python')
D, U = 0.00775, 86.2812
W = '/mnt/Tank/DNS/analysis/meff_c50b_c100b'
RUNS = {'C20bW': ('/mnt/Tank/DNS/film_cooling/C20bW_BR15', 'C20bW'),
        'C193b': ('/mnt/Elements/DNS/film_cooling/C193b_BR15', 'C193b_b010')}
BLOCKS = (7, 8, 9)
ZMAXK = 2.4
S0 = 0.05
OUT = os.path.join(HERE, 'data', 'span_exact_x.npz')
XT = np.round(np.arange(3.40, 10.2501, 0.02), 4)            # stations x/D (0.02 D, finer than any plot cell)


def grid(run, n, b):
    return np.fromfile(os.path.join(run, f'grid_{n}'), '<f8').reshape(b['nk'], b['nj'], b['ni'], 3)


def interp_rows(x, arrs, xt):
    """x [nk, nj, ni] (increasing in i), arrs list of [nk, nj, ni]; returns list of [nk, nj, nt] (NaN outside the row range)."""
    nk, nj, ni = x.shape
    rows = nk * nj
    xr = x.reshape(rows, ni)
    off = (np.arange(rows) * 1000.0)[:, None]
    flat = (xr + off).ravel()
    pos = np.searchsorted(flat, (xt[None, :] + off).ravel()).reshape(rows, -1) - np.arange(rows)[:, None] * ni
    i0 = np.clip(pos - 1, 0, ni - 2)
    x0 = np.take_along_axis(xr, i0, 1)
    x1 = np.take_along_axis(xr, i0 + 1, 1)
    t = (xt[None, :] - x0) / (x1 - x0)
    inside = (xt[None, :] >= xr[:, :1]) & (xt[None, :] <= xr[:, -1:])
    out = []
    for a in arrs:
        ar = a.reshape(rows, ni)
        v = (1 - t) * np.take_along_axis(ar, i0, 1) + t * np.take_along_axis(ar, i0 + 1, 1)
        out.append(np.where(inside, v, np.nan).reshape(nk, nj, -1))
    return out


def main():
    from tke_io_f import load_case
    from scipy.spatial import cKDTree
    t0 = time.time()
    run193, f193 = RUNS['C193b']
    _, bl193 = load_case(run193)
    P, Sv = [], []
    for n in BLOCKS:
        X = grid(run193, n, bl193[n])
        S = np.load(os.path.join(W, f193, f'fields_{n}.npz'))['S'].astype(np.float32) * D / U
        m = X[..., 2] / D <= ZMAXK + 0.05
        P.append((X[m] / D).astype(np.float32))
        Sv.append(S[m])
        del X, S
    P, Sv = np.concatenate(P), np.concatenate(Sv)
    tree = cKDTree(P)
    print(f'193M strain tree: {len(Sv)} nodes [{time.time() - t0:.0f}s]', flush=True)
    res = {}
    for case, (run, fdir) in RUNS.items():
        _, bl = load_case(run)
        num = den = None
        for n in BLOCKS:
            b = bl[n]
            X = grid(run, n, b)
            zk = X[:, 0, 0, 2] / D
            kk = np.where(zk <= ZMAXK + 1e-9)[0]
            X = X[kk]
            x = X[..., 0] / D
            wy = np.abs(np.gradient(X[..., 1] / D, axis=1))
            f = np.load(os.path.join(W, fdir, f'fields_{n}.npz'))
            with np.errstate(invalid='ignore'):
                mu = (f['rho'] * np.sqrt(np.maximum(f['k'], 0)) * f['L'] * f['cos']).astype(np.float64)[kk]
            if case == 'C193b':
                sn = f['S'].astype(np.float64)[kk] * D / U
            else:
                dd, ii = tree.query((X / D).reshape(-1, 3).astype(np.float32), workers=16)
                sn = Sv[ii].reshape(mu.shape).astype(np.float64)
            m = np.isfinite(sn) & (sn > S0) & np.isfinite(mu)
            a_num = np.where(m, wy * mu, 0.0)
            a_den = np.where(m, wy, 0.0)
            vn, vd = interp_rows(x, [a_num, a_den], XT)
            n_ = np.nansum(vn, axis=1)
            d_ = np.nansum(vd, axis=1)
            num = n_ if num is None else num + n_
            den = d_ if den is None else den + d_
            zlev = zk[kk]
            print(f'{case} block {n}: {len(kk)} z levels [{time.time() - t0:.0f}s]', flush=True)
            del X, f, mu, sn, m
        with np.errstate(all='ignore'):
            res[case] = dict(mu=np.where(den > 0, num / den, np.nan), z=zlev)     # [nk, nt]
    np.savez(OUT, x=XT, z_les=res['C20bW']['z'], mu_les=res['C20bW']['mu'], z_ref=res['C193b']['z'], mu_ref=res['C193b']['mu'])
    print('wrote', OUT)


if __name__ == '__main__':
    main()
