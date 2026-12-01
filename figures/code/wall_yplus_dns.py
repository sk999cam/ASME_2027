#!/usr/bin/env python3
"""First-node y+ on the plate of the 3DNS runs, x/D 4-20, whole pitch (node data written to the scratch folder).

Usage: python3 -B wall_yplus_dns.py <case> <out.npz>    case in c20bw (stat3 b006), c50b (b006), c100b (b006), c193b (b010)
Method of analysis/res_rans5/wall_utau.py (4dns_filmcooled, same definition as resolution() in jk193_combined): per plate
node (z = 0) of the blocks that reach the plate, tau_w = mu(<T>) |U_1 - U_0| / dz with U = <rho u>/<rho>, level 1 the first
interior k level (distance dz from the wall), u_tau = sqrt(tau_w / <rho>_w), nu_w = mu_w / <rho>_w (Sutherland as tke_budget.py),
y+ = dz u_tau / nu_w. Nodes with non-zero mean momentum at the wall (hole exit) are dropped. Each simulation uses its own tau_w.
Reads only the two k planes needed. Read-only on the run folders. Saves x/D, y/D, tau_w, rho_w, nu_w, dz, dx, dy, y+ of the nodes
with 4 <= x/D <= 20.
"""
import os
import sys

import numpy as np

REPO = '/home/sk999/Documents/4dns_filmcooled'
sys.path.insert(0, REPO + '/dns/python')
from tke_io_f import IDX, load_case, stat3_meta, stat3_ncol  # noqa: E402

RUNS = {'c20bw': ('/mnt/Tank/DNS/film_cooling/C20bW_BR15', 6),
        'c50b': ('/mnt/Tank/DNS/film_cooling/C50b_BR15', 6),
        'c100b': ('/mnt/Elements/DNS/film_cooling/C100b_BR15', 6),
        'c193b': ('/mnt/Elements/DNS/film_cooling/C193b_BR15', 10)}
D = 0.00775


def planes(path, k0, k1, per_plane):
    with open(path, 'rb') as fh:
        fh.seek(k0 * per_plane * 8)
        a = np.fromfile(fh, '<f8', (k1 - k0) * per_plane)
    assert a.size == (k1 - k0) * per_plane, path
    return a


def main():
    RUN, B = RUNS[sys.argv[1]]
    sfx = f'_b{B:03d}'
    _, bl = load_case(RUN)
    out = {k: [] for k in ('x', 'y', 'tau', 'rho', 'nuw', 'dz', 'dx', 'dy', 'yp')}
    for n in sorted(bl):
        b = bl[n]
        nk, nj, ni = b['nk'], b['nj'], b['ni']
        g = os.path.join(RUN, f'grid_{n}')
        z0 = planes(g, nk - 1, nk, nj * ni * 3).reshape(nj, ni, 3)
        if not (np.abs(z0[..., 2]) < 1e-9).any():
            continue
        X2 = planes(g, nk - 2, nk, nj * ni * 3).reshape(2, nj, ni, 3)
        x = X2[1, ..., 0] / D
        wall = np.abs(X2[1, ..., 2]) < 1e-9
        if not ((x >= 4) & (x <= 20) & wall).any():
            continue
        ncol = stat3_ncol(RUN, b, sfx)
        W = stat3_meta(RUN, n, sfx)['mean_time']
        S = planes(os.path.join(RUN, f'stat3_{n}{sfx}'), nk - 2, nk, nj * ni * ncol).reshape(2, nj, ni, ncol)
        col = lambda nm: S[..., IDX[nm]]                          # noqa: E731
        r = col('rho') / W
        U = col('rhou') / col('rho')
        mom = np.abs(col('rhou')[1]) + np.abs(col('rhov')[1]) + np.abs(col('rhow')[1])
        T = col('T') / W
        mu = 0.00025 * (296.296296 + 110.4) / 296.296296 ** 1.5 * T ** 1.5 / (T + 110.4)
        dz = np.abs(X2[0, ..., 2] - X2[1, ..., 2])
        tau = mu[1] * np.abs(U[0] - U[1]) / dz
        ut = np.sqrt(tau / r[1])
        nuw = mu[1] / r[1]
        dx = np.abs(np.gradient(X2[1, ..., 0], axis=-1))
        dy = np.abs(np.gradient(X2[1, ..., 1], axis=0))
        sel = wall & (x >= 4) & (x <= 20) & (mom == 0.0)
        for k, v in (('x', x), ('y', X2[1, ..., 1] / D), ('tau', tau), ('rho', r[1]), ('nuw', nuw), ('dz', dz),
                     ('dx', dx), ('dy', dy), ('yp', dz * ut / nuw)):
            out[k].append(v[sel])
        print(f'block {n}: {int(sel.sum())} nodes', flush=True)
    out = {k: np.concatenate(v) for k, v in out.items()}
    np.savez(sys.argv[2], **out)
    print('n', out['yp'].size, 'mean y+', out['yp'].mean(), flush=True)


if __name__ == '__main__':
    main()
