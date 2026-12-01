"""Delta/eta_K,193 for every mesh, one eta field (the 193M b010) dividing all meshes (paper Fig. 2, panels a-c).

Usage: python3 resolution_eta193.py CASE [OUT.npz]
       CASE: c193b | c100b | c50b | c20bW | rans5
       default OUT: /home/sk999/Documents/ASME_2027/figures/code/data/resolution_eta193_<CASE>.npz
Delta = (cell volume)^(1/3). eta = Kolmogorov length of the 193M b010 (eta_b010/eta_<n>.npy, read only).
Mapping of eta onto the other meshes: NEAREST 193M NODE, found with a k-d tree inside the 193M block of the same number
(the five-block hole and the 23 blocks are the same family on every mesh). Cell volume of a 3DNS node: |J| of the metric
Jacobian (fd_ops_f), as in combined_pass.resolution(). RANS 5M: STAR cell volume and the nearest 193M node of
res_rans5/map_eta.py (cells.npz, mapped.npz) for the plate regions; hole cells by nearest 193M node of the hole (as before).
Points whose nearest 193M node has no eta (eps <= 0: inlet buffer, some free stream) are left out, as in the stored histograms.
Regions (all y): domain = z/D >= 0, x/D <= 20; film = x/D 2.36-20, 0 <= z/D <= 4; hole = regions_pp ids 0 + 1 (metering +
diffuser); diffuser = id 1 only. Per region: histogram (160 bins of 0.05 from 0 to 8, clipped), V, V above 2, maximum, count.
Writes only OUT (under figures/code/data).
"""
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

CASE = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else f'/home/sk999/Documents/ASME_2027/figures/code/data/resolution_eta193_{CASE}.npz'
AN = '/home/sk999/Documents/4dns_filmcooled/analysis/'
sys.path.insert(0, AN + '../dns/python')
import fd_ops_f  # noqa: E402

D = 0.00775
EDGES = np.round(np.arange(0.0, 8.0 + 1e-9, 0.05), 2)
ROOT = {'c193b': '/mnt/Elements/DNS/film_cooling/C193b_BR15', 'c100b': '/mnt/Elements/DNS/film_cooling/C100b_BR15',
        'c50b': '/mnt/Tank/DNS/film_cooling/C50b_BR15', 'c20bW': '/mnt/Tank/DNS/film_cooling/C20bW_BR15'}
REG = {'c193b': 'C193b', 'c100b': 'C100b', 'c50b': 'C50b', 'c20bW': 'C20bW'}
RUN193 = ROOT['c193b']
ETA193 = '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/eta_b010/eta_%d.npy'
NAMES = ['domain', 'film', 'hole', 'diffuser']


class Acc:
    def __init__(self):
        self.h = {k: np.zeros(len(EDGES) - 1) for k in NAMES}
        self.V = dict.fromkeys(NAMES, 0.0)
        self.V2 = dict.fromkeys(NAMES, 0.0)
        self.mx = dict.fromkeys(NAMES, 0.0)
        self.n = dict.fromkeys(NAMES, 0)

    def add(self, k, De, V):
        ok = np.isfinite(De)
        if not ok.any():
            return
        De, V = De[ok], V[ok]
        self.h[k] += np.histogram(np.clip(De, 0, EDGES[-1] - 1e-9), EDGES, weights=V)[0]
        self.V[k] += V.sum()
        self.V2[k] += V[De > 2].sum()
        self.mx[k] = max(self.mx[k], De.max())
        self.n[k] += int(ok.sum())

    def regions(self, x, z, hole, diff, De, V):
        self.add('domain', De[(z >= -1e-9) & (x <= 20.0)], V[(z >= -1e-9) & (x <= 20.0)])
        m = (z >= -1e-9) & (z <= 4.0) & (x >= 2.36) & (x <= 20.0)
        self.add('film', De[m], V[m])
        self.add('hole', De[hole], V[hole])
        self.add('diffuser', De[diff], V[diff])

    def save(self):
        d = {'edges': EDGES}
        for k in NAMES:
            d.update({f'{k}_hist': self.h[k], f'{k}_V': self.V[k], f'{k}_V_gt2': self.V2[k], f'{k}_max': self.mx[k],
                      f'{k}_n': self.n[k]})
        np.savez(OUT, **d)
        for k in NAMES:
            print(CASE, k, 'share>2 %.4f' % (self.V2[k] / self.V[k]), 'max %.2f' % self.mx[k], 'n', self.n[k], flush=True)
        print('wrote', OUT)


def run3dns(case):
    info = json.load(open(ROOT[case] + '/case_info.json'))
    info193 = {b['n']: b for b in json.load(open(RUN193 + '/case_info.json'))['blocks']}
    acc = Acc()
    dmax_rel = 0.0
    for b in sorted(info['blocks'], key=lambda d: d['n']):
        n = b['n']
        X = np.fromfile(f'{ROOT[case]}/grid_{n}', '<f8').reshape(b['nk'], b['nj'], b['ni'], 3)
        ids = np.load(f'/mnt/Tank/DNS/analysis/regions_pp/{REG[case]}_BR15/region_{n}.npy')
        x, z = X[..., 0] / D, X[..., 2] / D
        hole = (ids == 0) | (ids == 1)
        want = ((z >= -1e-9) & (x <= 20.0 + 1e-9)) | hole
        dV = fd_ops_f.volume(fd_ops_f.metrics(X))
        if case == 'c193b':
            eta = np.load(ETA193 % n).astype(np.float64)
        else:
            b3 = info193[n]
            X3 = np.fromfile(f'{RUN193}/grid_{n}', '<f8').reshape(b3['nk'], b3['nj'], b3['ni'], 3)
            et = np.load(ETA193 % n).astype(np.float64).ravel()
            keep = np.flatnonzero((X3[..., 0] / D <= 21.0).ravel() | (X3[..., 2] < 0).ravel())
            tree = cKDTree(X3.reshape(-1, 3)[keep])
            eta = np.full(X.shape[:3], np.nan)
            w = np.flatnonzero(want.ravel())
            d, i = tree.query(X.reshape(-1, 3)[w], k=1, workers=8)
            eta.reshape(-1)[w] = et[keep[i]]
            dmax_rel = max(dmax_rel, float(d.max() / D))
            del X3, tree
        with np.errstate(invalid='ignore', divide='ignore'):
            De = np.cbrt(dV) / eta
        De = np.where(want, De, np.nan)
        acc.regions(x, z, hole, ids == 1, De, dV)
        print(case, 'block', n, 'max nearest distance so far %.3f D' % dmax_rel, flush=True)
    return acc


def runrans5():
    c = np.load('/mnt/Tank/DNS/analysis/res_rans5/cells.npz')
    m = np.load('/mnt/Tank/DNS/analysis/res_rans5/mapped.npz')
    s = m['sel']
    V, xyz = c['V'][s], c['xyz'][s]
    x, z = xyz[:, 0] / D, xyz[:, 2] / D
    eta = np.where(m['inside'] & np.isfinite(m['eta']) & (m['eta'] > 0), m['eta'], np.nan)
    with np.errstate(invalid='ignore', divide='ignore'):
        De = np.cbrt(V) / eta
    acc = Acc()
    no = np.zeros(len(V), bool)
    acc.regions(x, z, no, no, De, V)
    # hole cells: nearest 193M node (blocks 1-5, z/D < 0.3) is a hole node within one local longest edge of it
    from length_scales import edge_max
    xyz, Vc = c['xyz'], c['V']
    info = json.load(open(RUN193 + '/case_info.json'))
    lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
    for n in (1, 2, 3, 4, 5):
        b = [q for q in info['blocks'] if q['n'] == n][0]
        X = np.fromfile(f'{RUN193}/grid_{n}', '<f8').reshape(b['nk'], b['nj'], b['ni'], 3)
        ids = np.load(f'/mnt/Tank/DNS/analysis/regions_pp/C193b_BR15/region_{n}.npy')
        P = X[(ids == 0) | (ids == 1)]
        lo, hi = np.minimum(lo, P.min(0)), np.maximum(hi, P.max(0))
    pad = 3e-3
    cand = np.flatnonzero(np.all((xyz >= lo - pad) & (xyz <= hi + pad), 1) & (xyz[:, 2] < 0.3 * D))
    P = xyz[cand]
    best = np.full(len(cand), np.inf)
    et_ = np.full(len(cand), np.nan)
    hn = np.full(len(cand), np.nan)
    cid = np.full(len(cand), -1)
    for b in sorted(info['blocks'], key=lambda d: d['n']):
        n = b['n']
        X = np.fromfile(f'{RUN193}/grid_{n}', '<f8').reshape(b['nk'], b['nj'], b['ni'], 3)
        keep = ((X[..., 2] < 0.3 * D) & np.all((X >= lo - pad) & (X <= hi + pad), -1)).ravel()
        if not keep.any():
            continue
        h = edge_max(X).ravel()
        et = np.load(ETA193 % n).ravel()
        ids = np.load(f'/mnt/Tank/DNS/analysis/regions_pp/C193b_BR15/region_{n}.npy').ravel()
        idk = np.flatnonzero(keep)
        d, i = cKDTree(X.reshape(-1, 3)[idk]).query(P, k=1, workers=8)
        u = d < best
        j = idk[i[u]]
        best[u] = d[u]
        et_[u] = et[j]
        hn[u] = h[j]
        cid[u] = ids[j]
        print('rans5 block', n, flush=True)
    inh = (best <= hn) & ((cid == 0) | (cid == 1))
    V = Vc[cand]
    with np.errstate(invalid='ignore', divide='ignore'):
        De = np.cbrt(V) / np.where(et_ > 0, et_, np.nan)
    acc.add('hole', De[inh], V[inh])
    acc.add('diffuser', De[inh & (cid == 1)], V[inh & (cid == 1)])
    return acc


(runrans5() if CASE == 'rans5' else run3dns(CASE)).save()
