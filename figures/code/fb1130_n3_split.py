"""Feedback 30 Nov 2026, item N3 (193M part): where the volume with Delta/eta_K,193 > 2 of the 193M mesh lies.

Usage: python3 fb1130_n3_split.py [out_txt]     (reads only; ~ minutes; prints the table)

Definition (as combined_pass.resolution(), jk193_combined): Delta = (dV)^(1/3), dV = |J| of the metric Jacobian
(fd_ops_f.volume of fd_ops_f.metrics), eta = eta_K,193 of b010 from
/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/eta_b010/eta_<n>.npy; volume-weighted; points with x/D <= 20;
the stored eta is NaN where the dissipation is not positive (those points are counted as "no eta" and left out of the
shares, as the script does).
Region of each point: regions_pp masks (/mnt/Tank/DNS/analysis/regions_pp/C193b_BR15/region_<n>.npy): hole metering,
hole diffuser, exit, jet (x/D 0-3), near film (x/D 3-10), far film (x/D 10-20 here), approach layer (z/D <= 1.5, x/D <= -3).
Points with no region: 'free stream' if z/D >= 4 (mti.REGIONS['freestream']), else 'other' (z/D 2-4 above the film,
sides of the pitch, upstream and above the approach layer, and any point in no box).
Two variants: (A) z/D >= 0 only (exactly the domain of the stored histogram domain_x20, which excludes the hole interior
and the plenum, z/D < 0); (B) all points with x/D <= 20 including z/D < 0.
The 'buf' (sponge) flag of the stored histogram needs stat3 data and is not applied; the total of (A) is compared with the
stored value of length_hist_x20_c193b_b010.npz.
"""
import json
import os
import sys

import numpy as np

AN = '/home/sk999/Documents/4dns_filmcooled/analysis/'
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/dns/python')
import fd_ops_f  # noqa: E402

RUN = '/mnt/Elements/DNS/film_cooling/C193b_BR15'
ETA = '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/eta_b010/eta_%d.npy'
REGD = '/mnt/Tank/DNS/analysis/regions_pp/C193b_BR15/region_%d.npy'
D = 0.00775
NAMES = ['hole_metering', 'hole_diffuser', 'exit', 'jet_0_3', 'near_film_3_10', 'far_film_10_20', 'approach_layer',
         'free_stream_z>=4', 'other']


def main():
    info = json.load(open(RUN + '/case_info.json'))
    V = {v: np.zeros(len(NAMES)) for v in 'AB'}
    G2 = {v: np.zeros(len(NAMES)) for v in 'AB'}
    NOETA = {v: np.zeros(len(NAMES)) for v in 'AB'}
    hist = {v: [np.zeros(len(NAMES)) for _ in range(1)] for v in 'AB'}
    allD = {v: [] for v in 'AB'}
    for b in sorted(info['blocks'], key=lambda d: d['n']):
        n = b['n']
        sh = (b['nk'], b['nj'], b['ni'])
        X = np.fromfile(f'{RUN}/grid_{n}', '<f8').reshape(sh + (3,))
        dV = fd_ops_f.volume(fd_ops_f.metrics(X))
        eta = np.load(ETA % n).astype(np.float64)
        ids = np.load(REGD % n)
        x, z = X[..., 0] / D, X[..., 2] / D
        cls = np.where(ids < 0, -1, ids)
        # regions_pp index: ['hole_metering','hole_diffuser','exit','near_jet_0_3','wake_3_10','wake_10_25','upstream_bl']
        c = np.full(sh, 8, np.int8)
        c[(ids < 0) & (z >= 4)] = 7
        for k in range(7):
            c[ids == k] = k
        with np.errstate(invalid='ignore', divide='ignore'):
            De = np.cbrt(dV) / eta
        xm = x <= 20.0 + 1e-9
        for v, zm in (('A', z >= -1e-9), ('B', np.ones(sh, bool))):
            m = xm & zm
            fin = np.isfinite(De)
            for k in range(len(NAMES)):
                s = m & (c == k)
                V[v][k] += dV[s & fin].sum()
                G2[v][k] += dV[s & fin & (De > 2)].sum()
                NOETA[v][k] += dV[s & ~fin].sum()
            allD[v].append((De[m & fin].astype(np.float32), dV[m & fin].astype(np.float32)))
        print('block', n, flush=True)
    out = []
    P = out.append
    for v, title in (('A', 'A: z/D >= 0, x/D <= 20 (the domain of the stored histogram)'), ('B', 'B: all points x/D <= 20 incl. hole interior and plenum (z/D < 0)')):
        tot, tot2 = V[v].sum(), G2[v].sum()
        P(f'193M b010 Delta/eta_K,193 > 2, variant {title}')
        P(f'{"region":20s} {"volume share of domain":>24s} {"share of region > 2":>20s} {"share of all volume > 2 (excess)":>34s} {"volume w/o eta (eps<=0)":>24s}')
        for k, nm in enumerate(NAMES):
            if V[v][k] <= 0:
                continue
            P(f'{nm:20s} {V[v][k] / tot:24.4f} {G2[v][k] / V[v][k]:20.4f} {G2[v][k] / tot2 if tot2 else 0:34.4f} {NOETA[v][k] / (V[v][k] + NOETA[v][k]):24.4f}')
        P(f'{"TOTAL":20s} {1.0:24.4f} {tot2 / tot:20.4f}')
        De = np.concatenate([a for a, _ in allD[v]])
        w = np.concatenate([w_ for _, w_ in allD[v]]).astype(np.float64)
        o = np.argsort(De)
        cw = np.cumsum(w[o]) / w.sum()
        P(f'  volume-weighted median Delta/eta: {De[o][np.searchsorted(cw, 0.5)]:.3f}')
        P('')
    d = np.load('/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_c193b_b010.npz')
    P(f'stored domain_x20: share > 2 = {float(d["domain_x20_V_De_gt2"]) / float(d["domain_x20_V"]):.4f}, V = {float(d["domain_x20_V"]):.6g}')
    txt = '\n'.join(out)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
