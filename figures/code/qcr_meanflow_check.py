"""Is the mean (secondary) flow of the QCR RANS 50M closer to the 193M DNS (b010) than that of the base RANS 50M?

Usage: python3 qcr_meanflow_check.py --grid base|qcr   (stage 1, once per run: reads the 30 GB gradient export, writes the n4-grid cache to the scratchpad)
       python3 qcr_meanflow_check.py --layer           (stage 2, once: layer samples of both runs from the cell-route nodal fields, scratchpad)
       python3 qcr_meanflow_check.py                   (stage 3: analysis, writes data/qcr_meanflow_check.txt)
Read only on /mnt and in 4dns_filmcooled. Definitions are those of fig_mean_features.py (grid, smoothing, vortex core, theta), n7_swap_lateral.py / balance.py (layer grid, coolant c,
J[w, c] through z_x, lateral flux through y = +-0.5 D below z_x) and fig_coolant_budget.py / fig_swap_lateral.py; nothing is redefined.
"""
import os
import sys
import time

import numpy as np
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
import fig_mean_features as MF  # noqa: E402

SCR = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/split_runs/'
OUT = os.path.join(HERE, 'data', 'qcr_meanflow_check.txt')
GRAD = '/mnt/Elements/DNS/analysis/rans50_exports/rans50_{}_cells_grad.csv'
HEX = {'base': '/mnt/Tank/DNS/analysis/meff_ransqcr_c50b/sst_cells', 'qcr': '/mnt/Tank/DNS/analysis/meff_ransqcr_c50b/qcr'}
VERTEX = '/mnt/Tank/DNS/analysis/meff_ransp0_c50b'
D, UINF = MF.D, MF.UINF
os.makedirs(SCR, exist_ok=True)


# ------------------------------------------------------------------ stage 1: n4-grid cache from the gradient export (as MF.build_rans, gradient export for U, V, W, T and omega_x)
def build_grid(tag):
    import pyarrow.csv as pacsv
    from scipy.spatial import cKDTree
    t0 = time.time()
    V = np.load(MF.VOL)
    gx, gy, gz = V['x'], V['y'], V['z']
    cp = float(np.load(MF.RCACHE)['cp'])
    want = {'u': 'Velocity[i]', 'v': 'Velocity[j]', 'w': 'Velocity[k]', 'dVdz': 'dVdz', 'dWdy': 'dWdy', 'T': 'Temperature', 'X': 'X', 'Y': 'Y', 'Z': 'Z'}
    rd0 = pacsv.open_csv(GRAD.format(tag), read_options=pacsv.ReadOptions(block_size=1 << 28))
    names = [f.name for f in rd0.schema]
    del rd0
    col = {}
    for s, key in want.items():
        h = [n for n in names if n == key or n.startswith(key + ' (')]
        assert len(h) == 1, (key, h)
        col[s] = h[0]
    rd = pacsv.open_csv(GRAD.format(tag), read_options=pacsv.ReadOptions(block_size=1 << 28), convert_options=pacsv.ConvertOptions(include_columns=list(col.values())))
    keep, n = [], 0
    for b in rd:
        a = {s: b.column(c).to_numpy(zero_copy_only=False) for s, c in col.items()}
        x, y, z = a['X'] / D, a['Y'] / D, a['Z'] / D
        m = (x > -2.3) & (x < 20.3) & (np.abs(y) < 3.3) & (z > -0.15) & (z < 3.3)
        keep.append(np.column_stack([a[s][m] for s in ('u', 'v', 'w', 'T', 'dVdz', 'dWdy', 'X', 'Y', 'Z')]))
        n += b.num_rows
        if (n // 400000) % 20 == 0:
            print(n, sum(len(k) for k in keep), f'[{time.time() - t0:.0f}s]', flush=True)
    A = np.concatenate(keep)
    del keep
    P = A[:, 6:9] / D
    t0k = A[:, 3] + (A[:, :3] ** 2).sum(1) / (2 * cp)
    q = np.column_stack([A[:, 0], A[:, 1], A[:, 2], (MF.T0INF - t0k) / (MF.T0INF - MF.T0COOL), (A[:, 5] - A[:, 4]) * D / UINF])      # omega_x D/U_inf = (dW/dy - dV/dz) D/U_inf
    tr = cKDTree(P)
    X, Y, Z = np.meshgrid(gx, gy, gz, indexing='ij')
    G = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    d, i = tr.query(G, k=8, workers=16)
    w = 1.0 / np.maximum(d, 1e-6)
    w /= w.sum(1, keepdims=True)
    far = (d[:, 0] > 0.2).reshape(X.shape)
    out = {}
    for j, name in enumerate(('U', 'V', 'W', 'theta', 'omx_n')):
        g = (q[i, j] * w).sum(1).reshape(X.shape)
        g[far] = np.nan
        out[name] = g.astype(np.float32)
    np.savez(SCR + f'qm_grid_{tag}.npz', x=gx, y=gy, z=gz, n_rows=n, cp=cp, **out)
    print('done', tag, n, f'[{time.time() - t0:.0f}s]')


# ------------------------------------------------------------------ stage 2: layer samples (cell-route nodal fields -> balance.py layer grid, trilinear with the cached locate_c50.npz)
def build_layer():
    sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/analysis/wall_layer_balance')
    sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/analysis/jk193_combined')
    sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/dns/python')
    import balance as BAL
    from tke_io import load_case
    _, bl = load_case(BAL.CASES['c50b']['run'])
    blocks = [bl[n] for n in sorted(bl)]
    z = np.load(os.path.join(BAL.W, 'locate_c50.npz'))
    cor, w, found = z['cor'], z['w'], z['found']
    p1, _, s1, _ = BAL.points()
    n1 = len(p1)
    cor, w, found = cor[:n1], w[:n1], found[:n1]
    off = np.cumsum([0] + [b['nk'] * b['nj'] * b['ni'] for b in blocks])
    for tag in ('base', 'qcr'):
        fl = {k: np.full(cor.shape, np.nan) for k in ('u', 'v', 'w', 'T', 'rho')}
        acc = {k: np.zeros(cor.shape) for k in fl}
        for i, b in enumerate(blocks):
            n = b['n']
            m = (cor >= off[i]) & (cor < off[i + 1])
            if not m.any():
                continue
            H = np.load(os.path.join(HEX[tag], f'hex_{n}.npy')).astype(np.float64)       # u, v, w, T, k, mut, rho, vol
            nk, nj, ni = (s + 1 for s in H.shape[:3])
            N = np.zeros((nk, nj, ni, H.shape[-1]))        # the QCR hex arrays also hold the modelled stresses (fields 8-13)
            cnt = np.zeros((nk, nj, ni, 1))
            for a in (0, 1):
                for b_ in (0, 1):
                    for c_ in (0, 1):
                        N[a:nk - 1 + a, b_:nj - 1 + b_, c_:ni - 1 + c_] += H
                        cnt[a:nk - 1 + a, b_:nj - 1 + b_, c_:ni - 1 + c_] += 1
            N /= cnt
            Rv = np.load(os.path.join(VERTEX, f'rans_{n}.npy'), mmap_mode='r')              # wall nodes: U = V = W = 0 exactly in the vertex export
            wall = (Rv[..., 2] == 0) & (Rv[..., 3] == 0) & (Rv[..., 4] == 0)
            for j in range(3):
                N[..., j][wall] = 0.0
            rows, cols = np.nonzero(m)
            idx = cor[rows, cols] - off[i]
            for k, j in (('u', 0), ('v', 1), ('w', 2), ('T', 3), ('rho', 6)):
                acc[k][rows, cols] = N[..., j].reshape(-1)[idx] * w[rows, cols]
        for k in fl:
            v = acc[k].sum(axis=-1)
            v[~found] = np.nan
            fl[k] = v.reshape(s1)
        np.savez(SCR + f'qm_layer_{tag}.npz', **fl)
        print('layer sample', tag, flush=True)


if '--grid' in sys.argv:
    build_grid(sys.argv[sys.argv.index('--grid') + 1])
    sys.exit(0)
if '--layer' in sys.argv:
    build_layer()
    sys.exit(0)

# ------------------------------------------------------------------ stage 3: analysis
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/analysis/wall_layer_balance')
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/analysis/jk193_combined')
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/dns/python')
import balance as BAL  # noqa: E402
import n7_swap_lateral as SW  # noqa: E402

BR = {'base': 1.5925, 'qcr': 1.5613}
SMOOTH = MF.SIG


def smooth(a):
    return ndi.gaussian_filter(np.nan_to_num(np.asarray(a, dtype=np.float64)), SMOOTH, mode='nearest')


def fields(name):
    """Smoothed om (omega_x D/U), v, w (/U_inf) on the n4 grid, as MF.load; name: dns | base | qcr | base_ref (existing rans50_mean_grid cache)."""
    if name == 'dns':
        d = np.load(MF.VOL)
        om, v, w = d['omx'] * D / UINF, d['U'][..., 1] / UINF, d['U'][..., 2] / UINF
    elif name == 'base_ref':
        d = np.load(MF.RCACHE)
        om, v, w = d['omx_n'], d['V'] / UINF, d['W'] / UINF
    else:
        d = np.load(SCR + f'qm_grid_{name}.npz')
        om, v, w = d['omx_n'], d['V'] / UINF, d['W'] / UINF
    return dict(x=d['x'], y=d['y'], z=d['z'], om=smooth(om), v=smooth(v), w=smooth(w))


def plane_metrics(F, i):
    """one cross-plane i: circulation (mean of both half planes, main-sign sign convention y > 0 negative), peak, core centroid, rms v, w."""
    y, z = F['y'], F['z']
    dy, dz = y[1] - y[0], z[1] - z[0]
    om, v, w = F['om'][i], F['v'][i], F['w'][i]
    hz = (z >= -1e-9) & (z <= 2.0 + 1e-9)
    out = {}
    G_tot, G_main, pk, yc, zc, rv, rw = [], [], [], [], [], [], []
    for side in (1, -1):
        hy = (side * y >= -1e-9) & (side * y <= 3.0 + 1e-9)
        sub = side * om[np.ix_(hy, hz)] * (-1.0)          # sign so that the main vortex of either side is positive (y > 0: omega_x < 0)
        yy, zz = y[hy], z[hz]
        G_tot.append(sub.sum() * dy * dz)
        main = np.where(sub > 0, sub, 0.0)
        G_main.append(main.sum() * dy * dz)
        zmask = (zz[None, :] >= MF.ZMIN_C) & (np.abs(yy[:, None]) < MF.YMAX_C) & (main > 0)
        cand = np.where(zmask, main, 0.0)
        p = cand.max()
        pk.append(p)
        reg = ndi.label(cand >= MF.FRAC_C * p)[0]
        k0 = reg[np.unravel_index(cand.argmax(), cand.shape)]
        wgt = np.where(reg == k0, cand, 0.0)
        yc.append((wgt.sum(1) * np.abs(yy)).sum() / wgt.sum())
        zc.append((wgt.sum(0) * zz).sum() / wgt.sum())
        rv.append((v[np.ix_(hy, hz)] ** 2).mean())
        rw.append((w[np.ix_(hy, hz)] ** 2).mean())
    return dict(G=0.5 * sum(G_tot), Gm=0.5 * sum(G_main), pk=0.5 * sum(pk), yc=0.5 * sum(yc), zc=0.5 * sum(zc),
                rv=np.sqrt(0.5 * sum(rv)), rw=np.sqrt(0.5 * sum(rw)))


def diff_rms(F, Fr, i):
    y, z = F['y'], F['z']
    hz = (z >= -1e-9) & (z <= 2.0 + 1e-9)
    out = []
    for side in (1, -1):
        hy = (side * y >= -1e-9) & (side * y <= 3.0 + 1e-9)
        ix = np.ix_(hy, hz)
        out.append(((F['v'][i][ix] - Fr['v'][i][ix]) ** 2 + (F['w'][i][ix] - Fr['w'][i][ix]) ** 2).mean())
    return np.sqrt(0.5 * sum(out))


names = ['dns', 'base', 'qcr', 'base_ref']
FL = {n: fields(n) for n in names}
x = FL['dns']['x']
assert all(np.allclose(FL[n]['x'], x) for n in names)
XS_ = [5.0, 10.0, 15.0, 20.0]
WIN = (('4-10', 4.0, 10.0), ('10-20', 10.0, 20.0), ('4-20', 4.0, 20.0))
ix_all = np.nonzero((x >= 4.0 - 1e-9) & (x <= 20.0 + 1e-9))[0]
PM = {n: {i: plane_metrics(FL[n], i) for i in ix_all} for n in names}
DF = {n: {i: diff_rms(FL[n], FL['dns'], i) for i in ix_all} for n in ('base', 'qcr', 'base_ref')}

# ---- fluxes: 193M from the stored n7_swap_lateral.npz, RANS from the layer samples of the cell route (stage 2)
NPZ = '/mnt/Elements/DNS/analysis/asme2027_figs/wall_balance/n7_swap_lateral.npz'
sw = np.load(NPZ)
tab = np.loadtxt(os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt'))
zx_all = np.interp(BAL.XS, tab[:, 0], tab[:, 1])
sel = (BAL.XS >= 3.0 - 1e-9) & (BAL.XS <= 20.0 + 1e-9)
zs = BAL.ZS
FLUX = {}
for tag in ('base', 'qcr'):
    s = np.load(SCR + f'qm_layer_{tag}.npz')
    rho, u, v, w, T = (s[k] for k in ('rho', 'u', 'v', 'w', 'T'))
    h0 = BAL.CP * T + 0.5 * (u * u + v * v + w * w)
    zero = np.zeros_like(rho)
    F = {'p0_rho': rho, 'p0_rhou': rho * u, 'p0_rhov': rho * v, 'p0_rhow': rho * w, 'p0_rhoh0': rho * h0, 'p0_mut': zero, 'p0_mu': zero,
         'p0_dcdx': zero, 'p0_dcdy': zero, 'p0_dcdz': zero, 'p0_dcsdz': zero, 'p0_buf': zero}
    P = SW.parts(F, 'rans')
    FLUX[tag] = dict(J=SW.G * SW.swap(P, P, zs, zx_all)['J'][sel], lat=SW.G * SW.lateral(P, zs, zx_all)['mean_ye0.5'][sel])
xf = BAL.XS[sel]
FLUX['dns'] = dict(J=sw['swap_w193_c193_J'], lat=sw['lat_zx_193_mean_ye0.5'])
FLUX['base_ref'] = dict(J=sw['swap_wRANS_cRANS_J'], lat=sw['lat_zx_rans_mean_ye0.5'])
assert np.allclose(sw['x_D'], xf)


def wmean(vals, xs, a, b):
    m = (xs >= a - 1e-9) & (xs <= b + 1e-9)
    return float(np.nanmean(vals[m]))


def share(q, b, d):
    return (q - b) / (d - b) if abs(d - b) > 0 else float('nan')


L = ['# Mean (secondary) flow of the QCR RANS 50M against the base RANS 50M and the 193M DNS (b010), BR 1.5. Written by figures/code/qcr_meanflow_check.py.',
     f'# BR (convergence.md): base {BR["base"]}, QCR {BR["qcr"]} (193M 1.527): a 2 % lower BR in the QCR run changes the mean flow as well.',
     '# Sources and routes: RANS runs by the CELL route for both (one route): n4-grid fields (0.05 D, x/D -2.3..20, |y/D| <= 3, z/D <= 3) by inverse-distance interpolation of the 8 nearest cells of the gradient',
     '#   export rans50_{base,qcr}_cells_grad.csv (U, V, W, T, omega_x = dW/dy - dV/dz; theta from T0 = T + |U|^2/(2 cp), cp of the existing cache), as fig_mean_features.build_rans; 193M DNS: n4_volume_c193b.npz.',
     '#   All three smoothed with the Gaussian SIG = (2, 3, 3) cells of fig_mean_features (same as the paper analysis). Flux items: layer samples of the cell-route nodal fields (sst_cells / qcr hex arrays of',
     '#   meff_ransqcr_c50b, adjacent hexes averaged on the nodes, wall nodes U = 0 as qcr_fields.py) on the balance.py layer grid (trilinear, locate_c50.npz); 193M: stored n7_swap_lateral.npz.',
     '# CONTROL (route): "base (existing cache)" = rans50_mean_grid.npz (reference export, vertex-type route of the paper figures) for items 1-2 and the stored RANS flux of n7_swap_lateral.npz for item 3.',
     '# Definitions: 1. circulation Gamma/(U_inf D) = integral of omega_x D/U_inf dy dz over the half pitch y/D 0-3, z/D 0-2 (sign taken so that the main vortex is positive; mean of the two sides), Gamma_main = the',
     '#   main-sign part only; peak |omega_x| D/U_inf of the main sign (|y|/D < 1.5, z/D >= 0.05); core = |omega_x|-weighted centroid of the connected region above 0.5 of the peak (fig_mean_features).',
     '#   2. rms of the mean v and w (/U_inf) over the same half-pitch plane (mean of the two sides, y and z as they are); rms difference to the 193M DNS sqrt(mean((v - v_D)^2 + (w - w_D)^2)).',
     '#   3. J_w^m = pitch-integral of <rho w> c~ through z = z_x(x) (J[w, c] of n7_swap_lateral.py, no x averaging, g s^-1 m^-1) and the lateral mean flux <rho v> c~ through y = +-0.5 D from the wall to z_x,',
     '#   + away from the centreline (lat_zx_*_mean_ye0.5), x/D stations every 0.25 D; c = (h0_inf - h0)/(h0_inf - h0_c), h0 = cp T + |U|^2/2.',
     '#   Windows x/D 4-10, 10-20, 4-20: mean over the x slices (0.05 D in 1-2, 0.25 D in 3); stations x/D 5, 10, 15, 20. Nothing beyond x/D 20.',
     '#   Share of the gap closed = (QCR - base)/(DNS - base) (signed; > 1 overshoot, < 0 moved away). For the rms-difference quantity (distance to the DNS) the share is (d_base - d_QCR)/d_base.',
     '']


def block(title, getter, unit='', fmt='{:9.4f}'):
    L.append(title)
    L.append(f'  {"x/D":8s} {"193M":>9s} {"base":>9s} {"QCR":>9s} {"base(ref)":>9s} | {"QCR-base":>9s} {"share":>8s}')
    rows = [(f'x/D {int(s)}', s, s) for s in XS_] + [(f'{n}', a, b) for n, a, b in WIN]
    for lab, a, b in rows:
        v = {k: getter(k, a, b, lab) for k in ('dns', 'base', 'qcr', 'base_ref')}
        sh = share(v['qcr'], v['base'], v['dns'])
        L.append(f'  {lab:8s} ' + ' '.join(fmt.format(v[k]) for k in ('dns', 'base', 'qcr', 'base_ref')) + f' | {fmt.format(v["qcr"] - v["base"])} {sh:8.2f}')
    L.append('')


def pm_get(key):
    def g(k, a, b, lab):
        if lab.startswith('x/D'):
            i = int(np.abs(x - a).argmin())
            return PM[k][i][key]
        sl = [i for i in ix_all if a - 1e-9 <= x[i] <= b + 1e-9]
        return float(np.mean([PM[k][i][key] for i in sl]))
    return g


block('1a. Circulation of the half-pitch plane, Gamma/(U_inf D), signed total', pm_get('G'))
block('1b. Circulation of the main-sign vorticity only (CRVP and its wall-side main-sign region), Gamma_main/(U_inf D)', pm_get('Gm'))
block('1c. Peak |omega_x| D/U_inf of the main sign', pm_get('pk'))
block('1d. Vortex core |y_c|/D (omega_x-weighted centroid)', pm_get('yc'))
block('1e. Vortex core z_c/D', pm_get('zc'))
block('2a. rms of the mean v / U_inf over the half-pitch plane', pm_get('rv'))
block('2b. rms of the mean w / U_inf over the half-pitch plane', pm_get('rw'))
L.append('2c. rms difference of (v, w) to the 193M DNS / U_inf (distance to the DNS; share = (d_base - d_QCR)/d_base)')
L.append(f'  {"x/D":8s} {"base":>9s} {"QCR":>9s} {"base(ref)":>9s} | {"share":>8s}')
for lab, a, b in [(f'x/D {int(s)}', s, s) for s in XS_] + list(WIN):
    def g(k):
        if lab.startswith('x/D'):
            return DF[k][int(np.abs(x - a).argmin())]
        return float(np.mean([DF[k][i] for i in ix_all if a - 1e-9 <= x[i] <= b + 1e-9]))
    L.append(f'  {lab:8s} {g("base"):9.4f} {g("qcr"):9.4f} {g("base_ref"):9.4f} | {(g("base") - g("qcr")) / g("base"):8.2f}')
L.append('')


def fl_get(key):
    def g(k, a, b, lab):
        v = FLUX[k][key]
        if lab.startswith('x/D'):
            return float(v[int(np.abs(xf - a).argmin())])
        return wmean(v, xf, a, b)
    return g


block('3a. J_w^m, mean coolant flux through z_x, g s^-1 m^-1 (193M: stored; base and QCR: cell route; base(ref): stored vertex route)', fl_get('J'), fmt='{:9.2f}')
block('3b. Lateral mean coolant flux through y = +-0.5 D below z_x, g s^-1 m^-1, + away from the centreline', fl_get('lat'), fmt='{:9.2f}')
open(OUT, 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
