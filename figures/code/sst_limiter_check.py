"""Is the SST eddy-viscosity limiter active in the film of the base RANS 50M?

Usage: python3 sst_limiter_check.py [--build]    (--build: stage 1, reads the 30 GB cell export once; stage 2 writes data/sst_limiter_check.txt)

Source: /mnt/Elements/DNS/analysis/rans50_exports/rans50_base_cells_grad.csv (read only), the cell export of the base run rans_50M_Lm25b_BR15_FST_ZPG_p0dns
(convergence.md: iteration 122686, BR 1.5925) by macros/ExportGradCells.java: exported Specific Dissipation Rate omega, Wall Distance d, Dynamic Viscosity mu, Density,
Turbulent Kinetic Energy k, Turbulent Viscosity mu_t and Smag = sqrt(2 S_ij S_ij) (full strain rate, the user field function of the macro; no vorticity measure is exported).
Stage 1 maps the cells onto the 3DNS hexes by nearest centroid (the method of analysis/meff_ransqcr_c50b/cells_to_hex.py, one to one) and stores the seven fields per hex
in the scratchpad (split_runs/hexlim_<n>.npy). Stage 2 averages the adjacent hexes onto the grid nodes (as qcr_fields.py does) and evaluates the limiter at the 3.14 M
points of the split (pts.npz / _meff_split_nearfar: same points, weights, valid-point mask, z_x table).
Limiter (Menter 2003, STAR-CCM+ SST): mu_t = rho a1 k / max(a1 omega, S F2), a1 = 0.31, F2 = tanh(arg2^2), arg2 = max(2 sqrt(k)/(0.09 omega d), 500 nu/(d^2 omega)).
Active where S F2 > a1 omega (recomputed), and where the exported mu_t is below the unlimited value rho k/omega (omega mu_t/(rho k) < 0.999): the second test does not depend on
the strain measure or F2.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/dns/python')
SCR = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/split_runs/'
CSV = '/mnt/Elements/DNS/analysis/rans50_exports/rans50_base_cells_grad.csv'
CASE = '/mnt/Tank/DNS/film_cooling/C50b_BR15'
OUT = os.path.join(HERE, 'data', 'sst_limiter_check.txt')
ZXF = os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt')
FLD = ['rho', 'mu', 'k', 'omega', 'mut', 'wd', 'Smag']
COL = {'rho': 'Density', 'mu': 'Dynamic Viscosity', 'k': 'Turbulent Kinetic Energy', 'omega': 'Specific Dissipation Rate', 'mut': 'Turbulent Viscosity',
       'wd': 'Wall Distance', 'Smag': 'Smag'}
A1 = 0.31
os.makedirs(SCR, exist_ok=True)


def avg(A):
    return 0.125 * (A[:-1, :-1, :-1] + A[:-1, :-1, 1:] + A[:-1, 1:, :-1] + A[:-1, 1:, 1:] + A[1:, :-1, :-1] + A[1:, :-1, 1:] + A[1:, 1:, :-1] + A[1:, 1:, 1:])


def build():
    import pyarrow.csv as pacsv
    from scipy.spatial import cKDTree
    t0 = time.time()
    info = json.load(open(os.path.join(CASE, 'case_info.json')))
    blocks = sorted(info['blocks'], key=lambda d: d['n'])
    cent, hdiag, off = [], [], [0]
    for b in blocks:
        G = np.fromfile(os.path.join(CASE, f'grid_{b["n"]}'), '<f8').reshape(b['nk'], b['nj'], b['ni'], 3)
        cent.append(avg(G).reshape(-1, 3))
        hdiag.append(np.linalg.norm(G[1:, 1:, 1:] - G[:-1, :-1, :-1], axis=-1).reshape(-1).astype(np.float32))
        off.append(off[-1] + len(cent[-1]))
    C = np.concatenate(cent)
    H = np.concatenate(hdiag)
    del cent, hdiag
    off = np.array(off)
    tree = cKDTree(C)
    del C
    print(f'tree built [{time.time() - t0:.0f}s]', flush=True)
    rd = pacsv.open_csv(CSV, read_options=pacsv.ReadOptions(block_size=1 << 28))
    names = [f.name for f in rd.schema]
    col = {}
    for s, key in COL.items():
        h = [n for n in names if n.startswith(key + ' (') or n == key]
        assert len(h) == 1, (key, h)
        col[s] = h[0]
    for k in 'XYZ':
        col[k] = [n for n in names if n.startswith(k + ' (')][0]
    mm = {b['n']: np.lib.format.open_memmap(os.path.join(SCR, f'hexlim_{b["n"]}.npy'), mode='w+', dtype=np.float32,
                                            shape=(b['nk'] - 1, b['nj'] - 1, b['ni'] - 1, len(FLD))) for b in blocks}
    seen = np.zeros(int(off[-1]), bool)
    worst = 0.0
    nrow = 0
    for batch in rd:
        xyz = np.column_stack([batch.column(col[k]).to_numpy(zero_copy_only=False) for k in 'XYZ'])
        d, idx = tree.query(xyz, workers=8)
        worst = max(worst, float((d / H[idx]).max()))
        assert worst < 0.4, 'centroid match too far'
        assert not seen[idx].any() and len(np.unique(idx)) == len(idx), 'match not one to one'
        seen[idx] = True
        F = np.column_stack([batch.column(col[s]).to_numpy(zero_copy_only=False) for s in FLD]).astype(np.float32)
        bi = np.searchsorted(off, idx, side='right') - 1
        for q in np.unique(bi):
            m = bi == q
            mm[blocks[q]['n']].reshape(-1, len(FLD))[idx[m] - off[q]] = F[m]
        nrow += len(idx)
        print(f'{nrow:,} rows, worst {worst:.4f} hex diagonals [{time.time() - t0:.0f}s]', flush=True)
    for v in mm.values():
        v.flush()
    assert seen.all()
    open(os.path.join(SCR, 'hexlim_DONE'), 'w').write(f'{nrow}\n')


if '--build' in sys.argv or not os.path.exists(SCR + 'hexlim_DONE'):
    build()
    if '--build' in sys.argv:
        sys.exit(0)

# ---------------------------------------------------------------- stage 2
os.environ['MEFF_REGIONS'] = 'pp'
os.environ['MEFF_SFX_C193b'] = '_b010'
sys.path.insert(0, '/home/sk999/Documents/4dns_filmcooled/analysis/meff_c50b_c100b')
import _meff_split_nearfar as SP  # noqa: E402
import _meff_pointwise_data as MP  # noqa: E402
import errorbars as eb  # noqa: E402

c = SP._load()
q, V, X, reg, names = c['q'], c['V'], c['X'], c['reg'], c['names']
x, y, z = X[:, 0], X[:, 1], X[:, 2]
_, P = eb.points(eb.CASES['C50b'], 2)
assert len(P['n']) == len(V) and np.allclose(P['w'] / 8.0, V)
F = {s: np.full(len(V), np.nan) for s in FLD}
for n in np.unique(P['n']):
    H = np.load(os.path.join(SCR, f'hexlim_{n}.npy'), mmap_mode='r')
    nk, nj, ni = (s + 1 for s in H.shape[:3])
    N = np.zeros((nk, nj, ni, len(FLD)))
    cnt = np.zeros((nk, nj, ni, 1))
    Hf = np.asarray(H, dtype=np.float64)
    for a in (0, 1):
        for b_ in (0, 1):
            for c_ in (0, 1):
                N[a:nk - 1 + a, b_:nj - 1 + b_, c_:ni - 1 + c_] += Hf
                cnt[a:nk - 1 + a, b_:nj - 1 + b_, c_:ni - 1 + c_] += 1
    N /= cnt
    sel = P['n'] == n
    for i, s in enumerate(FLD):
        F[s][sel] = N[..., i].reshape(-1)[P['idx'][sel]]
rho, mu, k, om, mut, d, S = (F[s] for s in FLD)
with np.errstate(all='ignore'):
    nu = mu / rho
    arg2 = np.maximum(2 * np.sqrt(k) / (0.09 * om * d), 500 * nu / (d ** 2 * om))
    F2 = np.tanh(arg2 ** 2)
    lim = S * F2 / (A1 * om)                         # S F2 / (a1 omega): > 1 where the limiter is active
    brad = mut * S / (rho * A1 * k)                  # Bradshaw ratio
    r_act = om * mut / (rho * k)                     # actual: < 1 where mu_t is below rho k / omega
film = ((x >= 4) & (x < 10) & (reg == names.index('wake_3_10'))) | ((x >= 10) & (x <= 20) & (reg == names.index('wake_10_25')))
ok = c['base'] & film & (z <= 2.0 + 1e-9) & (np.abs(y) <= 3.0) & np.isfinite(lim) & np.isfinite(brad) & np.isfinite(r_act)
zt = np.loadtxt(ZXF)
zx = np.interp(x, zt[:, 0], zt[:, 1])
sd = q['SD'] * MP.D / MP.UINF
L = ['# Is the SST eddy-viscosity limiter active in the film of the base RANS 50M? Written by figures/code/sst_limiter_check.py.',
     '# Source: the cell export rans50_base_cells_grad.csv of the base run (rans_50M_Lm25b_BR15_FST_ZPG_p0dns, iteration 122686, BR 1.5925), read only. Exported: omega (Specific Dissipation Rate), Wall Distance,',
     '#   Dynamic Viscosity, Density, k, mu_t and Smag = sqrt(2 S_ij S_ij) (full strain rate; no vorticity measure exported). omega WAS exported, it is not reconstructed from mu_t.',
     '# Cells -> 3DNS hexes by nearest centroid (one to one), adjacent hexes averaged onto the grid nodes, evaluated at the 3.14 M points of the paper split (same points, volume weights, valid mask k_193 > 0, k_RANS > 0,',
     '#   z_x table of the base RANS); x/D 4-20, |y/D| <= 3 (the whole pitch), z/D <= 2; below z_x and z_x to z/D 2. "with mask" = also the 193M strain mask |S*| D/U_inf > 0.05 of the split; "no mask" = without it.',
     '# Limiter (Menter 2003): mu_t = rho a1 k / max(a1 omega, S F2), a1 = 0.31, F2 = tanh(arg2^2), arg2 = max(2 sqrt(k)/(0.09 omega d), 500 nu/(d^2 omega)); strain measure used: Smag as exported.',
     '#   ACTIVE (recomputed) where S F2 > a1 omega, i.e. S F2/(a1 omega) > 1. ACTUAL: exported mu_t below the unlimited rho k/omega, omega mu_t/(rho k) < 0.999 (independent of the strain measure and of F2).',
     '#   Bradshaw ratio mu_t S/(rho a1 k) = min(S/(a1 omega), 1/F2); percentiles are volume weighted (5, 50, 95).', '']
for mk_name, mk in (('with strain mask', sd > 0.05), ('no strain mask', np.ones(len(V), bool))):
    L.append(f'=== {mk_name} ===')
    L.append(f'  {"layer":10s} {"x/D":6s} {"valid vol (m^3)":>15s} | {"active (recomp.) %":>18s} {"actual (mu_t<rho k/om) %":>25s} | S F2/(a1 om) p5 p50 p95 | Bradshaw p5 p50 p95 | omega mu_t/(rho k) p5 p50 p95')
    for ly, lm in (('below z_x', z < zx), ('above z_x', z >= zx)):
        for lab, xa, xb in (('4-20', 4, 20.001), ('4-10', 4, 10), ('10-20', 10, 20.001)):
            m = ok & mk & lm & (x >= xa) & (x < xb)
            v = V[m]
            fa = v[lim[m] > 1].sum() / v.sum()
            fb = v[r_act[m] < 0.999].sum() / v.sum()
            pl = MP.wq(lim[m], v, (0.05, 0.5, 0.95))
            pb = MP.wq(brad[m], v, (0.05, 0.5, 0.95))
            pr = MP.wq(r_act[m], v, (0.05, 0.5, 0.95))
            L.append(f'  {ly:10s} {lab:6s} {v.sum():15.3e} | {100 * fa:18.2f} {100 * fb:25.2f} | ' + ' '.join(f'{u:.3f}' for u in pl) + ' | '
                     + ' '.join(f'{u:.3f}' for u in pb) + ' | ' + ' '.join(f'{u:.3f}' for u in pr))
    L.append('')
    L.append('  where active cells lie (recomputed test; share of the valid volume of x/D 4-20; ranges as 1-99 % volume-weighted percentiles, extremes in brackets):')
    for ly, lm in (('below z_x', z < zx), ('above z_x', z >= zx)):
        m = ok & mk & lm & (x >= 4)
        a = m & (lim > 1)
        if a.sum() == 0:
            L.append(f'    {ly}: no active points')
            continue
        v = V[a]
        rng = lambda arr: ' '.join(f'{u:.2f}' for u in MP.wq(arr[a], v, (0.01, 0.5, 0.99))) + f' [{arr[a].min():.2f}, {arr[a].max():.2f}]'  # noqa: E731
        L.append(f'    {ly}: {int(a.sum())} points, {100 * V[a].sum() / V[m].sum():.2f} % of the valid volume; x/D p1 p50 p99 [min, max]: {rng(x)}; |y|/D: {" ".join(f"{u:.2f}" for u in MP.wq(np.abs(y)[a], v, (0.01, 0.5, 0.99)))} [{np.abs(y)[a].min():.2f}, {np.abs(y)[a].max():.2f}]; z/D: {rng(z)}')
    L.append('')
open(OUT, 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
