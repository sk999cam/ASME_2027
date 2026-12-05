"""Four-term split of the eddy-viscosity difference (as fig_meff_split_film.py) for further RANS 50M runs against the 193M DNS (b010).

Usage: python3 meff_split_runs.py     (writes data/meff_split_runs.txt; read-only on /mnt and 4dns_filmcooled)

Same points (the 3.14 M 50M-grid points of pts.npz, the scratchpad point file of _meff_pointwise_data), same 193M values (already interpolated onto them),
same z_x table (data/near_wall_boundary_zx.txt, from the base RANS), same mask (193M |S*| D/U_inf > 0.05, wall nodes and z/D < 0.3 excluded as the point file),
same 1 D slabs and Shapley split into rho, k^1/2, L_eff, cos(theta) as _meff_split_nearfar.split_mask. Only the RANS side changes:
  base      : pts.npz (vertex route of meff_ransp0_c50b): mu_t, rho, k; L_R = mu_t/(rho k^1/2), cos = 1.
  base cells: /mnt/Tank/DNS/analysis/meff_ransqcr_c50b/sst_cells_fields (SST through the cell route of the QCR run: the control of the QCR route).
  QCR       : /mnt/Tank/DNS/analysis/meff_ransqcr_c50b/qcr_fields (qcr_fields.py of 4dns_filmcooled/analysis/meff_ransqcr_c50b): fields on the 50M grid points from the
              cell export cells_qcr.csv with the modelled Reynolds stress of STAR, a = rho R - 2/3 rho k I, mu_eff = -a:S*/(2|S*|^2), cos = -a:S*/(|a||S*|),
              L_eff = k^1/2 |b|/|S*| (|b| = |a|/(2 rho k)): the 3DNS definitions, mu_eff = rho k^1/2 L_eff cos.
g1F is not possible (no volume export; see the header written to the table).
"""
import itertools
import os
import sys

os.environ['MEFF_REGIONS'] = 'pp'
os.environ['MEFF_SFX_C193b'] = '_b010'
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
EB = '/home/sk999/Documents/4dns_filmcooled/analysis/meff_c50b_c100b'
sys.path.insert(0, EB)
import _meff_split_nearfar as SP  # noqa: E402
import errorbars as eb  # noqa: E402

OUT = os.path.join(HERE, 'data', 'meff_split_runs.txt')
ZXF = os.path.join(HERE, 'data', 'near_wall_boundary_zx.txt')
WQ = '/mnt/Tank/DNS/analysis/meff_ransqcr_c50b/'
STAR = '/home/sk999/Documents/4dns_filmcooled/starccm/'
RUNDIR = {'base': 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns', 'qcr': 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns_qcr', 'g1F': 'rans_50M_Lm25b_BR15_FST_ZPG_p0dns_g1F'}

c = SP._load()
q, V, X, reg, names = c['q'], c['V'], c['X'], c['reg'], c['names']
x, z = X[:, 0], X[:, 2]
zt = np.loadtxt(ZXF)
ZXT = (zt[:, 0], zt[:, 1])
names_, P = eb.points(eb.CASES['C50b'], 2)
assert len(P['n']) == len(V) and np.allclose(P['xyz'] / SP.D, X, atol=1e-4) and np.allclose(P['w'] / 8.0, V), 'point set differs from pts.npz'


def fields(d):
    """rho, k, mu (as the run's own eddy viscosity of the split), L, cos at the points, from the fields_<n>.npz of folder d."""
    o = {k: np.full(len(P['n']), np.nan) for k in ('rho', 'k', 'mu', 'L', 'cos')}
    for n in np.unique(P['n']):
        f = np.load(os.path.join(d, f'fields_{n}.npz'))
        sel = P['n'] == n
        for k, s in (('rho', 'rho_r'), ('k', 'k_r'), ('mu', 'meff_r'), ('L', 'L_r'), ('cos', 'cos_r')):
            o[k][sel] = f[s].ravel()[P['idx'][sel]]
    return o


RUNS = {'base': dict(rho=q['rR'], k=q['kR'], mu=q['mut'], L=c['LRd'], cos=np.ones(len(V)))}
RUNS['base (cell route)'] = fields(WQ + 'sst_cells_fields')
RUNS['QCR'] = fields(WQ + 'qcr_fields')
for nm in ('base (cell route)', 'QCR'):
    r = RUNS[nm]
    with np.errstate(all='ignore'):
        idn = np.abs(r['rho'] * np.sqrt(r['k']) * r['L'] * r['cos'] / r['mu'] - 1)
    ok = np.isfinite(idn) & (r['mu'] > 0) & (z >= 0.3)
    print(f'{nm}: mu = rho k^1/2 L cos check, max |ratio - 1| = {np.nanmax(idn[ok]):.2e} (points mu > 0, z/D >= 0.3); finite share {np.isfinite(r["mu"]).mean():.4f}')


def split(m, r):
    v = V[m]
    A = dict(rho=(q['rD'][m], r['rho'][m]), k=(np.sqrt(q['kD'][m]), np.sqrt(r['k'][m])), L=(q['LD'][m], r['L'][m]), c=(c['q']['cD'][m], r['cos'][m]))
    keys = ['rho', 'k', 'L', 'c']
    fv = {}
    for s in itertools.product([False, True], repeat=4):
        prod = np.ones(m.sum())
        for i, kk in enumerate(keys):
            prod = prod * A[kk][int(s[i])]
        t = (v * prod).sum()
        fv[s] = np.log(t) if t > 0 else np.nan
    tot = np.log((v * r['mu'][m]).sum() / (v * c['muD'][m]).sum())
    p4 = SP._shapley4(fv)
    vm = {kk: ((v * A[kk][1]).sum() / v.sum(), (v * A[kk][0]).sum() / v.sum()) for kk in keys}
    return dict(tot=tot, p4=p4, res=p4.sum() - tot, chk=(fv[(True,) * 4] - fv[(False,) * 4]) - tot, vm=vm)


film = ((x >= 3) & (x < 10) & (reg == names.index('wake_3_10'))) | ((x >= 10) & (x <= 20) & (reg == names.index('wake_10_25')))
sd = q['SD'] * SP.D / SP.UINF


def slab(r, cen, width, layer):
    fin = np.isfinite(r['rho']) & np.isfinite(r['k']) & np.isfinite(r['mu']) & np.isfinite(r['L']) & np.isfinite(r['cos'])
    b = c['base'] & fin & (r['k'] > 0) & film & (z <= 2.0 + 1e-9)
    zx = np.interp(x, *ZXT)
    lay = (z < zx) if layer == 'near' else (z >= zx)
    sl = film & lay & (np.abs(x - cen) < width / 2) & (z <= 2.0 + 1e-9) & c['base']       # layer volume of the base point set
    m = b & lay & (np.abs(x - cen) < width / 2) & (sd > 0.05)
    o = split(m, r)
    o['kept'] = V[m].sum() / V[sl].sum()
    o['cosR'] = (V[m] * r['cos'][m]).sum() / V[m].sum()
    return o


WIN = (('4-10', 7.0, 6.0), ('10-20', 15.0, 10.0), ('4-20', 12.0, 16.0))
STN = (('x/D 5', 5.0, 1.0), ('x/D 10', 10.0, 1.0), ('x/D 20', 19.5, 1.0))
CEN = np.arange(4.5, 19.5 + 1e-9, 0.25)
res = {}
for nm, r in RUNS.items():
    for layer in ('near', 'above'):
        res[(nm, layer)] = {lab: slab(r, cen, w, layer) for lab, cen, w in WIN + STN}
        res[(nm, layer, 'curve')] = [slab(r, cc_, 1.0, layer) for cc_ in CEN]
# check: base from the point file, against _meff_split_nearfar
for layer in ('near', 'above'):
    ref = SP.compute_curve(ZXT, [12.0], 16.0, layer=layer)[0]
    print(f'check base {layer}: mean 4-20 total {res[("base", layer)]["4-20"]["tot"]:+.6f} against SP {ref["tot"]:+.6f}; terms max diff '
          f'{np.abs(res[("base", layer)]["4-20"]["p4"] - ref["p4"]).max():.2e}; kept {res[("base", layer)]["4-20"]["kept"]:.4f} against {ref["kept"]:.4f}')
for nm in RUNS:
    print(nm, 'largest Shapley residual over the slab curves: below %.1e above %.1e' % tuple(max(abs(s['res']) for s in res[(nm, ly, 'curve')]) for ly in ('near', 'above')))


def readbl(run, name='bl_m_xD10.csv'):
    t = np.genfromtxt(STAR + RUNDIR[run] + '/post_run1/' + name, delimiter=',', names=True)
    return t


def gamma_mid(run):
    t = readbl(run)
    zz = t['Z_m'] / SP.D
    return {zq: float(np.interp(zq, zz, t['Intermittency'])) for zq in (0.1, 0.3, 0.5, 1.0, 2.0)}, float(t['X_m'][0] / SP.D), float(t['Y_m'][0] / SP.D)


def br(run):
    for line in open(STAR + RUNDIR[run] + '/convergence/convergence.md'):
        if line.startswith('| BR'):
            return line.split('|')[2].strip()
    return '?'


def it(run):
    return open(STAR + RUNDIR[run] + '/convergence/convergence.md').readline().split('iteration')[-1].strip()


L = ['# Four-term split of the eddy-viscosity difference to the 193M DNS (b010) for the base RANS 50M and the QCR RANS 50M (forced-intermittency run g1F: not possible, see below).',
     '# Written by figures/code/meff_split_runs.py. Same points (3.14 M 50M-grid points of pts.npz), 193M values as in the paper figure, z_x table of the base (data/near_wall_boundary_zx.txt),',
     '#   mask 193M |S*| D/U_inf > 0.05 (wall nodes, z/D < 0.3 excluded), 1 D slabs; windows 4-10, 10-20, 4-20 = one volume-weighted slab of that width; stations: slabs of 1 D at x/D 5, 10, 19.5 (x/D 20).',
     '# Terms: total = ln(sum V mu_RANS / sum V mu_eff,193M); exact Shapley split (_meff_split_nearfar._shapley4) into rho, k^1/2, L_eff, cos(theta).',
     '# Run mu: base mu_t (cos = 1, L = mu_t/(rho k^1/2)); QCR mu_eff = -a:S*/(2|S*|^2) from the modelled stress of STAR (cos(theta) of the run, L_eff = k^1/2 |b|/|S*|), 193M definitions.',
     '# QCR fields: analysis/meff_ransqcr_c50b/qcr_fields.py (4dns_filmcooled) from cells_qcr.csv, nodal means of the adjacent cells on the C50b grid; its control "base (cell route)" = the SST run through the same route.',
     '#   The base row of the paper (vertex route, pts.npz) and the cell-route base differ by the amounts listed under CONTROL (the route, not the run).',
     '# Plain ratios: mu ratio = exp(total), k^1/2 ratio, L ratio, cos(theta) of the run (volume mean; 193M value in brackets); valid = share of the layer volume that is kept (strain mask, valid points).',
     f'# Largest Shapley residual: ' + '; '.join(f'{nm} below {max(abs(s["res"]) for s in res[(nm, "near", "curve")]):.1e} above {max(abs(s["res"]) for s in res[(nm, "above", "curve")]):.1e}' for nm in RUNS), '',
     '# RUNS: blowing ratio BR and iteration of the convergence state (convergence.md): ' + '; '.join(f'{k}: BR {br(k)}, iteration {it(k)}' for k in RUNDIR), '']
G = {}
for k in RUNDIR:
    g, xx, yy = gamma_mid(k)
    G[k] = g
    L.append(f'# model intermittency, mid-pitch line (x/D {xx:.2f}, y/D {yy:.2f}) of post_run1/bl_m_xD10.csv, at z/D 0.1, 0.3, 0.5, 1.0, 2.0: ' + ', '.join(f'{v:.3f}' for v in g.values()) + f'  ({k})')
L += ['',
      '# g1F: NOT DONE. The split needs rho, k and mu_t (and S* only from the 193M) at the 3.14 M 50M-grid points of the film regions. For base and QCR these come from volume exports',
      '#   (meff_ransp0_c50b vertex export; cells_qcr.csv cell export by ExportGradCells.java / the Tank cells_*.csv). For g1F only wall_plate.csv, wall_hole.csv, centre-plane and mid-pitch',
      '#   line profiles (post_run1/bl_*.csv: velocity, density, T, k, viscosity ratio, intermittency) and the cross-plane sections compare/sec_*.csv (no density, no gradients) exist.',
      '#   A volume export of the g1F case (cell export with Velocity, Density, Turbulent Kinetic Energy, Turbulent Viscosity or its ratio and Volume, X/Y/Z, as macros/ExportGradCells.java for the',
      '#   rans50 exports; then cells_to_hex.py/qcr_fields.py --model sst or meff_fields.py) would provide it. The lines and planes cannot be turned into the volume split without an approximation.', '']
for layer, nm_l in (('near', 'BELOW z_x'), ('above', 'ABOVE z_x')):
    L.append(f'{nm_l}   (term columns: total rho k^1/2 L_eff cos | plain ratios: mu k^1/2 L cos_run (cos_193) | valid share)')
    for nm in RUNS:
        L.append(f'  run {nm}')
        L.append(f'    {"window":8s} {"total":>7s} {"rho":>7s} {"k^1/2":>7s} {"L_eff":>7s} {"cos":>7s} | {"mu r":>6s} {"k^1/2 r":>7s} {"L r":>6s} {"cos run":>7s} {"(193M)":>7s} | {"valid":>6s}')
        for lab in [w[0] for w in WIN + STN]:
            s = res[(nm, layer)][lab]
            vm = s['vm']
            L.append(f'    {lab:8s} {s["tot"]:+7.3f} ' + ' '.join(f'{v:+7.3f}' for v in s['p4']) +
                     f' | {np.exp(s["tot"]):6.3f} {vm["k"][0] / vm["k"][1]:7.3f} {vm["L"][0] / vm["L"][1]:6.3f} {vm["c"][0]:7.3f} {vm["c"][1]:7.3f} | {s["kept"]:6.3f}')
    for nm in ('base (cell route)', 'QCR'):
        L.append(f'  difference {nm} - base (paper, vertex route): total rho k^1/2 L_eff cos')
        for lab in [w[0] for w in WIN + STN]:
            a, b = res[(nm, layer)][lab], res[('base', layer)][lab]
            L.append(f'    {lab:8s} {a["tot"] - b["tot"]:+7.3f} ' + ' '.join(f'{v:+7.3f}' for v in a['p4'] - b['p4']))
    L.append(f'  CONTROL: base (cell route) - base (vertex route) is the route difference; QCR - base (cell route):')
    for lab in [w[0] for w in WIN + STN]:
        a, b = res[('QCR', layer)][lab], res[('base (cell route)', layer)][lab]
        L.append(f'    {lab:8s} {a["tot"] - b["tot"]:+7.3f} ' + ' '.join(f'{v:+7.3f}' for v in a['p4'] - b['p4']))
    L.append('')
open(OUT, 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
