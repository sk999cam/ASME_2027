#!/usr/bin/env python3
"""Tables of the stress-strain misalignment check (reads data/dns_misalignment_acc_<case>.npz, written by dns_misalignment_extract.py;
the point-file cross-check reads pts.npz and xyz.npz of the scratch folder). Writes data/dns_misalignment_check_tables.txt, the tables
that are copied into data/dns_misalignment_check.txt (definitions and statements are written by hand in that file).

Usage: python3 -B dns_misalignment_check.py
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCR = '/tmp/claude-1001/-home-sk999-Documents-ASME-2027/f4c92ceb-6df8-4254-96c3-6552d15d0ecf/scratchpad/'
CLS = ['core |y|<1', 'flank 1-2.25', 'mid |y|>=2.25']
WIN = ['x 4-10', 'x 10-20', 'x 4.75-5.25', 'x 19.5-20', 'x 4-20']
DEG = 180.0 / np.pi
OUT = []


def P(s=''):
    OUT.append(s)


class Acc:
    def __init__(self, case):
        d = np.load(HERE + f'/data/dns_misalignment_acc_{case}.npz')
        self.qn = list(d['qn'])
        self.s = {k: d[k] for k in ('zb', 'lay', 'zp')}
        self.zpe = d['zpe']

    def g(self, sname, cls, win, bins, q):
        """summed quantity q over classes cls (list), window win, bins (slice or list)."""
        a = self.s[sname][cls][:, win][:, bins][..., self.qn.index(q)]
        return float(np.sum(a))

    def cos(self, sname, cls, win, bins):
        v = self.g(sname, cls, win, bins, 'V')
        if v <= 0:
            return np.nan, np.nan
        return (self.g(sname, cls, win, bins, 'aS') / self.g(sname, cls, win, bins, 'aaSS'),
                self.g(sname, cls, win, bins, 'cos') / v)


def f(x, n=3):
    return 'nan' if not np.isfinite(x) else f'{x:.{n}f}'


def table1(A, name):
    P(f'--- Table 1 [{name}]: cos(theta) below z_x and above z_x (z_x to z/D 2), by class and x window')
    P('    R = ratio of sums  -sum V a:S* / sum V |a||S*| ;  M = volume mean of the pointwise cos  sum V cos / sum V')
    P(f'{"window":13s}{"class":14s}{"below z_x  R":>14s}{"M":>8s}{"above z_x  R":>16s}{"M":>8s}{"V share below":>16s}{"N below":>10s}')
    for wi in (0, 1, 2, 3, 4):
        for ci, cl in enumerate(CLS + ['all']):
            c = [ci] if ci < 3 else [0, 1, 2]
            b = A.cos('lay', c, wi, [0])
            u = A.cos('lay', c, wi, [1])
            vb, vu = A.g('lay', c, wi, [0], 'V'), A.g('lay', c, wi, [1], 'V')
            P(f'{WIN[wi]:13s}{cl:14s}{f(b[0]):>14s}{f(b[1]):>8s}{f(u[0]):>16s}{f(u[1]):>8s}{f(vb / (vb + vu), 2):>16s}'
              f'{int(A.g("lay", c, wi, [0], "N")):>10d}')
        P()


def profile(A, name):
    P(f'--- Profile [{name}]: cos(theta) against z/D (bins 0.05), R / M per class, x windows 4-10 and 10-20')
    for wi in (0, 1):
        P(f'{WIN[wi]}   columns: R core, R flank, R mid | M core, M flank, M mid | N core, flank, mid')
        for b in range(20):
            row = [A.cos('zb', [c], wi, [b]) for c in range(3)]
            nn = [int(A.g('zb', [c], wi, [b], 'N')) for c in range(3)]
            P(f'  z/D {0.05 * b:4.2f}-{0.05 * (b + 1):4.2f}  ' + ' '.join(f'{f(r[0]):>6s}' for r in row) + ' | '
              + ' '.join(f'{f(r[1]):>6s}' for r in row) + ' | ' + ' '.join(f'{n:>8d}' for n in nn))
        P()
    P(f'--- Profile [{name}] in wall units: z+ = z u_tau/nu_w (u_tau, nu_w of the nearest plate node, own wall shear)')
    for wi in (0, 1):
        P(f'{WIN[wi]}   columns: R core, R flank, R mid | M core, M flank, M mid | N core, flank, mid')
        for b in range(len(A.zpe) - 1):
            row = [A.cos('zp', [c], wi, [b]) for c in range(3)]
            nn = [int(A.g('zp', [c], wi, [b], 'N')) for c in range(3)]
            hi = '   inf' if A.zpe[b + 1] > 1e6 else f'{A.zpe[b + 1]:6.0f}'
            P(f'  z+ {A.zpe[b]:4.0f}-{hi}  ' + ' '.join(f'{f(r[0]):>6s}' for r in row) + ' | '
              + ' '.join(f'{f(r[1]):>6s}' for r in row) + ' | ' + ' '.join(f'{n:>8d}' for n in nn))
        P()


def comp_frac(A, cl, wi, lay, pre):
    c = lambda s: A.g('lay', [cl], wi, [lay], pre + s)  # noqa: E731
    nrm = c('xx') + c('yy') + c('zz')
    sh = 2 * (c('xy') + c('xz') + c('yz'))
    tot = nrm + sh
    parts = [c('xx') / tot, c('yy') / tot, c('zz') / tot, 2 * c('xy') / tot, 2 * c('xz') / tot, 2 * c('yz') / tot]
    return nrm / tot, parts, tot


def table2(A, name):
    P(f'--- Table 2 [{name}]: share of the squared tensor norm carried by normal components (xx, yy, zz) against shear components')
    P('    (xy, xz, yz each counted twice); fractions of one; volume-weighted sums of the squared components (SI)')
    P(f'{"window":9s}{"class":14s}{"layer":8s}{"|a|2 nrm":>9s}{"|ap|2 nrm":>10s}{"|aal|2 nrm":>11s} | share of |a_perp|2: {"xx":>6s}{"yy":>6s}{"zz":>6s}{"xy":>6s}{"xz":>6s}{"yz":>6s} | {"|ap|2/|a|2":>11s}')
    for wi in (0, 1, 2, 3):
        for ci in range(3):
            for lay in (0, 1):
                fa, _, ta = comp_frac(A, ci, wi, lay, 'a_')
                fp, pp, tp = comp_frac(A, ci, wi, lay, 'p_')
                fl, _, tl = comp_frac(A, ci, wi, lay, 'l_')
                P(f'{WIN[wi]:9s}{CLS[ci]:14s}{"below" if lay == 0 else "above":8s}{f(fa):>9s}{f(fp):>10s}{f(fl):>11s} |                  '
                  + ''.join(f'{f(x, 3):>6s}' for x in pp) + f' | {f(tp / ta):>11s}')
        P()


def aniso(A, name):
    P(f'--- Normal-stress anisotropy [{name}]: <u"u"> / (2k/3) for u"u" (xx), v"v" (yy), w"w" (zz); the ratio of sums '
      f'sum V rho R_ii / sum V (2/3 rho k) | volume mean of the pointwise ratio')
    for wi in (0, 1):
        P(f'{WIN[wi]}   per class: xx yy zz (ratio of sums) | xx yy zz (pointwise mean)')
        for ci in range(3):
            P(f'  {CLS[ci]}')
            for b in range(0, 20, 1):
                v = A.g('zb', [ci], wi, [b], 'V')
                den = A.g('zb', [ci], wi, [b], 'R3k')
                if v <= 0:
                    continue
                rs = [A.g('zb', [ci], wi, [b], 'R_' + c) / den for c in ('xx', 'yy', 'zz')]
                pm = [A.g('zb', [ci], wi, [b], 'rn_' + c) / v for c in ('xx', 'yy', 'zz')]
                P(f'    z/D {0.05 * b:4.2f}-{0.05 * (b + 1):4.2f}  ' + ' '.join(f'{f(x):>6s}' for x in rs) + ' | '
                  + ' '.join(f'{f(x):>6s}' for x in pm) + f'   zz/yy {f(rs[2] / rs[1], 2)}')
        P()
    P(f'--- Same, below z_x and above z_x [{name}]')
    P(f'{"window":9s}{"class":14s}{"layer":8s}  xx yy zz (ratio of sums)      zz/yy | xx yy zz (pointwise mean)')
    for wi in (0, 1, 2, 3):
        for ci in range(3):
            for lay in (0, 1):
                v = A.g('lay', [ci], wi, [lay], 'V')
                den = A.g('lay', [ci], wi, [lay], 'R3k')
                rs = [A.g('lay', [ci], wi, [lay], 'R_' + c) / den for c in ('xx', 'yy', 'zz')]
                pm = [A.g('lay', [ci], wi, [lay], 'rn_' + c) / v for c in ('xx', 'yy', 'zz')]
                P(f'{WIN[wi]:9s}{CLS[ci]:14s}{"below" if lay == 0 else "above":8s}  ' + ' '.join(f'{f(x):>6s}' for x in rs)
                  + f'   {f(rs[2] / rs[1], 2):>6s} | ' + ' '.join(f'{f(x):>6s}' for x in pm))
        P()


def rotation(A, name):
    P(f'--- Cross-plane shear direction [{name}]: angle psi between the vectors (a_xz, a_yz) and -(S*_xz, S*_yz) (0 = aligned),')
    P('    signed psi positive for a rotation of the stress vector from the +x towards the +y axis, multiplied by sign(y) (mirror symmetry);')
    P('    deg; V-weighted and strain-weighted (weight V |(S*_xz, S*_yz)|^2); cosR = sum V va.vs / sum V |va||vs|')
    P(f'{"window":9s}{"class":14s}{"layer":8s}{"mean|psi|":>10s}{"rms psi":>9s}{"mean psi":>9s}{"cosR":>7s} | strain-wtd: {"mean|psi|":>9s}{"rms":>7s}{"mean":>7s}')
    for wi in (0, 1, 2, 3):
        for ci in range(3):
            for lay in (0, 1):
                g = lambda q: A.g('lay', [ci], wi, [lay], q)  # noqa: E731
                vv, w2 = g('Vv'), g('W2')
                P(f'{WIN[wi]:9s}{CLS[ci]:14s}{"below" if lay == 0 else "above":8s}{f(g("apsi") / vv * DEG, 1):>10s}'
                  f'{f(np.sqrt(g("psi2") / vv) * DEG, 1):>9s}{f(g("sg_psi") / vv * DEG, 1):>9s}{f(g("vdot") / g("vnorm"), 3):>7s} |             '
                  f'{f(g("W2apsi") / w2 * DEG, 1):>9s}{f(np.sqrt(g("W2psi2") / w2) * DEG, 1):>7s}{f(g("W2sg") / w2 * DEG, 1):>7s}')
        P()


def pointfile_check():
    d = np.load(SCR + 'pts.npz')
    X = np.load(SCR + 'xyz.npz')['xyz']
    V = d['w'] / 8.0
    with np.errstate(all='ignore'):
        ok = (np.isfinite(d['c193_cos']) & np.isfinite(d['c193_S']) & (d['c193_k'] > 0) & (d['c193_S'] * 0.00775 / 86.2812 > 0.05)
              & (X[:, 2] > 1e-6) & (X[:, 2] <= 2.0) & (X[:, 0] >= 4.0) & (X[:, 0] <= 20.0))
    t = np.loadtxt(HERE + '/data/near_wall_boundary_zx.txt')
    below = X[:, 2] < np.interp(X[:, 0], t[:, 0], t[:, 1])
    cl = np.where(np.abs(X[:, 1]) < 1, 0, np.where(np.abs(X[:, 1]) < 2.25, 1, 2))
    P('--- Cross-check with the point file pts.npz (193M quantities on the 50M-grid points, weights w/8): volume mean of the pointwise cos')
    P('    mask: finite, k > 0, |S*| D/U_inf > 0.05, 0 < z/D <= 2, x/D 4-20 (the paper numbers use this file, volume mean of the pointwise cos)')
    P(f'{"window":13s}{"class":14s}{"below z_x":>10s}{"above z_x":>10s}{"N below":>9s}')
    for lab, (x0, x1) in zip(WIN, [(4, 10), (10, 20 + 1e-9), (4.75, 5.25), (19.5, 20 + 1e-9), (4, 20 + 1e-9)]):
        for c in range(4):
            m = ok & (X[:, 0] >= x0) & (X[:, 0] < x1) & ((cl == c) if c < 3 else True)
            r = [np.sum(V[m & s] * d['c193_cos'][m & s]) / np.sum(V[m & s]) for s in (below, ~below)]
            P(f'{lab:13s}{(CLS + ["all"])[c]:14s}{f(r[0]):>10s}{f(r[1]):>10s}{int((m & below).sum()):>9d}')
        P()


def main():
    for case, name in (('c193b', '193M DNS b010'), ('c20bw', '20M LES b006 (WALE stress added)')):
        if not os.path.exists(HERE + f'/data/dns_misalignment_acc_{case}.npz'):
            continue
        A = Acc(case)
        P('=' * 110)
        P(name)
        P('=' * 110)
        table1(A, name)
        profile(A, name)
        table2(A, name)
        aniso(A, name)
        rotation(A, name)
    pointfile_check()
    open(HERE + '/data/dns_misalignment_check_tables.txt', 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
