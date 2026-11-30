"""Build figures/code/data/generalisability_table.txt (paper Section 4.3, fig_generalisability.py).

Reads only (nothing is written under 4dns_filmcooled or /mnt):
  - the STAR session's functions exp_lines, rans_lines, exp_file (fig_rcs11_brsweep.py) and wmean (rcs11_windows.py),
    used unchanged for eta-bar 7-20 and the centreline eta at x/D 20 (checked against rcs11_windows.txt);
  - post_run1/wall_plate.csv of each 5M run and the 7-7-7 experiment maps for the mid-pitch eta at x/D 20, formed as in
    fig_eta_x.py / fig_aposteriori.py: ||y/D| - 2.91| < 0.1, bins of 0.1 D in x, mean of the bins within x/D 19.5-20.0.
Usage: python3 build_generalisability_table.py
"""
import os
import sys

sys.dont_write_bytecode = True
import numpy as np

STAR_PY = '/home/sk999/Documents/4dns_filmcooled/starccm/python'
sys.path.insert(0, STAR_PY)
import fig_rcs11_brsweep as F  # noqa: E402
import rcs11_windows as W  # noqa: E402
from bl_post import D, read_csv  # noqa: E402

OUTFILE = '/home/sk999/Documents/ASME_2027/figures/code/data/generalisability_table.txt'
WIN_FILE = '/home/sk999/Documents/4dns_filmcooled/starccm/rc_s11_brsweep/rcs11_windows.txt'
XE = np.arange(-2.0, 20.05, 0.1)
IDS = W.IDS
RUN_BR = {'0.5': {'sst': 0.528, 'qcrprt04': 0.525, 'prtlocal': 0.527}}   # README of rc_s11_brsweep (30 Nov)
MODELS = [('base', 'sst'), ('pr04', 'prtlocal'), ('qcr04', 'qcrprt04')]


def binned(c, v, sel):
    i = np.digitize(c[sel], XE) - 1
    n = len(XE) - 1
    ok = (i >= 0) & (i < n)
    s = np.bincount(i[ok], v[sel][ok], n)
    k = np.bincount(i[ok], None, n)
    return 0.5 * (XE[1:] + XE[:-1]), np.where(k > 0, s / np.maximum(k, 1), np.nan)


def mid20(x, y, e):
    xc, mp = binned(x, e, np.abs(np.abs(y) - 2.91) < 0.1)
    m = (xc >= 19.5) & (xc <= 20.0)
    return float(np.nanmean(mp[m]))


def exp_mid20(path):
    x = np.loadtxt(F.DB + 'x_D.txt').ravel()
    z = np.loadtxt(F.DB + 'z_D.txt').ravel()
    e = np.loadtxt(path).ravel()
    ok = np.isfinite(e)
    return mid20(x[ok], np.abs(np.mod(z + 3.0, 6.0) - 3.0)[ok], e[ok])


def rans_mid20(case):
    w = read_csv(os.path.join(F.STAR, case, 'post_run1', 'wall_plate.csv'))
    return mid20(w['X'] / D, w['Y'] / D, w['eta'])


def last_float(t):
    """cl x20 is the last numeric field of a rcs11_windows.txt row (flags are text)"""
    v = []
    for a in t[2:]:
        try:
            v.append(float(a))
        except ValueError:
            pass
    return v[-1]


def main():
    rows = []   # (BR, key, actual BR, set, id, eta_bar, cl20, mp20, flag)
    for br, code, mtag in F.BRS:
        for fst in ('modFST', 'lowFST'):
            p = F.exp_file(fst, mtag)
            if not p:
                continue
            x, L = F.exp_lines(p)
            primary = (fst == 'lowFST') == (br == '1.5')
            eid = IDS[fst][br]
            rows.append((br, 'exp1' if primary else 'exp2', float(br), fst, f'id{eid}',
                         W.wmean(x, L['span'], *W.ERRWIN), W.wmean(x, L['centre'], *W.CL_WIN[20]), exp_mid20(p), ''))
        for key, tag in MODELS:
            case = f'rans_5M_Lm25_BR{code}_FST_ZPG_p0dns_{tag}'
            x, L = F.rans_lines(case)
            rbr = RUN_BR.get(br, {}).get(tag, float(br))
            flag = 'PROVISIONAL' if (br, tag) in F.PROVISIONAL else ''
            rows.append((br, key, rbr, 'RANS5M', case.split('_p0dns_')[1], W.wmean(x, L['span'], *W.ERRWIN),
                         W.wmean(x, L['centre'], *W.CL_WIN[20]), rans_mid20(case), flag))

    # checks against rcs11_windows.txt
    ref = {}
    for line in open(WIN_FILE):
        t = line.split()
        if line.startswith('#') or len(t) < 8 or not t[0][0].isdigit():
            continue
        ref[(t[0], t[1])] = t
    names = {'base': 'SST', 'pr04': 'SST+localPrt', 'qcr04': 'QCR+Prt0.4'}
    prim = {r[0]: r[5] for r in rows if r[1] == 'exp1'}
    de, dc, dx = [], [], []
    for r in rows:
        if r[1] in names:
            t = ref[(r[0], names[r[1]])]
            de.append(abs(round(r[5] - prim[r[0]], 4) - float(t[5])))
            dc.append(abs(r[6] - last_float(t)))
        else:
            fst = r[3]
            t = [v for (b, n), v in ref.items() if b == r[0] and n.startswith('exp_' + fst)][0]
            dc.append(abs(r[6] - last_float(t)))
    chk = f'max |model - primary exp - err7-20| = {max(de):.1e}; max |cl x20 - table| = {max(dc):.1e} (table has 4 decimals)'
    print(chk)

    L = ['# Generalisation across blowing ratio, RANS 5M against the 7-7-7 experiment (paper Section 4.3). Written by build_generalisability_table.py.',
         '# Sources: starccm/rc_s11_brsweep/rcs11_windows.txt and README.md (STAR session, 30 Nov); RANS 5M post_run1/wall_plate.csv;',
         '#   7-7-7 smooth holes, CA zero, DR 1.5, ETA_CAzeroStudies (Tank database).',
         '# eta_bar = plain mean of the span-averaged line (RANS: lateral_mean in 0.1 D x bins; experiment: mean over z/D -9..9) over x/D 7-20,',
         '#   both ends included, as the "err 7-20" mean of rcs11_windows.txt. Check: model - primary experiment reproduces err7-20.',
         '# cl20 = centreline eta, mean over x/D 19.5-20.0 (RANS |y/D| < 0.1; experiment rows z/D -6, 0, 6), as "cl x20" of rcs11_windows.txt.',
         '# mp20 = mid-pitch eta, mean of the 0.1 D bins within x/D 19.5-20.0 on ||y/D| - 2.91| < 0.1 (z folded onto |y| for the experiment',
         '#   with period 6 D), as fig_eta_x.py / fig_aposteriori.py. The same definition is applied to the 5M wall_plate.csv and to the',
         '#   experiment maps (exp rows at |y/D| = 3 fall in the band). The experiment mid-pitch is therefore available at all BR.',
         '# Experiment sets: exp1 = primary (moderate FST, Tu 5.4-5.6 %, id720 BR 0.5, id721 1.0, id722 2.0, id723 3.0; BR 1.5: low FST id727, no',
         '#   moderate-FST case exists). exp2 = secondary, low FST Tu 0.5 % (id724, 726, 728, 730; none at BR 1.5 other than the primary).',
         '# BR = actual blowing ratio of the run. BR 0.5 RANS runs: SST 0.528, QCR+Pr_t 0.4 0.525, local Pr_t 0.527 (tune stalled, accepted);',
         '#   experiment at the nominal BR. BR 1.0, 1.5, 2.0, 3.0 runs within 0.2 % of the target.',
         '# Keys: base = SST (Pr_t 0.9); pr04 = SST + local Pr_t 0.4 near the hole; qcr04 = QCR + Pr_t 0.4.',
         '# flag PROVISIONAL: BR 3.0 base and pr04, not converged (pre-continuation state; eta drift 6.8 % and 1.1 % over 2000 iterations).',
         f'# Checks: {chk}.',
         '# Reference at BR 1.5 (50M, aposteriori_table.txt): base cl20 0.497, mp20 0.006; the 5M values are in the BR 1.5 rows below.',
         '#',
         f'{"BR_nom":>6} {"key":<5} {"BR_act":>6} {"set":<7} {"id/model":<9} {"eta_bar":>8} {"cl20":>7} {"mp20":>7}  flag']
    for r in rows:
        L.append(f'{r[0]:>6} {r[1]:<5} {r[2]:6.3f} {r[3]:<7} {r[4]:<9} {r[5]:8.4f} {r[6]:7.4f} {r[7]:7.4f}  {r[8]}')
    with open(OUTFILE, 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    for r in rows:
        print(r)


if __name__ == '__main__':
    main()
