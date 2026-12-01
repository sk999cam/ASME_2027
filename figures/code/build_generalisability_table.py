"""Build figures/code/data/generalisability_table.txt (paper Section 4.3, fig_generalisability.py).

Reads only (nothing is written under 4dns_filmcooled or /mnt):
  - the STAR session's functions exp_lines, rans_lines, exp_file (fig_rcs11_brsweep.py) and wmean (rcs11_windows.py),
    used unchanged for the span-averaged eta over x/D 4-10, 10-20, 4-20 (and the old 7-20) and the centreline eta at
    x/D 5, 10, 20 (old 7-20 error and x/D 20 centreline checked against rcs11_windows.txt);
  - post_run1/wall_plate.csv of each 5M run and the 7-7-7 experiment maps for the mid-pitch eta at x/D 5, 10, 20, formed as in
    fig_eta_x.py / fig_aposteriori.py: ||y/D| - 2.91| < 0.1, bins of 0.1 D in x, mean of the bins inside the station window.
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
RUN_BR = {'0.5': {'sst': 0.528, 'qcrprt04': 0.525, 'prtlocal': 0.527,    # README of rc_s11_brsweep (30 Nov)
                  'hf1': 0.5265, 'm3': 0.5276}}                          # hf1, m3 (GGDH): mdot_coolant of post_run1/reports.txt / (3.664e-3 kg/s x 0.5)
# (key, case tag); the GGDH cases are named _m3 (Daly & Harlow 1970, macro HfM3.java)
MODELS = [('base', 'sst'), ('pr04', 'prtlocal'), ('qcr04', 'qcrprt04'), ('hf1', 'hf1'), ('ggdh', 'm3')]
REGIONS = ((4.0, 10.0), (10.0, 20.0), (4.0, 20.0))     # span-averaged eta, owner decision 2026-11-30
OLD_WIN = (7.0, 20.0)                                  # the old error window, kept
ST = (5, 10, 20)
ST_WIN = {5: (4.75, 5.25), 10: (9.75, 10.25), 20: (19.5, 20.0)}     # = W.CL_WIN


def binned(c, v, sel):
    i = np.digitize(c[sel], XE) - 1
    n = len(XE) - 1
    ok = (i >= 0) & (i < n)
    s = np.bincount(i[ok], v[sel][ok], n)
    k = np.bincount(i[ok], None, n)
    return 0.5 * (XE[1:] + XE[:-1]), np.where(k > 0, s / np.maximum(k, 1), np.nan)


def fill(x, e):
    """Empty (NaN) bins filled by linear interpolation in x between the first and last finite bin (no extrapolation)."""
    ok = np.isfinite(e)
    out = np.full(len(e), np.nan)
    if ok.any():
        m = (x >= x[ok].min()) & (x <= x[ok].max())
        out[m] = np.interp(x[m], x[ok], e[ok])
    return out


def mid_line(x, y, e):
    """mid-pitch line (x/D bins of 0.1 D, ||y/D| - 2.91| < 0.1)"""
    return binned(x, e, np.abs(np.abs(y) - 2.91) < 0.1)


def exp_mid(path):
    x = np.loadtxt(F.DB + 'x_D.txt').ravel()
    z = np.loadtxt(F.DB + 'z_D.txt').ravel()
    e = np.loadtxt(path).ravel()
    ok = np.isfinite(e)
    return mid_line(x[ok], np.abs(np.mod(z + 3.0, 6.0) - 3.0)[ok], e[ok])


def rans_mid(case):
    w = read_csv(os.path.join(F.STAR, case, 'post_run1', 'wall_plate.csv'))
    return mid_line(w['X'] / D, w['Y'] / D, w['eta'])


EMPTY = []    # (BR, key, line, empty bins in x/D 4-20, bins, empty bins in x/D 10-20, bins, region 4-20 covered after the fill)


def measures(br, key, x, span, centre, mid):
    """filled values (used) and finite-bin values (audit) of one run: regions of the span line, stations of the centreline and mid-pitch lines.
    mid = (x, line) of the mid-pitch line."""
    mx, mp = mid
    out = {}
    for tag, fl in (('', True), ('fin', False)):
        s = fill(x, span) if fl else span
        c = fill(x, centre) if fl else centre
        m = fill(mx, mp) if fl else mp
        out['eb' + tag] = [W.wmean(x, s, *r) for r in REGIONS]
        out['old' + tag] = W.wmean(x, s, *OLD_WIN)
        out['cl' + tag] = [W.wmean(x, c, *ST_WIN[k]) for k in ST]
        out['mp' + tag] = [W.wmean(mx, m, *ST_WIN[k]) for k in ST]
    for ln, xx, ee in (('span', x, span), ('centre', x, centre), ('midpitch', mx, mp)):
        m4, m10 = (xx >= 4) & (xx <= 20), (xx >= 10) & (xx <= 20)
        EMPTY.append((br, key, ln, int((~np.isfinite(ee[m4])).sum()), int(m4.sum()), int((~np.isfinite(ee[m10])).sum()), int(m10.sum()),
                      bool(np.all(np.isfinite(fill(xx, ee)[m4])))))
    return out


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
    rows = []   # dict per row
    for br, code, mtag in F.BRS:
        for fst in ('modFST', 'lowFST'):
            p = F.exp_file(fst, mtag)
            if not p:
                continue
            x, L = F.exp_lines(p)
            primary = (fst == 'lowFST') == (br == '1.5')
            key = 'exp1' if primary else 'exp2'
            m = measures(br, key, x, L['span'], L['centre'], exp_mid(p))
            rows.append(dict(br=br, key=key, bract=float(br), set=fst, id=f'id{IDS[fst][br]}', eb=m['eb'], old=m['oldfin'], ebfin=m['ebfin'],
                             cl=m['cl'], mp=m['mp'], clfin=m['clfin'], mpfin=m['mpfin'], flag=''))
        for key, tag in MODELS:
            case = f'rans_5M_Lm25_BR{code}_FST_ZPG_p0dns_{tag}'
            x, L = F.rans_lines(case)
            rbr = RUN_BR.get(br, {}).get(tag, float(br))
            flag = 'PROVISIONAL' if (br, tag) in F.PROVISIONAL else ''
            m = measures(br, key, x, L['span'], L['centre'], rans_mid(case))
            rows.append(dict(br=br, key=key, bract=rbr, set='RANS5M', id=case.split('_p0dns_')[1], eb=m['eb'], old=m['oldfin'], ebfin=m['ebfin'],
                             cl=m['cl'], mp=m['mp'], clfin=m['clfin'], mpfin=m['mpfin'], flag=flag))

    # errors against the primary experiment
    prim = {r['br']: r for r in rows if r['key'] == 'exp1'}
    for r in rows:
        if r['key'] in ('exp1', 'exp2'):
            r['err'] = r['olderr'] = r['errfin'] = np.nan
        else:
            r['err'] = r['eb'][2] - prim[r['br']]['eb'][2]
            r['errfin'] = r['ebfin'][2] - prim[r['br']]['ebfin'][2]
            r['olderr'] = r['old'] - prim[r['br']]['old']

    # checks against rcs11_windows.txt (old quantities)
    ref = {}
    for line in open(WIN_FILE):
        t = line.split()
        if line.startswith('#') or len(t) < 8 or not t[0][0].isdigit():
            continue
        ref[(t[0], t[1])] = t
    names = {'base': 'SST', 'pr04': 'SST+localPrt', 'qcr04': 'QCR+Prt0.4', 'hf1': 'SST+HF.1', 'ggdh': 'SST+GGDH'}
    de, dc = [], []
    for r in rows:
        if r['key'] in names:
            t = ref[(r['br'], names[r['key']])]
            k = 2 if t[2].startswith('(') else 0     # the HF.1 label has three words: its numeric fields are shifted by 2
            de.append(abs(round(r['olderr'], 4) - float(t[5 + k])))
            dc.append(abs(r['clfin'][2] - last_float(t)))
        else:
            t = [v for (b, n), v in ref.items() if b == r['br'] and n.startswith('exp_' + r['set'])][0]
            dc.append(abs(r['clfin'][2] - last_float(t)))
    chk = f'max |model - primary exp - err7-20 of rcs11_windows.txt| = {max(de):.1e}; max |cl x20 - rcs11_windows.txt| = {max(dc):.1e} (that file has 4 decimals)'
    print(chk)

    L = ['# Generalisation across blowing ratio, RANS 5M against the 7-7-7 experiment (paper Section 4.3). Written by build_generalisability_table.py.',
         '# Rebuilt 2026-11-30 on the regions and stations of the owner decision: regions x/D 4-10, 10-20, 4-20; stations x/D 5, 10, 20. Nothing beyond x/D 20.',
         '# Sources: starccm/rc_s11_brsweep/rcs11_windows.txt and README.md (STAR session, 30 Nov); RANS 5M post_run1/wall_plate.csv;',
         '#   7-7-7 smooth holes, CA zero, DR 1.5, ETA_CAzeroStudies (Tank database).',
         '# DEFINITIONS (NEW columns)',
         '# eb4-10, eb10-20, eb4-20 = span-averaged eta, plain mean of the span-averaged line (RANS: lateral_mean in 0.1 D x bins; experiment: mean over',
         '#   z/D -9..9 per x) over x/D 4-10, 10-20, 4-20, both ends included (the method of the "err 7-20" mean of rcs11_windows.txt, other limits).',
         '# err4-20 = eb4-20 of the model minus eb4-20 of the primary experiment at the same BR (positive = model above the data); not formed for experiment rows.',
         '#   Primary experiment: moderate FST (Tu 5.4-5.6 %), id720 BR 0.5, id721 1.0, id722 2.0, id723 3.0; at BR 1.5 the low-FST id727 (Tu 0.5 %),',
         '#   no moderate-FST case exists there. exp1 = primary, exp2 = secondary (low FST id724, 726, 728, 730; none at BR 1.5 other than the primary).',
         '# cl5, cl10, cl20 = centreline eta (RANS |y/D| < 0.1; experiment rows z/D -6, 0, 6), mean over x/D 4.75-5.25, 9.75-10.25, 19.5-20.0',
         '#   (windows of rcs11_windows.txt; the aposteriori table uses +-0.26 D at x/D 5 and 10, a difference of the order of 1e-3).',
         '# mp5, mp10, mp20 = mid-pitch eta, ||y/D| - 2.91| < 0.1 in 0.1 D x bins (z folded onto |y| with period 6 D for the experiment, whose rows at',
         '#   |y/D| = 3 fall in the band), mean of the bins in the same three windows. The same definition on the 5M wall_plate.csv and on the experiment maps.',
         '# OLD columns (kept for audit): ebold7-20 = span-averaged eta over x/D 7-20; errold7-20 = its model - primary experiment (rcs11_windows.txt "err7-20").',
         '#   cl20 and mp20 are unchanged by the rebuild (same station window).',
         '# BR = actual blowing ratio of the run. BR 0.5 RANS runs: SST 0.528, QCR+Pr_t 0.4 0.525, local Pr_t 0.527 (tune stalled, accepted);',
         '#   experiment at the nominal BR. BR 1.0, 1.5, 2.0, 3.0 runs within 0.2 % of the target.',
         '# Keys: base = SST (Pr_t 0.9); pr04 = SST + local Pr_t 0.4 near the hole; qcr04 = QCR + Pr_t 0.4;',
         '#   hf1 = SST + HF.1 (Sandberg et al. 2018, Eq. 17a, field-function Pr_t; cases _hf1); ggdh = SST + GGDH (Daly & Harlow 1970, C_theta 0.3;',
         '#   isotropic Pr_t field function plus anisotropic energy source; cases _m3). hf1 and ggdh BR 0.5: BR_act 0.527 and 0.528 (mdot_coolant of reports.txt).',
         '#   The M2 (Azzi & Lakehal) runs did not converge and are not in the table.',
         '# flag PROVISIONAL: BR 3.0 base and pr04, not converged (unsteady after one continuation; the rows hold the end state of post_run1, written 1 Dec;',
         '#   eta_plate over the last 2000 iterations: base 0.0282-0.0300, pr04 0.0438-0.0468). BR 3.0 qcr04, hf1, ggdh converged (hf1: continuity residual rising).',
         f'# Checks (old quantities): {chk}.',
         '# GAP FILLING (all NEW columns and the OLD ebold/errold are NOT filled): empty 0.1 D bins of a line (RANS wall cells too coarse downstream) are filled by',
         '#   linear interpolation in x between the first and last finite bin before any region mean, station value or error; no extrapolation. Finite-bin means weight',
         '#   x/D 4-10 more than 10-20 and bias the RANS high; they are kept in the AUDIT block below the table, with the empty-bin counts. OLD columns = finite-bin.',
         '# Missing sources: none (no nan cell except err4-20 / errold7-20 of experiment rows, which are not formed).',
         '# Reference at BR 1.5 (50M, aposteriori_table.txt): base cl20 0.497, mp20 0.006; the 5M values are in the BR 1.5 rows below.',
         '#',
         f'{"BR_nom":>6} {"key":<5} {"BR_act":>6} {"set":<7} {"id/model":<9} {"eb4-10":>7} {"eb10-20":>8} {"eb4-20":>7} {"err4-20":>8} '
         f'{"cl5":>7} {"cl10":>7} {"cl20":>7} {"mp5":>7} {"mp10":>7} {"mp20":>7} {"ebold7-20":>9} {"errold7-20":>10}  flag']
    f4 = lambda v: f'{v:+.4f}' if np.isfinite(v) else 'nan'     # noqa: E731
    for r in rows:
        L.append(f'{r["br"]:>6} {r["key"]:<5} {r["bract"]:6.3f} {r["set"]:<7} {r["id"]:<9} {r["eb"][0]:7.4f} {r["eb"][1]:8.4f} {r["eb"][2]:7.4f} '
                 f'{f4(r["err"]):>8} {r["cl"][0]:7.4f} {r["cl"][1]:7.4f} {r["cl"][2]:7.4f} {r["mp"][0]:7.4f} {r["mp"][1]:7.4f} {r["mp"][2]:7.4f} '
                 f'{r["old"]:9.4f} {f4(r["olderr"]):>10}  {r["flag"]}')
    L += ['#', '# AUDIT: finite-bin values (no gap filling; the first version of the NEW columns)',
          f'# {"BR_nom":>6} {"key":<5} {"ebf4-10":>8} {"ebf10-20":>9} {"ebf4-20":>8} {"errf4-20":>9} {"clf5":>7} {"clf10":>7} {"clf20":>7} {"mpf5":>7} {"mpf10":>7} {"mpf20":>7}']
    for r in rows:
        L.append(f'# {r["br"]:>6} {r["key"]:<5} {r["ebfin"][0]:8.4f} {r["ebfin"][1]:9.4f} {r["ebfin"][2]:8.4f} {f4(r["errfin"]):>9} '
                 + ' '.join(f'{v:7.4f}' for v in r['clfin'] + r['mpfin']))
    L += ['#', '# EMPTY 0.1 D bins per run and line: in x/D 4-20 | in x/D 10-20 | region 4-20 covered after the fill (the RANS 5M lines end at x/D 20, last bin 19.95 may stay empty)',
          f'# {"BR_nom":>6} {"key":<5} {"line":<9} {"4-20":>9} {"10-20":>9} covered']
    for br, key, ln, n4, t4, n10, t10, cov in EMPTY:
        L.append(f'# {br:>6} {key:<5} {ln:<9} {n4:4d}/{t4:<4d} {n10:4d}/{t10:<4d} {"yes" if cov else "NO"}')
    with open(OUTFILE, 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
