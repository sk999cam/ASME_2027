"""Feedback 30 Nov 2026, item N10 (Generalisation across blowing ratio): error in span-averaged eta over x/D 4-20 of the RANS 5M
runs against the experiment, with and without filling the empty 0.1 D bins of the RANS span-averaged line.

Usage: python3 fb1130_n10_gen.py [out_txt]
Same functions as build_generalisability_table.py (fig_rcs11_brsweep.rans_lines / exp_lines / exp_file, rcs11_windows.wmean).
nanmean = the table's definition (finite bins only). filled = the empty bins (coarser wall cells downstream) filled by linear interpolation in x
before the mean. Experiment lines have no empty bins in the range (checked, printed). err = model - primary experiment at the same BR
(primary: moderate FST at BR 0.5, 1.0, 2.0, 3.0; low-FST id727 at BR 1.5).
"""
import sys

import numpy as np

STAR_PY = '/home/sk999/Documents/4dns_filmcooled/starccm/python'
sys.path.insert(0, STAR_PY)
import fig_rcs11_brsweep as F  # noqa: E402
import rcs11_windows as W  # noqa: E402

MODELS = [('base', 'sst'), ('pr04 near hole', 'prtlocal'), ('QCR + Pr_t 0.4', 'qcrprt04')]
REGIONS = ((4.0, 10.0), (10.0, 20.0), (4.0, 20.0))


def fill(x, y):
    ok = np.isfinite(y)
    return np.interp(x, x[ok], y[ok])


def main():
    O = ['N10 generalisation: span-averaged eta, RANS 5M (BR sweep, p0dns) against the primary experiment; x/D 4-10 | 10-20 | 4-20; err = model - experiment (4-20)',
         '  BR   run               nanmean eb (4-10, 10-20, 4-20)   err4-20 | filled eb (4-10, 10-20, 4-20)   err4-20 | empty bins in 4-20']
    for br, code, mtag in F.BRS:
        prim = None
        for fst in ('modFST', 'lowFST'):
            p = F.exp_file(fst, mtag)
            if not p:
                continue
            if (fst == 'lowFST') == (br == '1.5'):
                x, L = F.exp_lines(p)
                m = (x >= 4) & (x <= 20)
                prim = [W.wmean(x, L['span'], *r) for r in REGIONS]
                O.append(f'  {br:>3s}  experiment ({fst})   ' + ' '.join(f'{v:.4f}' for v in prim) + f'   (non-finite bins in 4-20: {int((~np.isfinite(L["span"][m])).sum())})')
        for nm, tag in MODELS:
            case = f'rans_5M_Lm25_BR{code}_FST_ZPG_p0dns_{tag}'
            r = F.rans_lines(case)
            if r is None:
                O.append(f'  {br:>3s}  {nm:16s} missing')
                continue
            x, L = r
            a = [W.wmean(x, L['span'], *rg) for rg in REGIONS]
            sp = L['span'].copy()
            ok = np.isfinite(sp)
            lo = x[ok].min()
            sp2 = np.where(x >= lo, fill(x, np.where(x >= lo, sp, np.nan)), np.nan)
            b = [W.wmean(x, sp2, *rg) for rg in REGIONS]
            m = (x >= 4) & (x <= 20)
            O.append(f'  {br:>3s}  {nm:16s} ' + ' '.join(f'{v:.4f}' for v in a) + f'   {a[2] - prim[2]:+.4f} | ' + ' '.join(f'{v:.4f}' for v in b)
                     + f'   {b[2] - prim[2]:+.4f} | {int((~ok[m]).sum())}')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
