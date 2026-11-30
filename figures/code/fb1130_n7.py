"""Feedback 30 Nov 2026, item N7: centreline eta of the RANS 50M with uniform Pr_t = 0.4 at x/D = 20 against the 193M DNS.

Usage: python3 fb1130_n7.py [out_txt]
Definition of fig_eta_x / fig_aposteriori: wall_plate.csv faces of rans_50M_Lm25b_BR15_FST_ZPG_p0dns_prt04, |y/D| < 0.1, bins of 0.1 D in x,
value at x/D 20 = mean of the bins 19.5-20.0 (fig_eta_x.at). 193M DNS b010 from the plate-vertex cache. Also the base run and Pr_t 0.3 / 0.5.
"""
import sys

import fig_eta_x as F
import fig_aposteriori as A


def main():
    x, y, e = F.plate_points('193M')
    xc, cl, mp = F.lines(x, y, e)
    ref = F.at(xc, cl, 20)
    O = [f'N7 centreline eta at x/D 20 (bins 19.5-20.0): 193M DNS b010 {ref:.4f}']
    for key, suf in (('base Pr_t 0.9', ''), ('Pr_t 0.5', '_prt05'), ('Pr_t 0.4', '_prt04'), ('Pr_t 0.3', '_prt03')):
        w = F.read_csv(A.STAR + suf + '/post_run1/wall_plate.csv')
        xr, yr, er = w['X'] / F.D, w['Y'] / F.D, F.eta_of(w['Temperature'])
        xcr, clr, _ = F.lines(xr, yr, er)
        v = F.at(xcr, clr, 20)
        O.append(f'  RANS 50M {key:14s} {v:.4f}   minus 193M {v - ref:+.4f}   = {100 * (v - ref) / ref:+.1f} % of the 193M value')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
