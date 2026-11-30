"""Feedback 30 Nov 2026, item N10 (Coolant Budget): lateral (|y| = 0.5 D, below z_x) and vertical (through z_x) coolant-flux ratios to the 193M DNS at the
standard stations and as ratios of the regional means.

Usage: python3 fb1130_n10_flux.py [out_txt]   (read only)
Sources as fig_coolant_budget.py: lateral: SL.NPZ (fig_swap_lateral) keys lat_zx_{193,rans}_{mean,turb}_ye0.5; LES: SWAP_LES keys lat_zx_les20_{mean,turb}_ye0.5 (+ lat_zx_les20_sgs_ye0.5 for
the turbulent part); vertical: FE.SURF keys 193_Jm_w, 193_Jt_w, rans_Jm_w, rans_Jt_w and SURF_LES les20_Jm_w, les20_Jt_w_tot. Series on x_D (steps of 0.25 D from 3).
Station value = value at the nearest x_D; regional = mean of the series over x/D in [lo, hi] (ratio of means).
"""
import sys

import numpy as np

import fig_coolant_budget as FC
import fig_flux_eta as FE
import fig_swap_lateral as SL

REG = ((4, 10), (10, 20), (4, 20))
ST = (5, 10, 20)


def main():
    d = np.load(SL.NPZ)
    dl = np.load(FC.SWAP_LES)
    sr, sl = np.load(FE.SURF), np.load(FC.SURF_LES)
    O = []
    P = O.append

    def rep(title, x, ser):
        P(title)
        P('   series                       x/D 5 | 10 | 20  | ratio of means 4-10 | 10-20 | 4-20')
        for nm, (num, den) in ser.items():
            st = [num[np.argmin(np.abs(x - q))] / den[np.argmin(np.abs(x - q))] for q in ST]
            rg = [num[(x >= a - 1e-9) & (x <= b + 1e-9)].mean() / den[(x >= a - 1e-9) & (x <= b + 1e-9)].mean() for a, b in REG]
            P(f'   {nm:28s} ' + ' '.join(f'{v:6.3f}' for v in st) + ' | ' + ' '.join(f'{v:6.3f}' for v in rg))
    x = d['x_D']
    t193, m193 = d['lat_zx_193_turb_ye0.5'], d['lat_zx_193_mean_ye0.5']
    tR, mR = d['lat_zx_rans_turb_ye0.5'], d['lat_zx_rans_mean_ye0.5']
    xl = dl['x_D']
    tL = dl['lat_zx_les20_turb_ye0.5'] + dl['lat_zx_les20_sgs_ye0.5']
    mL = dl['lat_zx_les20_mean_ye0.5']
    i193 = np.interp(xl, x, t193)
    j193 = np.interp(xl, x, m193)
    rep('N10 lateral flux at |y| = 0.5 D below z_x', x, {'RANS turbulent / 193M': (tR, t193), 'RANS mean-flow / 193M': (mR, m193)})
    rep('   LES (x grid of the LES file)', xl, {'LES turbulent / 193M': (tL, i193), 'LES mean-flow / 193M': (mL, j193)})
    k = np.where(tR / t193 >= 1.0)[0]
    P(f'   first x/D (steps of 0.25 D) where RANS turbulent lateral flux >= 193M: ' + (f'{x[k[0]]:.2f}' if len(k) else 'not before x/D 20')
      + f'; at x/D 4: {tR[np.argmin(np.abs(x - 4))] / t193[np.argmin(np.abs(x - 4))]:.3f}')
    xv = sr['x_D']
    rep('N10 vertical flux through z_x', xv, {'RANS turbulent / 193M': (sr['rans_Jt_w'], sr['193_Jt_w']), 'RANS mean-flow / 193M': (sr['rans_Jm_w'], sr['193_Jm_w'])})
    xs = sl['x_D']
    j3 = np.interp(xs, xv, sr['193_Jt_w'])
    m3 = np.interp(xs, xv, sr['193_Jm_w'])
    rep('   LES', xs, {'LES turbulent / 193M': (sl['les20_Jt_w_tot'], j3), 'LES mean-flow / 193M': (sl['les20_Jm_w'], m3)})
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
