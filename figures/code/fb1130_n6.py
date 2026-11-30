"""Feedback 30 Nov 2026, item N6: height of the CRVP cores and circulation of the CRVP and of the legs of the horseshoe
vortex ("wall vortex" in the scripts) at the standard stations.

Usage: python3 fb1130_n6.py [out_txt]

Same code as the paper's Figure 6a / table (fig_mean_features.run(), fig_coolant_budget.les_analysis()); only the stations
differ (x/D = 5, 10, 20, and the mean over x/D 6-20).
Core height: zc/D of fig_mean_features.quantities (volume analysis, omega_x smoothed with SIG, vorticity-weighted centroid
inside the 0.5 contour of the peak, |y|<1.5, z>=0.05 D; mean of the two sides), values on XS (steps of 0.25 D) at the
nearest station; mean over XS in [6, 20]. Also the core height of the fine planes (crvp 'z', sigma 0.15 D).
Circulation: fine planes (fig_coolant_budget.circulation / circulation_les), Gamma/(U_inf D), mean of the two sides,
contour 0.2 of the local peak; HV legs = 'wv' of the scripts (strongest opposite-sign maximum outboard of the CRVP).
"""
import sys
import warnings

import numpy as np

warnings.filterwarnings('ignore')
import fig_mean_features as MF  # noqa: E402
import fig_coolant_budget as FC  # noqa: E402

ST = (5, 10, 20)


def main():
    out = MF.run()
    lvol, lpl = FC.les_analysis()
    L = []
    P = L.append
    XS = MF.XS
    ik = lambda q: int(np.argmin(np.abs(XS - q)))      # noqa: E731
    zr, zd = out['rans']['q']['zc/D'], out['dns']['q']['zc/D']
    P('CRVP core height zc/D (volume analysis, centroid inside 0.5 of the peak), RANS 50M | 193M DNS | diff (RANS - 193M) | RANS/193M')
    for q in ST:
        k = ik(q)
        P(f'  x/D {q:2d}: {zr[k]:.4f} | {zd[k]:.4f} | {zr[k] - zd[k]:+.4f} D | {zr[k] / zd[k]:.3f}  (diff as % of 193M core height: {100 * (zr[k] - zd[k]) / zd[k]:+.1f} %)')
    m = (XS >= 6 - 1e-9) & (XS <= 20 + 1e-9)
    mr, md = np.nanmean(zr[m]), np.nanmean(zd[m])
    P(f'  mean over x/D 6-20 ({m.sum()} stations of 0.25 D): RANS {mr:.4f}, 193M {md:.4f}, diff {mr - md:+.4f} D = {100 * (mr - md) / md:+.1f} % of the 193M core height;'
      f' mean of the pointwise differences {np.nanmean(zr[m] - zd[m]):+.4f} D; mean of the pointwise ratios {np.nanmean(zr[m] / zd[m]):.3f}')
    P(f'  range of the pointwise difference over x/D 6-20: {np.nanmin(zr[m] - zd[m]):+.3f} to {np.nanmax(zr[m] - zd[m]):+.3f} D')
    P('  20M LES (volume analysis, same definition, les20_mean_grid.npz):')
    zl = lvol['q']['zc/D']
    for q in ST:
        k = ik(q)
        P(f'    x/D {q:2d}: {zl[k]:.4f} ({zl[k] - zd[k]:+.4f} D from the 193M, {100 * (zl[k] - zd[k]) / zd[k]:+.1f} %)')
    P(f'    mean over x/D 6-20: {np.nanmean(zl[m]):.4f}, diff {np.nanmean(zl[m]) - md:+.4f} D ({100 * (np.nanmean(zl[m]) - md) / md:+.1f} %)')
    P('CRVP core height from the fine planes (zc, mean of two sides), RANS | 193M | LES at x/D 5, 10, 20:')
    W = out['wvp']
    for q in ST:
        f = lambda nm: np.mean([(lpl[q] if nm == 'les' else W[nm][q])[s]['crvp']['z'] for s in 'LR'])      # noqa: E731
        P(f'  x/D {q:2d}: {f("rans"):.4f} | {f("dns"):.4f} | {f("les"):.4f}   (RANS - 193M {f("rans") - f("dns"):+.4f} D = {100 * (f("rans") - f("dns")) / f("dns"):+.1f} %)')
    P('Circulation Gamma/(U_inf D), fine planes, mean of the two sides: CRVP and HV legs; RANS 50M | 20M LES | 193M DNS | RANS/193M | LES/193M')
    for kind, nm_ in (('crvp', 'CRVP'), ('wv', 'HV legs')):
        for q in ST:
            def v(nm):
                w = lpl[q] if nm == 'les' else W[nm][q]
                vals = [w[s]['crvp']['g'] if kind == 'crvp' else w[s]['g'] for s in 'LR']
                return float(np.nanmean(vals)) if np.isfinite(vals).any() else np.nan
            r, l, d = v('rans'), v('les'), v('dns')
            fm = lambda a: f'{a:.4f}' if np.isfinite(a) else 'not detected'      # noqa: E731
            rt = lambda a, b: f'{a / b:.3f}' if np.isfinite(a) and np.isfinite(b) and b else '-'      # noqa: E731
            P(f'  {nm_:8s} x/D {q:2d}: {fm(r)} | {fm(l)} | {fm(d)} | {rt(r, d)} | {rt(l, d)}')
    qr, qd, ql = out['rans']['q'], out['dns']['q'], lvol['q']
    P('Smoothed-volume circulation (omega_x Gaussian-smoothed, contour 0.2): RANS | 193M | LES at x/D 5, 10, 20 (the "1.14-1.22" definition of the text)')
    for q in ST:
        k = ik(q)
        P(f'  x/D {q:2d}: {qr["Gamma CRVP 0.2"][k]:.4f} | {qd["Gamma CRVP 0.2"][k]:.4f} | {ql["Gamma CRVP 0.2"][k]:.4f}   RANS/193M {qr["Gamma CRVP 0.2"][k] / qd["Gamma CRVP 0.2"][k]:.3f}   LES/193M {ql["Gamma CRVP 0.2"][k] / qd["Gamma CRVP 0.2"][k]:.3f}')
    P('RANS/193M, upwash at the core height (W/U centre at zc) and inward velocity at z/D = 0.1 (V/U inward): x/D 5 | 10 | 20, and range over x/D 4-20 (XS steps 0.25)')
    m4 = (XS >= 4 - 1e-9) & (XS <= 20 + 1e-9)
    for key in ('W/U centre at zc', 'V/U inward z=0.1'):
        rr = qr[key] / qd[key]
        P(f'  {key:20s}: ' + ' | '.join(f'{rr[ik(q)]:.3f}' for q in ST) + f'   range 4-20: {np.nanmin(rr[m4]):.3f}-{np.nanmax(rr[m4]):.3f}')
    P('Extra stations of the text (x/D = 4): CRVP RANS | LES | 193M = ' + ' | '.join(
        f'{np.mean([(lpl[4] if n == "les" else W[n][4])[s]["crvp"]["g"] for s in "LR"]):.4f}' for n in ('rans', 'les', 'dns')))
    txt = '\n'.join(L)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
