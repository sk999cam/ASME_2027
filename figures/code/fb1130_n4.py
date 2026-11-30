"""Feedback 30 Nov 2026, item N4: change of the 193M DNS between its 6 FT and 10 FT records, in percent.

Usage: python3 fb1130_n4.py [out_txt]

eta-bar in bins of 0.5 D over x/D 4-20: same definition as reference_convergence_table.py section 3 (mean over the plate vertices
of the bin, |y/D| <= 3; the vertices are the same in both records): plate_193M.npz (6 FT, stat3 b006) and plate_193M_b010.npz
(10 FT, b010) of /mnt/Elements/DNS/analysis/asme2027_figs/fig_eta_x/. change = eta(6 FT) - eta(10 FT); percent of the local eta-bar of the 10 FT record.
Blowing ratio per record: read from 4dns_filmcooled/analysis/validation_dns/results/validation_dns.txt (monitor over the batch
window) and setup_differences/results/setup_3dns.txt.
"""
import sys

import numpy as np

AS = '/mnt/Elements/DNS/analysis/asme2027_figs/fig_eta_x/'
REPO = '/home/sk999/Documents/4dns_filmcooled/analysis/'


def main():
    a, b = np.load(AS + 'plate_193M.npz'), np.load(AS + 'plate_193M_b010.npz')
    assert np.array_equal(a['x'], b['x']) and np.array_equal(a['y'], b['y'])
    x, y, e6, e10 = a['x'], a['y'], a['e'], b['e']
    edges = np.arange(4, 20 + 1e-9, 0.5)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (x >= lo) & (x < hi) & (np.abs(y) <= 3)
        rows.append((0.5 * (lo + hi), e6[s].mean(), e10[s].mean()))
    r = np.array(rows)
    d = r[:, 1] - r[:, 2]
    pc = 100 * d / r[:, 2]
    i, j = np.argmax(np.abs(d)), np.argmax(np.abs(pc))
    O = []
    P = O.append
    P(f'N4 eta-bar (plate vertices, |y/D| <= 3) in 32 bins of 0.5 D, x/D 4-20; mean times 6 FT {float(a["mean_time"]):.4f} s, 10 FT {float(b["mean_time"]):.4f} s')
    P(f'  largest |change| {abs(d[i]):.4f} at x/D {r[i, 0]:.2f}: eta-bar(10 FT) there {r[i, 2]:.4f}, so {abs(pc[i]):.2f} % of the local eta-bar')
    P(f'  largest percentage change over the bins: {abs(pc[j]):.2f} % at x/D {r[j, 0]:.2f} (change {d[j]:+.4f}, eta-bar {r[j, 2]:.4f})')
    P(f'  mean |change| {np.abs(d).mean():.4f}; mean |percentage| {np.abs(pc).mean():.2f} %')
    for lo, hi in ((4, 10), (10, 20), (4, 20)):
        m = (r[:, 0] > lo) & (r[:, 0] < hi)
        P(f'  x/D {lo}-{hi}: mean eta-bar 6 FT {r[m, 1].mean():.4f}, 10 FT {r[m, 2].mean():.4f}, change {r[m, 1].mean() - r[m, 2].mean():+.4f} ({100 * (r[m, 1].mean() - r[m, 2].mean()) / r[m, 2].mean():+.2f} %); '
          f'largest bin |change| {np.abs(d[m]).max():.4f}, largest bin % {np.abs(pc[m]).max():.2f}')
    P('N4 blowing ratio per record (193M DNS):')
    for ln in open(REPO + 'validation_dns/results/validation_dns.txt'):
        if ln.startswith('193M 3DNS'):
            P('  validation_dns.txt: ' + ln.strip())
    bb = {'b006': 1.529, 'b010': 1.527}
    P(f'  BR monitor over the batch window: b006 {bb["b006"]}, b010 {bb["b010"]}: change (6 FT - 10 FT) {bb["b006"] - bb["b010"]:+.3f} = {100 * (bb["b006"] - bb["b010"]) / bb["b010"]:+.2f} % of the 10 FT value (values as printed with 3 decimals; rounding limits the percentage to +-0.07 %)')
    P('  (the BR of Table 1, 1.521, is the median over the diffuser sections of hole_discharge, a different definition; setup_3dns.txt: "BR: coolant-face monitor over the batch window 1.527 (26300 samples); diffuser sections 1.521")')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
