"""Feedback 30 Nov 2026, item N5: difference of the plate maps of eta from the 193M DNS map, and the film width at the standard stations.

Usage: python3 fb1130_n5.py [out_txt]

(A) Maps: the three maps of Figure 3 (fig_eta_wall.py): RANS 50M faces, 20M LES b006 vertices, 193M DNS b010 vertices, periodic edges
    folded (grid_eta()), linear interpolation (Delaunay) onto the common uniform grid of 0.05 D (x/D -2..20, y/D -3..3), pixels farther
    than 0.25 D from a data point left out. Statistic: mean over the pixels x/D 4-20 (also 4-10, 10-20), -3 <= y/D < 3 (all spanwise
    points), valid in all three maps, of |eta_X - eta_193|; as a percentage of the mean eta of the 193M map over the same pixels.
(B) Film width: 'half width' of fig_mean_features.cross_to(): on each cross-plane x/D = const, the coolant temperature function theta
    (clipped at 0) is summed over z; the half width is the |y| at which this lateral profile falls to 0.5 of its value at y = 0,
    mean of the two sides. RANS 50M and 193M: fig_mean_features.run(); 20M LES: fig_coolant_budget.les_analysis() (same function on
    les20_mean_grid.npz). Ratio to the 193M. Also the coolant centroid height 'z centroid' of the same function.
"""
import sys
import warnings

import numpy as np

warnings.filterwarnings('ignore')
import fig_eta_x as F  # noqa: E402
import fig_eta_wall as W  # noqa: E402
import fig_mean_features as MF  # noqa: E402
import fig_coolant_budget as FC  # noqa: E402


def main():
    O = []
    P = O.append
    srcs = {'RANS 50M': F.rans_points('RANS 50M'), '20M LES': F.plate_points('20M LES'), '193M DNS': W.plate_points_b010()}
    Z = {k: W.grid_eta(*v) for k, v in srcs.items()}
    X, Y = np.meshgrid(W.XG, W.YG)
    valid = ~(np.ma.getmaskarray(Z['RANS 50M']) | np.ma.getmaskarray(Z['20M LES']) | np.ma.getmaskarray(Z['193M DNS']))
    A = {k: np.ma.getdata(v) for k, v in Z.items()}
    P('N5a plate maps on the common 0.05 D grid; pixels valid in all three maps; -3 <= y/D < 3')
    for lo, hi in ((4, 20), (4, 10), (10, 20)):
        m = valid & (X >= lo - 1e-9) & (X <= hi + 1e-9) & (Y < 3 - 1e-9)
        ref = A['193M DNS'][m].mean()
        P(f'  x/D {lo}-{hi} ({m.sum()} pixels): plate-mean eta of the 193M map {ref:.4f}')
        for k in ('20M LES', 'RANS 50M'):
            d = A[k][m] - A['193M DNS'][m]
            P(f'    {k:9s} mean |diff| {np.abs(d).mean():.4f} = {100 * np.abs(d).mean() / ref:.1f} % of the 193M plate mean; signed mean {d.mean():+.4f}; plate mean of the map {A[k][m].mean():.4f}; rms diff {np.sqrt((d ** 2).mean()):.4f}')
    out = MF.run()
    lvol, lpl = FC.les_analysis()
    XS = MF.XS
    ik = lambda q: int(np.argmin(np.abs(XS - q)))      # noqa: E731
    P('N5b film width (half width of the lateral profile of the coolant function theta, summed over z; cross-plane volume analysis), in D')
    P('   x/D    RANS 50M   20M LES   193M DNS | RANS/193M  LES/193M')
    for q in (5, 10, 20):
        k = ik(q)
        r, l, d = (out['rans']['q']['half width'][k], lvol['q']['half width'][k], out['dns']['q']['half width'][k])
        P(f'   {q:3d}    {r:8.4f}  {l:8.4f}  {d:8.4f} | {r / d:9.3f}  {l / d:9.3f}')
    P('   coolant centroid height (z centroid), D:')
    for q in (5, 10, 20):
        k = ik(q)
        r, l, d = (out['rans']['q']['z centroid'][k], lvol['q']['z centroid'][k], out['dns']['q']['z centroid'][k])
        P(f'   {q:3d}    {r:8.4f}  {l:8.4f}  {d:8.4f} | {r / d:9.3f}  {l / d:9.3f}')
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
