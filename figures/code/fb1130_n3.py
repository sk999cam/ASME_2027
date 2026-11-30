"""Feedback 30 Nov 2026, item N3: volume share with Delta_mesh/eta_K,193 > 2 and median Delta/eta of each mesh, whole domain (x/D <= 20, z/D >= 0)
and film (x/D 2.36-20, z/D <= 4), exactly as resolution_table.py / fig_resolution.py (same histograms, same quantile()).

Usage: python3 fb1130_n3.py [out_txt]    (read only)
Source: /mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_<tag>.npz, keys domain_x20_Delta_eta and film_z4_Delta_eta
(volume-weighted histograms of 160 bins of 0.05 from 0 to 8; median by linear interpolation within the bin, resolution about 0.05).
The domain of 'domain_x20' is z/D >= 0 (combined_pass.resolution: z >= -1e-9), i.e. it does not include the hole interior or the plenum (z/D < 0).
"""
import sys

import numpy as np

SRC = '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_%s.npz'
MESHES = [('193M DNS', 'c193b_b010'), ('100M DNS', 'C100b_b006'), ('50M ILES (= RANS 50M mesh)', 'C50b_b006'), ('20M LES', 'C20bW_b006'), ('RANS 5M', 'RANS5_p0dns')]


def quantile(edges, h, q):
    c = np.concatenate([[0.0], np.cumsum(h)]) / h.sum()
    return float(np.interp(q, c, edges))


def main():
    O = ['N3 Delta_mesh/eta_K,193: share of volume > 2 | median   (i) whole domain x/D <= 20 (z/D >= 0) | (ii) film x/D 2.36-20, z/D <= 4']
    for nm, tag in MESHES:
        d = np.load(SRC % tag)
        e = d['edges_Delta_eta']
        i2 = int(np.searchsorted(e, 2.0))
        row = []
        for key in ('domain_x20', 'film_z4'):
            h = d[key + '_Delta_eta']
            row.append(f'{100 * h[i2:].sum() / h.sum():6.2f} % | {quantile(e, h, 0.5):.2f}')
        O.append(f'  {nm:28s} ' + '   ||   '.join(row))
    txt = '\n'.join(O)
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
