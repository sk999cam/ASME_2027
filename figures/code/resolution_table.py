"""Resolution table: volume share with Delta/eta > 2, median and 95th percentile of Delta/eta per mesh and region,
and plate wall units. numpy only.

Usage: python3 resolution_table.py [OUT.txt]
       default OUT: /home/sk999/Documents/ASME_2027/figures/code/data/resolution_table.txt
Input: /mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_<tag>.npz (read only).
"""
import sys

import numpy as np

SRC = '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_%s.npz'
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/sk999/Documents/ASME_2027/figures/code/data/resolution_table.txt'
MESHES = [('RANS 5M', 'RANS5_p0dns'), ('20M LES', 'C20bW_b006'), ('50M 3DNS (= RANS 50M mesh)', 'C50b_b006'),
          ('100M 3DNS', 'C100b_b006'), ('193M 3DNS', 'c193b_b010')]
REGIONS = [('film_z4', 'film'), ('near_film_z4', 'near film'), ('far_film_z4', 'far film'), ('domain_x20', 'domain')]


def quantile(edges, h, q):
    """Quantile of the volume-weighted histogram, linear within the bin."""
    c = np.concatenate([[0.0], np.cumsum(h)]) / h.sum()
    return float(np.interp(q, c, edges))


head = """Resolution of the meshes against the Kolmogorov length of the reference (Delta/eta), x/D <= 20
(written by resolution_table.py; do not edit by hand)

Sources: /mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_<tag>.npz, one per mesh:
  193M c193b_b010, 100M C100b_b006, 50M 3DNS C50b_b006, 20M LES C20bW_b006 (stat3 batches b010 and b006),
  RANS 5M RANS5_p0dns (STAR case rans_5M_Lm25_BR15_FST_ZPG_p0dns, iteration 113853; code and notes in
  4dns_filmcooled/analysis/res_rans5/ and FINDINGS C31).
Definitions
  Delta = (cell volume)^(1/3), eta = Kolmogorov length of the 193M b010 (every mesh is divided by the same eta field,
  mapped through the mesh family; for the RANS 5M at the nearest 193M node). Histograms are volume weighted, 160 bins of
  0.05 from 0 to 8; median and 95th percentile are interpolated linearly within the bin (resolution about 0.05).
  share > 2: volume fraction with Delta/eta > 2 (exact, from the histogram edge at 2).
Regions (z/D >= 0, all y, z/D <= 4 for the film)
  film = near film + far film; near film x/D 2.36-10.25; far film x/D 10.25-20; domain = whole domain x/D <= 20.
Wall units: plate (z = 0), x/D 2.36-20, mean (max) of dx+, dy+, dz+; wall_dxp, wall_dyp, wall_dzp of the files.
  3DNS: node spacings of each mesh with its own u_tau/nu_w. RANS 5M: cell x extent, y extent and cell height (dz+) times u_tau/nu_w of the
  nearest 193M plate node, so the RANS entries are cell sizes and not node spacings, and the friction velocity is the
  reference's, not the RANS's.
RANS 5M: 0.019 % of the volume (cells whose hexahedron could not be rebuilt) is left out of the h_max histograms only;
  Delta/eta uses the STAR cell volume for every cell. The RANS 50M uses the mesh of the 50M 3DNS (Table 1; same
  vertices), so its Delta/eta distribution is the 50M row; no separate histogram was computed for it.
"""

rows = []
wall = []
for name, tag in MESHES:
    d = np.load(SRC % tag)
    e = d['edges_Delta_eta']
    i2 = int(np.searchsorted(e, 2.0))
    assert e[i2] == 2.0
    for key, rname in REGIONS:
        h = d[key + '_Delta_eta']
        rows.append((name, rname, h[i2:].sum() / h.sum(), quantile(e, h, 0.5), quantile(e, h, 0.95), key))
    wall.append((name, [(float(d['wall_d%sp_mean' % a]), float(d['wall_d%sp_max' % a])) for a in 'xyz'],
                 int(d['wall_dxp_n'])))

lines = [head, 'Table A: Delta/eta', '%-28s %-10s %12s %8s %8s' % ('mesh', 'region', 'share > 2', 'median', 'p95'), '-' * 70]
for r in rows:
    lines.append('%-28s %-10s %12.4f %8.2f %8.2f' % r[:5])
lines += ['', 'Table B: plate wall units, x/D 2.36-20, mean (max)',
          '%-28s %14s %14s %14s %9s' % ('mesh', 'dx+', 'dy+', 'dz+', 'n points'), '-' * 82]
for name, w, n in wall:
    lines.append('%-28s %14s %14s %14s %9d' % ((name,) + tuple('%.2f (%.2f)' % t for t in w) + (n,)))
with open(OUT, 'w') as f:
    f.write('\n'.join(lines) + '\n')
print('\n'.join(lines[len(head.splitlines()) + 1:]))
print('wrote', OUT)
