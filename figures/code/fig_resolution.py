"""Volume fraction above a given Delta/eta for the five meshes, x/D <= 20 (paper Fig. 2).

Usage: python3 fig_resolution.py [OUT.pdf]
       default OUT: /home/sk999/Documents/ASME_2027/figures/fig_resolution.pdf
       copy of this script: ASME_2027/figures/code/fig_resolution.py
Input: /mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_<tag>.npz (read only), histograms of
Delta = (cell volume)^(1/3) over eta of the 193M b010 (one eta field for all meshes; RANS 5M: eta at the nearest 193M node).
Panels: (a) whole domain, x/D <= 20 (key domain_x20); (b) film, x/D 2.36-20, z/D <= 4 (key film_z4, near + far film).
The RANS 50M has the mesh of the 50M 3DNS (Table 1), so its curve is the 50M curve.
Numbers: resolution_table.py -> data/resolution_table.txt.
Style: set_mpl_params, Okabe-Ito colours and line styles as in fig_eta_x.py, no titles (CLAUDE.md figure rules).
"""
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
from functions import set_mpl_params

OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/sk999/Documents/ASME_2027/figures/fig_resolution.pdf'
SRC = '/mnt/Elements/DNS/analysis/asme2027_figs/directional_c193b/length_hist_x20_%s.npz'

# label, file tag, colour, line style (colours and styles of fig_eta_x.py STYLE)
RUNS = [('RANS 5M', 'RANS5_p0dns', '#CC79A7', '--'),
        ('20M LES', 'C20bW_b006', '#E69F00', '-.'),
        ('50M ILES, RANS 50M', 'C50b_b006', '#D55E00', ':'),
        ('100M DNS', 'C100b_b006', '#009E73', '--'),
        ('193M DNS', 'c193b_b010', '#000000', '-')]
REGIONS = [('domain_x20', 'above the plate\n' + r'$x/D\leq20$'), ('film_z4', 'film\n' + r'$x/D$ 2.36–20')]

# Drawn at the printed size for one column (3.56 in; include width=\columnwidth, scale 1); body text 10 pt.
set_mpl_params(10 / 22, grid_on=True)
plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)

fig, axs = plt.subplots(1, 2, figsize=(3.56, 2.1), sharex=True, sharey=True)
for n, (ax, (reg, name)) in enumerate(zip(axs, REGIONS)):
    for lab, tag, c, ls in RUNS:
        d = np.load(SRC % tag)
        h, e = d[reg + '_Delta_eta'], d['edges_Delta_eta']
        above = 1 - np.concatenate([[0], np.cumsum(h)]) / h.sum()   # volume fraction above the edge
        ax.plot(e, above, color=c, ls=ls, label=lab)
    ax.axvline(2, ymax=1.05 / 1.5, color='0.5', lw=0.8, ls='--')      # stops below the panel label
    ax.text(0.04, 0.97, f'({"ab"[n]}) {name}', transform=ax.transAxes, ha='left', va='top', linespacing=1.1)
    ax.set_xlim(0, 4)
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_ylim(0, 1.5)   # head room for the two-line panel label
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
axs[0].set_ylabel(r'volume fraction above $\Delta/\eta$', y=1.0 / 3)   # centred on the 0-1 range of the ticks
fig.supxlabel(r'$\Delta_{mesh}/\eta_{K,193M}$', fontsize=plt.rcParams['font.size'])
fig.tight_layout(pad=0.3, w_pad=0.4, rect=(0, 0, 1, 0.84))
hs, ls_ = axs[0].get_legend_handles_labels()
order = [4, 1, 3, 0, 2]   # columns filled top to bottom: reads across 193M, 100M, 50M / 20M LES, RANS 5M
fig.legend([hs[i] for i in order], [ls_[i] for i in order], loc='upper center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0),
           fontsize=plt.rcParams['font.size'] - 1, handlelength=1.6, columnspacing=0.9)
fig.savefig(OUT)
print('wrote', OUT)
