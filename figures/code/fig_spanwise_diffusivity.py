"""Candidate figure: lateral over wall-normal diffusivity ratios of the film flanks against x/D 4-20 (PREVIEW).

(a) alpha_y/alpha_z, (b) nu_y/nu_z. Class: film flanks |y|/D >= 1.5 and z/D >= 0.3 (the flanks of the cross-plane analysis),
least-squares form (ratio of volume sums, no threshold), 2 D bins of x/D from the stored delete-one fields
(spanwise_diffusivity_table.py; sums cached in data/spanwise_cache_*.npz). 193M 3DNS b010 with a +-1 jackknife SE band
(10 batches); 20M LES and 50M 3DNS b006 as lines (6 batches, no band); RANS 50M: point-wise ratio 1 (isotropic eddy
diffusivity, constant Pr_t 0.9).
Output: figures/fig_spanwise_diffusivity.pdf (paper figure) and planning/review/68_fig_spanwise_diffusivity.png (preview).
Bands: +-1 jackknife SE for the 193M (10 batches) and the 20M LES (6 batches); the 50M 3DNS (6 batches) is a line.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functions import set_mpl_params
import spanwise_diffusivity_table as sd

OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
OUT = '/home/sk999/Documents/ASME_2027/planning/review/68_fig_spanwise_diffusivity'   # PNG preview copy
PAPER = '/home/sk999/Documents/ASME_2027/figures/fig_spanwise_diffusivity.pdf'
CLASS = 'flank |y|>=1.5'
STYLE = {'193M': dict(color='#000000', ls='-', marker='o'),            # colours and styles as fig_eta_x.py (50M: #D55E00 dotted)
         '20M LES': dict(color='#E69F00', ls='-.', marker='s'),
         '50M 3DNS': dict(color='#D55E00', ls=':', marker='^')}
LABEL = {'193M': '193M 3DNS', '20M LES': '20M LES', '50M 3DNS': '50M 3DNS'}

set_mpl_params(10 / 22, grid_on=False)
plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)

A = {r: sd.build(r) for r in sd.RUNGS}
xc = np.array([0.5 * (a + b) for a, b in sd.BINS])
fig, axs = plt.subplots(1, 2, figsize=(7.5, 3.6))
for ax, kind, ylab in zip(axs, 'hm', (r'$\alpha_y/\alpha_z$', r'$\nu_y/\nu_z$')):
    hand = {}
    for r in ('193M', '50M 3DNS', '20M LES'):
        v = np.array([sd.est(sd.win(A[r], CLASS, a, b), kind, 'LSQ') for a, b in sd.BINS])
        if r != '50M 3DNS':
            ax.fill_between(xc, v[:, 0] - v[:, 1], v[:, 0] + v[:, 1], color=STYLE[r]['color'],
                            alpha=0.2 if r == '193M' else 0.15, lw=0)
        hand[r], = ax.plot(xc, v[:, 0], label=LABEL[r], **STYLE[r])
        print(kind, r, 'SE range %.2f-%.2f' % (v[:, 1].min(), v[:, 1].max()))
    hand['RANS'] = ax.axhline(1.0, color='#0072B2', ls='-', label='RANS 50M')
    ax.set_xlabel(r'$x/D$')
    ax.set_ylabel(ylab)
    ax.set_xlim(4, 20)
    ax.set_xticks([4, 8, 12, 16, 20])
    ax.set_ylim(0, 4.6 if kind == 'h' else 1.6)
    ax.set_box_aspect(1)
    ax.text(0.04, 0.93, '(a)' if kind == 'h' else '(b)', transform=ax.transAxes, va='center')
axs[1].legend(handles=[hand[k] for k in ('193M', '50M 3DNS', '20M LES', 'RANS')], loc='upper right')
fig.tight_layout(pad=0.3)
fig.savefig(PAPER)
fig.savefig(OUT + '.png', dpi=200)
print('saved', PAPER, OUT)
