"""Generalisation across blowing ratio: corrected RANS 5M against experiment at BR 0.5-3.0 (paper Section 4.3).

Usage: python3 fig_generalisability.py   (writes figures/fig_generalisability.pdf and planning/review/81_fig_generalisability_interim.png)

Panels: (a) area-mean eta-bar over x/D 4-20, (b) centreline eta at x/D 20, (c) mid-pitch eta at x/D 20, each against BR.
Data: DATA_FILE, a plain text table (format in the header of the file). The shipped file holds INTERIM PLACEHOLDER VALUES.
To use real results: point DATA_FILE at a table of the same format and set INTERIM = False.
Styles follow fig_aposteriori.py (base blue solid, Pr_t 0.4 light blue dashed, QCR + Pr_t 0.4 pink dotted, experiment open circles).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, '/home/sk999/Documents/3DNS_FP')
from functions import set_mpl_params  # noqa: E402

DATA_FILE = '/home/sk999/Documents/ASME_2027/figures/code/data/generalisability_interim.txt'
INTERIM = True      # True: grey diagonal "INTERIM" behind the data of each panel; False: no mark
OUT = '/home/sk999/Documents/ASME_2027/figures/fig_generalisability.pdf'
PREVIEW = '/home/sk999/Documents/ASME_2027/planning/review/81_fig_generalisability_interim.png'
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']

# (key in the table, colour, line style, label); colours and styles as in fig_aposteriori.py
SERIES = [
    ('base', '#0072B2', '-', r'RANS 5M, SST, $\Pr_t$ 0.9 (base)'),
    ('pr04', '#56B4E9', '--', r'$\Pr_t$ 0.4 near the hole'),
    ('qcr04', '#CC79A7', ':', r'QCR, $\Pr_t$ 0.4'),
]
YLABELS = {'a': r'$\bar{\eta}$', 'b': r'$\eta$ (centreline)', 'c': r'$\eta$ (mid-pitch)'}


def read_table(path):
    """Return {panel: {'BR': array, key: array}} from the text table."""
    out, cur = {}, None
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split()
        if parts[0] == 'panel':
            cur = out.setdefault(parts[1], {})
        else:
            cur[parts[0]] = np.array([float(v) for v in parts[1:]])
    return out


def main():
    set_mpl_params(10 / 22, grid_on=True)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    tab = read_table(DATA_FILE)
    fig, axs = plt.subplots(1, 3, figsize=(7.5, 2.4))
    for ax, p in zip(axs, 'abc'):
        d = tab[p]
        for key, col, ls, lab in SERIES:
            ax.plot(d['BR'], d[key], color=col, ls=ls, marker='o', ms=3.5, label=lab)
        ax.plot(d['BR'], d['exp'], marker='o', ls='none', color='k', mfc='none', ms=3.5, label='experiment', zorder=3)
        ax.set_xlim(0.4, 3.1)
        ax.set_ylim(bottom=0)
        ax.set_xlabel(r'$\mathit{BR}$')
        ax.set_ylabel(YLABELS[p])
        ax.text(0.0, 1.02, f'({p})', transform=ax.transAxes, va='bottom', ha='left')
        if INTERIM:
            ax.text(0.5, 0.5, 'INTERIM', transform=ax.transAxes, rotation=35, ha='center', va='center',
                    fontsize=26, color='0.5', alpha=0.25, zorder=0)
    h, l = axs[0].get_legend_handles_labels()
    o = sorted(range(len(l)), key=lambda i: (l[i] != 'experiment', i))
    h, l = [h[i] for i in o], [l[i] for i in o]
    fig.tight_layout(pad=0.3, rect=(0, 0.14, 1, 1))
    fig.legend(h, l, loc='lower center', ncol=4, frameon=False, handlelength=2.0, columnspacing=0.8, labelspacing=0.25,
               fontsize=plt.rcParams['font.size'] - 1, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(OUT)
    if INTERIM:
        os.makedirs(os.path.dirname(PREVIEW), exist_ok=True)
        fig.savefig(PREVIEW, dpi=150)


if __name__ == '__main__':
    main()
