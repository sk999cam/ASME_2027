"""Generalisation across blowing ratio: corrected RANS 5M against experiment at BR 0.5-3.0 (paper Section 4.3).

Usage: python3 fig_generalisability.py   (writes figures/fig_generalisability.pdf and planning/review/9B_fig_generalisability_fb1130.png)

Panels: (a) span-averaged eta-bar over x/D 4-20 (column eb4-20; the 4-20 error of the table is the offset of each curve from the experiment), (b) centreline eta at x/D 20, (c) mid-pitch eta at x/D 20, each against BR.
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

DATA_FILE = '/home/sk999/Documents/ASME_2027/figures/code/data/generalisability_table.txt'   # real data (build_generalisability_table.py)
INTERIM_FILE = '/home/sk999/Documents/ASME_2027/figures/code/data/generalisability_interim.txt'   # invented placeholder
INTERIM = False     # True: read INTERIM_FILE and draw a grey diagonal "INTERIM" behind each panel; False: real table, no mark
SECONDARY = False   # True: draw the secondary (low-FST) experiment as grey open squares
OUT = '/home/sk999/Documents/ASME_2027/figures/fig_generalisability.pdf'
PREVIEW = '/home/sk999/Documents/ASME_2027/planning/review/9B_fig_generalisability_fb1130.png'
OKABE_ITO = ['#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']

# (key in the table, colour, line style, label); colours and styles as in fig_aposteriori.py
SERIES = [
    ('base', '#0072B2', '-', r'RANS 5M, SST, $\Pr_t$ 0.9 (base)'),
    ('pr04', '#56B4E9', '--', r'$\Pr_t$ 0.4 near the hole'),
    ('qcr04', '#CC79A7', ':', r'QCR, $\Pr_t$ 0.4'),
]
# extra series, drawn only with --hf (preview of the figure with the two further heat-flux models)
SERIES_HF = [
    ('hf1', '#D55E00', '-.', 's', 'HF.1'),
    ('ggdh', '#009E73', (0, (3, 1, 1, 1, 1, 1)), '^', 'GGDH'),
]
YLABELS = {'a': r'$\bar{\eta}$ ($x/D$ 4--20)', 'b': r'$\eta$ (centreline)', 'c': r'$\eta$ (mid-pitch)'}


def lum(c):
    """Relative luminance of a hex colour; lighter colours are drawn on top of darker ones."""
    r, g, b = (int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def read_table(path):
    """Return {panel: {key: (BR array, value array, provisional flag array)}}.
    Real table: one row per run (BR_nom key BR_act set id eta_bar cl20 mp20 flag), BR_act is plotted.
    Interim file: 'panel' blocks, one value per nominal BR."""
    out = {p: {} for p in 'abc'}
    if INTERIM:
        cur = None
        for line in open(path):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if parts[0] == 'panel':
                cur = parts[1]
            elif parts[0] == 'BR':
                br = np.array([float(v) for v in parts[1:]])
            else:
                v = np.array([float(x) for x in parts[1:]])
                out[cur][parts[0]] = (br, v, np.zeros(len(v), bool))
        return out
    rows = {}
    cols = None
    for line in open(path):
        if not line.strip() or line.startswith('#'):
            continue
        t = line.split()
        if t[0] == 'BR_nom':
            cols = [t.index(c) for c in ('eb4-20', 'cl20', 'mp20')]      # panel (a): span-averaged eta over x/D 4-20; (b), (c): x/D 20
            continue
        key = t[1]
        for p, col in zip('abc', cols):
            rows.setdefault((p, key), []).append((float(t[2]), float(t[col]), t[-1] == 'PROVISIONAL'))
    for (p, key), v in rows.items():
        v.sort()
        out[p][key] = tuple(np.array(c) for c in zip(*v))
    return out


def main(hf=False, out=None):
    """hf: also draw HF.1 and GGDH; out: output .pdf path (a .png of the same name is written beside it).
    Default (hf False, out None): the paper figure OUT and PREVIEW, as before."""
    set_mpl_params(10 / 22, grid_on=True)
    plt.rcParams['axes.prop_cycle'] = cycler(color=OKABE_ITO)
    tab = read_table(INTERIM_FILE if INTERIM else DATA_FILE)
    exp1, exp2 = ('exp', None) if INTERIM else ('exp1', 'exp2')
    fig, axs = plt.subplots(1, 3, figsize=(7.5, 2.4))
    for ax, p in zip(axs, 'abc'):
        d = tab[p]
        top = 0.0
        # lighter colours on top of darker ones: zorder by relative luminance of the colour (experiment, black, drawn above all model lines and markers)
        ser = [(k, c_, l_, 'o', b_) for k, c_, l_, b_ in SERIES] + [(k, c_, l_, m_, b_) for k, c_, l_, m_, b_ in (SERIES_HF if hf else [])]
        zo = {s[0]: 3 + 2 * i for i, s in enumerate(sorted(ser, key=lambda s: lum(s[1])))}
        for key, col, ls, mk, lab in ser:
            br, v, prov = d[key]
            ax.plot(br, v, color=col, ls=ls, marker=mk, ms=3.5, label=lab, zorder=zo[key])
            if prov.any():      # provisional runs: open markers of the same colour, line kept
                ax.plot(br[prov], v[prov], color=col, ls='none', marker=mk, ms=3.5, mfc='white', zorder=zo[key] + 1)
            top = max(top, v.max())
        br, v, _ = d[exp1]
        ax.plot(br, v, marker='o', ls='none', color='k', mfc='none', ms=3.5, label='experiment', zorder=max(zo.values()) + 5)
        top = max(top, v.max())
        if SECONDARY and exp2 in d:
            br, v, _ = d[exp2]
            ax.plot(br, v, marker='s', ls='none', color='0.55', mfc='none', ms=3.5, label='experiment, low FST', zorder=max(zo.values()) + 5)
        ax.set_xlim(0.4, 3.1)
        ax.set_ylim(0, 1.08 * top)
        ax.set_xlabel(r'$\mathit{BR}$')
        ax.set_ylabel(YLABELS[p])
        ax.text(0.0, 1.02, f'({p})', transform=ax.transAxes, va='bottom', ha='left')
        if INTERIM:
            ax.text(0.5, 0.5, 'INTERIM', transform=ax.transAxes, rotation=35, ha='center', va='center',
                    fontsize=26, color='0.5', alpha=0.25, zorder=0)
    h, l = axs[0].get_legend_handles_labels()
    o = sorted(range(len(l)), key=lambda i: (l[i] != 'experiment', i))
    h, l = [h[i] for i in o], [l[i] for i in o]
    fig.tight_layout(pad=0.3, rect=(0, 0.22 if hf else 0.14, 1, 1))     # six entries: two legend rows
    fig.legend(h, l, loc='lower center', ncol=4, frameon=False, handlelength=2.0, columnspacing=0.8, labelspacing=0.25,
               fontsize=plt.rcParams['font.size'] - 1, bbox_to_anchor=(0.5, 0.0))
    pdf = OUT if out is None else out
    os.makedirs(os.path.dirname(pdf), exist_ok=True)
    fig.savefig(pdf)       # no preview .png: the paper figure is the PDF only
    print('saved', pdf, fig.get_size_inches())


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--hf', action='store_true', help='also draw HF.1 and GGDH (needs the table rows hf1 and ggdh)')
    ap.add_argument('--out', default=None, help='output .pdf path (png beside it); default: the paper figure paths')
    a = ap.parse_args()
    main(hf=a.hf, out=a.out)
