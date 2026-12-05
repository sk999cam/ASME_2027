"""Bar chart of how often each nomenclature symbol is used in the body of main.tex.

Counts were taken on main.tex at commit 3ddcdf0 (text after the nomenclature block,
comments removed). Output: nomenclature_counts.pdf next to this script.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, "/home/sk999/Documents/3DNS_FP")
from functions import set_mpl_params  # noqa: E402

OKABE_ITO = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]

KEPT = [
    (r"$D$", 110), (r"$Pr_t$", 48), (r"$BR$", 42), (r"$\eta$", 35), (r"$\bar\eta$", 28),
    (r"$J$", 23), (r"$z_x$", 18), (r"$c$", 14), (r"superscript 193", 13), (r"$\mu_{eff}$", 11),
    (r"$\alpha_y,\alpha_z$", 10), (r"$S^*$", 9), (r"$\theta$", 9), (r"$a$", 8),
    (r"$L_{eff}$", 7), (r"$DR$", 7), (r"$VR$", 6), (r"$\mu_t$", 6),
]
DROPPED = [
    (r"$\rho$", 24), (r"$u,v,w$", 12), (r"$T$", 11), (r"$\eta_K$", 11), (r"$k$", 10),
    (r"$h_0$", 8), (r"$U_\infty$", 8), (r"$s$", 7), (r"$Re_\theta$", 6), (r"$\omega$", 5),
    (r"$P$", 4), (r"$Tu$", 4), (r"$\omega_x$", 4), (r"$b$", 3), (r"$\gamma$", 2),
    (r"$\varepsilon$", 2), (r"$\mu$", 2), (r"$\nu$", 2), (r"$\Gamma$", 1), (r"$St$", 1),
]

set_mpl_params(1, grid_on=True)
plt.rcParams["axes.prop_cycle"] = cycler(color=OKABE_ITO)

fig, axes = plt.subplots(1, 2, figsize=(20.0, 13.0), sharex=True)
for ax, data, colour, label in (
    (axes[0], KEPT, OKABE_ITO[5], "(a) kept"),
    (axes[1], DROPPED, OKABE_ITO[6], "(b) dropped"),
):
    names = [d[0] for d in data][::-1]
    counts = [d[1] for d in data][::-1]
    ax.barh(names, counts, color=colour)
    ax.set_xlabel("Uses in the body")
    ax.text(0.97, 0.03, label, transform=ax.transAxes, ha="right", va="bottom")
    ax.set_xlim(0, 115)
fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nomenclature_counts.pdf")
fig.savefig(out)
print(out)
