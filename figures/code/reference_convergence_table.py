#!/usr/bin/env python3
"""Change of the 193M reference between its 6 FT and 10 FT stored records (stat3 batch b006 and b010 of C193b).

Usage: python3 reference_convergence_table.py
Output: /home/sk999/Documents/ASME_2027/figures/code/data/reference_convergence_6_10ft.txt  (only file written)
Needs: numpy only. No time-averaging of raw snapshots: stored averages, planes and tables are read (read-only).

Stored 6 FT / 10 FT pairs of the 193M used here
  1. 4dns_filmcooled/analysis/record_length_c193b/results/rl.txt  (RC-25): regional <ln mu_eff>, <ln kappa_eff>,
     <ln Pr_t,eff> of stat3 batch 6 against batch 10, point-wise regions (hole metering, diffuser, exit, jet x/D 0-3,
     film 3-10, film 10-25, approach layer); shift = <ln X>_6 - <ln X>_10 with jackknife standard errors. Only the
     'total' rows are read.
  2. 4dns_filmcooled/analysis/eps_prt_c193b/results/prt_classic.txt: classic Pr_t,R per region, batches 6 and 10.
  3. asme2027_figs/fig_eta_x/plate_193M.npz (6 FT, mean_time 0.0216 s) and plate_193M_b010.npz (10 FT, 0.0359 s):
     plate eta at the same vertices; regional means over x/D 4-10 (near film) and 10-20 (far film), and the
     laterally averaged eta per 0.5 D bin in x.
  4. 4dns_filmcooled/analysis/validation_dns/results/validation_dns.txt: BR and window-mean eta (x/D 2.5-7, 7-15, 15-20).
Not stored: any 6 FT 193M k, eps, P_k line or cross-plane at the b006 level other than item 3 and ref193_b006.npz
(meff_planes, centre plane and cross-planes of mu_eff factors; not compared here).
Relative change = (value_6 - value_10) / value_10 where the quantity is not a logarithm. The shifts of rl.txt are
differences of logarithms (relative change of the ratio-type quantity = exp(shift) - 1).
"""
import os

import numpy as np

REPO = '/home/sk999/Documents/4dns_filmcooled/analysis/'
AS = '/mnt/Elements/DNS/analysis/asme2027_figs/'
OUT = '/home/sk999/Documents/ASME_2027/figures/code/data/reference_convergence_6_10ft.txt'
lines = []


def P(s=''):
    lines.append(s)


P('# 193M reference, stored 6 FT (stat3 b006) against 10 FT (stat3 b010) records, x/D 4-20 where the data allow.')
P('# Script: figures/code/reference_convergence_table.py (numpy only). Output: this file.')
P('# Definitions: change = value(6 FT) - value(10 FT). Sources are listed per section. No raw snapshots were averaged.')
P('# Old statement tested: "between 6 and 10 FT the regional values of the reference move by 0.046 or less".')
P('# Origin of 0.046 (identified): it is the film 3-10 shift of ln mu_eff in rl.txt, the largest of 20 of the 21 totals; the')
P('#   21st (hole metering, ln mu_eff, -0.073) is larger and was not covered by the statement.')
P('# The 6 FT average of the 193M exists (batch b006, mean time 0.0216 s = 6.00 FT of 3.59 ms); the 10 FT average is b010.')
P()

# ---- 1. rl.txt
tot = {}
sec = None
for ln in open(REPO + 'record_length_c193b/results/rl.txt'):
    if ln.startswith('## '):
        sec = ln[3:].strip()
        continue
    if ln.startswith('#') or not ln.strip() or ln.startswith('region'):
        continue
    t = ln.split()
    if 'total' in t:
        i = t.index('total')
        region = ' '.join(t[:i])
        shift, se6, se10, sesh = (float(v) for v in t[i + 1:i + 5])
        tot.setdefault(region, {})[sec] = (shift, se6, se10, sesh)
P('## 1. Regional <ln X>: shift = batch 6 - batch 10 (source: record_length_c193b/results/rl.txt, "total" rows)')
P('# region       | mu_eff: shift SE_6 SE_10 | kappa_eff: shift SE_6 SE_10 | Pr_t,eff: shift SE_6 SE_10 | |shift|/SE_6 (mu, kappa, Pr)')
allabs = []
for region, d in tot.items():
    row = f'{region:12s} |'
    ratios = []
    for q in ('mu', 'kappa', 'Pr'):
        s, a, b, _ = d[q]
        allabs.append((abs(s), region, q, s))
        ratios.append(abs(s) / a if a else np.nan)
        row += f' {s:+.3f} {a:.3f} {b:.3f} |'
    row += ' ' + ' '.join(f'{r:.1f}' for r in ratios)
    P(row)
allabs.sort(reverse=True)
film = ('jet 0-3', 'film 3-10', 'film 10-25')
P()
P('Largest |shift| over all 21 totals: ' + '; '.join(f'{r} {q} {s:+.3f}' for _, r, q, s in allabs[:3]))
P(f'Largest |shift| excluding hole metering mu_eff: {max(a for a in allabs if not (a[1] == "metering" and a[2] == "mu"))[0]:.3f}')
P('Largest |shift| over the three flow regions above the plate (jet 0-3, film 3-10, film 10-25), three quantities: '
  f'{max(a[0] for a in allabs if a[1] in film):.3f}')
P('Note: film 10-25 includes x/D 20-25 (outlet buffer region of the point-wise regions); no x/D 4-20 split exists in rl.txt.')
P()

# ---- 2. prt_classic.txt
P('## 2. Classic Pr_t,R of the 193M by region, volume least squares, z/D >= 0.3 (source: eps_prt_c193b/results/prt_classic.txt)')
rows = {}
for ln in open(REPO + 'eps_prt_c193b/results/prt_classic.txt'):
    if ln.startswith('#') or ln.startswith('region') or not ln.strip():
        continue
    t = ln.split()
    rows[(t[0], int(t[1]))] = float(t[4])
P('# region        Pr_t,R(6 FT)  Pr_t,R(10 FT)  change   relative change')
for reg in ('near_jet_0_3', 'wake_3_10', 'wake_10_25'):
    a, b = rows[(reg, 6)], rows[(reg, 10)]
    P(f'{reg:13s}  {a:.3f}         {b:.3f}          {a - b:+.3f}   {(a - b) / b:+.3f}')
P('Note: wake_10_25 spans x/D 10-25. No jackknife SE stored for these.')
P()

# ---- 3. plate eta
a = np.load(AS + 'fig_eta_x/plate_193M.npz')
b = np.load(AS + 'fig_eta_x/plate_193M_b010.npz')
assert np.array_equal(a['x'], b['x']) and np.array_equal(a['y'], b['y'])
x, y, e6, e10 = a['x'], a['y'], a['e'], b['e']
P(f'## 3. Plate eta at the plate vertices (source: fig_eta_x/plate_193M.npz mean_time {float(a["mean_time"]):.4f} s = '
  f'{float(a["mean_time"]) / 3.59e-3:.2f} FT; plate_193M_b010.npz {float(b["mean_time"]):.4f} s = {float(b["mean_time"]) / 3.59e-3:.2f} FT)')
P('# The vertex mean is not the solver lateral average (plot_stat3.py), so the level differs from section 4; the change is the same vertices in both records.')
P('# Regional mean = mean over x/D bins of 0.5 D of the (y-average of the vertices in the bin), |y|/D <= 3. Same vertices in both records.')
P('# region       eta_6    eta_10   change    relative')
for nm, x0, x1 in (('x/D 4-10', 4, 10), ('x/D 10-20', 10, 20), ('x/D 4-20', 4, 20)):
    edges = np.arange(x0, x1 + 1e-9, 0.5)
    m6, m10 = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (x >= lo) & (x < hi) & (np.abs(y) <= 3)
        if s.any():
            m6.append(e6[s].mean())
            m10.append(e10[s].mean())
    m6, m10 = np.mean(m6), np.mean(m10)
    P(f'{nm:13s}  {m6:.4f}  {m10:.4f}  {m6 - m10:+.4f}  {(m6 - m10) / m10:+.4f}')
edges = np.arange(4, 20 + 1e-9, 0.5)
d = []
for lo, hi in zip(edges[:-1], edges[1:]):
    s = (x >= lo) & (x < hi) & (np.abs(y) <= 3)
    d.append((e6[s].mean() - e10[s].mean(), 0.5 * (lo + hi)))
d = np.array(d)
i = np.argmax(np.abs(d[:, 0]))
P(f'Laterally averaged eta per 0.5 D bin, x/D 4-20: max |change| {abs(d[i, 0]):.4f} at x/D {d[i, 1]:.2f}; mean |change| {np.abs(d[:, 0]).mean():.4f}')
cl = (np.abs(y) <= 0.25) & (x >= 4) & (x <= 20)
P(f'Vertices with |y|/D <= 0.25, x/D 4-20: mean change {np.mean(e6[cl] - e10[cl]):+.4f}; max |change| {np.abs(e6[cl] - e10[cl]).max():.4f}')
s = (x >= 4) & (x <= 20) & (np.abs(y) <= 3)
dd = e6[s] - e10[s]
P(f'All plate vertices, x/D 4-20, |y|/D <= 3 (n = {dd.size}): max |change| {np.abs(dd).max():.4f}; 99th percentile of |change| {np.percentile(np.abs(dd), 99):.4f}')
P()

# ---- 4. validation_dns.txt
P('## 4. BR and window-mean eta, stat3 batches (source: validation_dns/results/validation_dns.txt)')
w = {}
for ln in open(REPO + 'validation_dns/results/validation_dns.txt'):
    if ln.startswith('193M 3DNS'):
        t = ln.split()
        key = 'b006' if 'b006' in ln.split(')')[0] else 'b010'
        k0 = ln.index(')') + 1
        v = ln[k0:].split()
        w[key] = [float(v[0])] + [float(q) for q in v[2:5]]      # BR, then the three eta windows (v[1] is n_mon)
P('# batch   BR     eta 2.5-7   eta 7-15   eta 15-20')
for key in ('b006', 'b010'):
    P(f'{key}   ' + '  '.join(f'{q:.3f}' for q in w[key]))
P('change 6-10  ' + '  '.join(f'{p - q:+.3f}' for p, q in zip(w['b006'], w['b010'])))
P()
P('## 5. Verdict on the old statement')
P(f'  "0.046 or less" holds for 20 of the 21 regional ln mu_eff / ln kappa_eff / ln Pr_t,eff totals of rl.txt (largest of the 20: film 3-10 mu_eff, +0.046).')
P('  It does not hold for ln mu_eff in the hole metering section (-0.073). For the three regions above the plate it holds (section 1).')
P('  For plate eta (section 3), BR and window-mean eta (section 4) and Pr_t,R (section 2) the changes are smaller than 0.046 in absolute value.')

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, 'w') as f:
    f.write('\n'.join(lines) + '\n')
print('\n'.join(lines))
