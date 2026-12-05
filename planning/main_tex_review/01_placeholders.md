# Placeholder values for manuscript/main.tex (commit 10e4fdc)

Recommended inputs only. main.tex is unchanged. Line numbers refer to 10e4fdc.
Script: `figures/code/placeholder_values.py`. Table: `figures/code/data/placeholder_values.txt` (every value below is in it unless
another source is named). Ratios are RANS 50M / 193M DNS unless stated. Nothing beyond x/D 20.

## 1. Placeholders

| Line | Fragment | Recommended | Exact | Source and method | Confidence / notes |
|---|---|---|---|---|---|
| 371 | "initially the RANS is **X** times higher than the 193M DNS" | 1.47 (at x/D 4) | 0.1414 / 0.0960 = 1.473 | fig:budget (a) data: `data/coolant_budget_les_table.txt`, section B (fine planes, fig_coolant_budget.py). First plotted station x/D 4. | High for the plotted quantity. The ratio falls to 1.09 at x/D 15 and rises to 1.16 at x/D 20, so the decrease with distance does not hold at x/D 20. See section 3 for the second definition. |
| 371 | "By x/D ≥ 15 ... within **X %** of each other" | 0.011 in Γ/(U∞D) (absolute); as a percentage: 12 % of the 193M DNS value at x/D 4 | abs. differences at x/D 15 / 20: RANS−DNS 0.0053 / 0.0067; RANS−LES 0.0111 / 0.0113; LES−DNS −0.0058 / −0.0046. Largest = 0.0113 = 11.8 % of 0.0960 | same table | A percentage relative to the local values cannot support the sentence: RANS is 9 % (x/D 15) and 16 % (x/D 20) above the DNS and 22 % / 31 % above the LES. A true statement needs either an absolute difference or a percentage of a named fixed value. Recommend the absolute form. |
| 371 | "RANS **X** times stronger than the DNS" by x/D 20 | 1.16 | 0.0475 / 0.0408 = 1.164 | same table | High. |
| 371 | "and **X** times the LES by x/D = 20" | 1.31 | 0.0475 / 0.0362 = 1.312 | same table | High. |
| 403 | "At x/D = 4, 10 and 20 J^t_w,RANS is **X, 0.45** and **X** lower" | ratio 0.37, 0.45, 0.58; deficit 63 %, 55 %, 42 % | 8.36/22.33 = 0.374; 2.89/6.41 = 0.451; 2.82/4.87 = 0.580 | `n7_surface_c193b_b010_rans50_zxpt.npz` (the arrays of fig:budget (b)); also `data/coolant_budget_les_table.txt` | High. 0.45 is the ratio RANS/DNS, not the deficit. "0.45 lower" reads as a 45 % deficit; the deficit is 55 %. |
| 406 | "J^t_y,RANS starts initially **X** times lower" | 3.5 times lower (ratio 0.29) at x/D 4 | 0.78 / 2.70 = 0.288; inverse 3.47 | `n7_swap_lateral.npz` (fig:budget (d)), lat_zx_*_turb_ye0.5 | High. At x/D 5 the ratio is 0.38. |
| 433 | "K^{1/2} term is **X** times smaller than the DNS" | 0.59 times that of the DNS (1.7 times smaller) | volume-mean k^{1/2} ratio below z_x, x/D 4-20 = 0.593 (Shapley term −0.268) | `data/meff_split_terms.txt` (fig_meff_split_film.py), recomputed by `_meff_split_nearfar.compute_curve` | High. "0.59 times smaller" misreads: 0.59 is the ratio. Same phrasing issue as line 403. |
| 462 | "below z_x being ~**X**" | 1.56 | 1.559 (jackknife SE 0.136) | `data/prt_ratio_table.txt` "mean 4-20", BELOW z_x; reproduced on the drawn cells of fig:prtmap (a): ratio of sums Σ(w·0.9)/Σ(w·Pr_t,193), w = dx dz f | High. Same averaging as the 1.333 above z_x. Below z_x includes the dashed region. Below z_x without the dashed region: 1.34. |
| 561 | "agrees with the reference 193M DNS to within **X %**" | 3 % | largest of 20M LES, 50M ILES, 100M DNS over x/D 4-10, 10-20, 4-20: 2.7 % (20M LES, 10-20) | `fig_eta_x.lateral` (eta_lateral.txt of the stat3 batches), window means of the 0.1 D values; 193M/LES/experiment reproduce `aposteriori_table.txt` (0.268/0.218/0.237; 0.264/0.212/0.232; 0.270/0.223/0.241) | High. Per run and window in section 2, item 6. |

Values behind line 561 (percent of the 193M DNS, run − 193M):

| Run | x/D 4-10 | 10-20 | 4-20 |
|---|---|---|---|
| 100M DNS | +0.9 % | +1.3 % | +1.1 % |
| 50M ILES | +1.0 % | +0.9 % | +0.9 % |
| 20M LES | −1.5 % | −2.7 % | −2.2 % |
| Experiment, low FST (exp − 193M) | +0.8 % | +2.3 % | +1.7 % |

Against the low-FST experiment, (run − exp)/exp: 193M DNS −0.8 / −2.3 / −1.7 %; 20M LES −2.3 / −4.9 / −3.8 %;
50M ILES +0.1 / −1.4 / −0.8 %; 100M DNS +0.1 / −1.1 / −0.6 %. All scale-resolving runs lie within 5 % of the experiment.

## 2. Confirmed neighbouring values

| Line | Statement | Data | Result |
|---|---|---|---|
| 122 (abstract) | scale-resolving runs "within 0.006" of the reference | largest |run − 193M| = 0.0059 (20M LES, x/D 10-20) | match |
| 327 | RANS film "33 % narrower on average" | η half width (fig_eta_lateral definition, per 0.1 D x bin, x/D 4-20): mean ratio 0.596 (40 % narrower), ratio of mean widths 0.568; 0.708 over 4-10, 0.503 over 10-20. Coolant-plume half width (z-integrated θ, fig_mean_features): 0.909, 0.862, 0.797, 0.764, 0.750 at x/D 4, 6, 10, 15, 20 (9-25 % narrower) | **mismatch**: no definition found gives 33 %. 33 % is the RANS η̄ deficit over x/D 10-20 (line 339). |
| 371 | RANS HV legs "undetectable past x/D ~4.1" | fine planes at x/D 4, 5, 6, 8, ...: RANS HV detected at x/D 4 (Γ 0.0211), not detected at x/D 5 and beyond (`data/mean_features_table.txt`) | **cannot confirm 4.1**: the planes are 1 D apart there. The data support "not detected from x/D 5". |
| 392 | coolant flow rate ~5.7 g s⁻¹, z/D ≤ 2, x/D 4-20, "stays constant" | 193M 5.71 / 5.69 / 5.47 g s⁻¹; RANS 5.84 / 5.82 / 5.57 g s⁻¹ at x/D 5 / 10 / 20 (`planning/figure_story/check_coolant_in_cv_table.txt`, one pitch) | match to ±0.15 g s⁻¹; it falls by 4 % between x/D 10 and 20 in both runs. Unit g s⁻¹ is correct (pitch-integrated rate). |
| 403 | J^t_w > J^m_w in the DNS and LES "from x/D = 4" | 193M: crossing at x/D 4.32 (linear between samples; first 0.25 D sample 4.50); at x/D 4 J^t 22.33 < J^m 24.34. 20M LES: crossing at x/D 3.83; at x/D 4 J^t 23.84 > J^m 22.38 | match for the LES; **mismatch for the 193M DNS** (x/D 4.3). Conclusion 3 "x/D > 4.5" matches the first sample, not the interpolated crossing. |
| 403 | never true in the RANS | max J^t/J^m over x/D 4-20 = 0.62; no crossing in x/D 3-20 | match |
| 406 | J^t_y RANS 0.7 of the DNS at x/D 10 | 1.40 / 2.00 = 0.703 | match |
| 406 | J^t_y values match at x/D ~17.5 | crossing at x/D 17.33 (linear); first sample at or above: 17.50 (ratio 1.010) | match |
| 406 | J^m_y RANS 1.56 times the DNS at x/D 10 | −6.49 / −4.15 = 1.564 | match |
| 406 | J^m_y RANS peaks at x/D ~5 | most negative at x/D 4.75 (−13.80); ratio 1.86 at x/D 5; ratio > 1 at all x/D 4-20 (1.30-1.86) | match |
| 406 | net flux wall to z/D 2 at x/D 5 "2 g s⁻¹ outward" | 193M: mean −2.78, turbulent +5.91, net **+3.14 g s⁻¹ m⁻¹** (extended samples, check: to z_x gives −7.40 / +2.65, identical to the stored values). Net +2.03 at x/D 10, +1.52 at x/D 20. RANS 50M at x/D 5: mean −6.20, turbulent +3.53, net −2.67 (inward) | **mismatch** in value (3.1, not 2) and unit (g s⁻¹ m⁻¹: J is a flux per unit length). The outward transport is turbulent: confirmed. The value applies to the 193M DNS; the RANS net flux to z/D 2 is inward. |
| 409 | up-wash at the CRVP core height 1.66 times at x/D 10 | 1.656 (`mean_features_table.txt`, W/U centre at z_c) | match |
| 409 | inward velocity 1.89 times at x/D 10 | 1.886 (V/U inward at z/D 0.1) | match |
| 409 | RANS width 0.75 that of the DNS at x/D 20 | coolant-plume half width (z-integrated θ falls to half its centreline value) 0.750; η half width 0.467 (`eta_lateral_table.txt`) | match for the plume half width only. The sentence must name that definition. |
| 433 | RANS eddy viscosity ~0.6 of the DNS below z_x | 0.582 | match |
| 433 | LES "within 10 %" of the DNS below z_x | mean x/D 4-20 1.067 (+6.7 %); 1 D slabs 0.977-1.091 (`data/meff_les_table.txt`) | match |
| 433 | L_eff ~0.47 | 0.468 | match |
| 433 | alignment falls from 2.5 near the hole to ~1.7 at x/D 20 | 1/cos θ_193: 2.46 (slab x/D 4-5), 1.73 (slab 19-20); window 4-20 2.02 | match |
| 433 | above z_x: total 6 % higher, length 0.80, k^{1/2} 1.13 | 1.056, 0.800, 1.130 | match |
| 462 | Pr_t ratio ~1.33 above z_x | 1.333 (ratio of sums; area-weighted mean of the cell ratio 1.342) | match |
| 462 | ~5 in the dashed region | area-weighted mean of the cell ratio 4.97 (the number final_figure prints); ratio of sums with the 1.33 averaging 4.40; geometric mean 4.65; 0.9 / regional Pr_t of the region (ratio of flux sums, prt_region_check.txt) 7.24 | match with the area-weighted mean. With the averaging used for 1.33 and 1.56 the value is 4.4. |

## 3. CRVP circulation: two definitions

**Definition plotted in fig:budget (a)** (`fig_mean_features.crvp_fine`, fine cross-planes of 0.02 D): ω_x smoothed with a Gaussian of
0.15 D; core = peak of the main-sign ω_x near the tracked volume core; Γ = integral of ω_x over the connected region where ω_x ≥ 0.2
of that peak, clipped to a box of ±0.8 D around the core and to z/D ≥ 0.05; mean of the two sides.

**Definition of `data/qcr_meanflow_check.txt`**: integral of the main-sign ω_x only, over the whole half pitch y/D 0-3, z/D 0-2, on the
n4 volume grid (0.05 D) smoothed with SIG = (2, 3, 3) cells; mean of the two sides.

Γ/(U∞D), fig:budget (a):

| x/D | 193M DNS | 20M LES | RANS 50M | RANS/DNS | RANS/LES |
|---|---|---|---|---|---|
| 4 | 0.0960 | 0.0905 | 0.1414 | 1.47 | 1.56 |
| 5 | 0.0914 | 0.0843 | 0.1257 | 1.38 | 1.49 |
| 10 | 0.0660 | 0.0650 | 0.0851 | 1.29 | 1.31 |
| 15 | 0.0573 | 0.0515 | 0.0626 | 1.09 | 1.22 |
| 20 | 0.0408 | 0.0362 | 0.0475 | 1.16 | 1.31 |

Half-pitch main-sign circulation (qcr_meanflow_check.txt, item 1b; no x/D 4 station and no LES in that file):

| x/D | 193M DNS | RANS 50M | RANS/DNS | panel (a) / half pitch, DNS | panel (a) / half pitch, RANS |
|---|---|---|---|---|---|
| 5 | 0.1176 | 0.1220 | 1.04 | 0.78 | 1.03 |
| 10 | 0.1107 | 0.0948 | 0.86 | 0.60 | 0.90 |
| 15 | 0.1033 | 0.0716 | 0.69 | 0.55 | 0.87 |
| 20 | 0.0765 | 0.0557 | 0.73 | 0.53 | 0.85 |

The two definitions give the RANS−DNS difference opposite signs from x/D 10 onwards; at x/D 5 both give the RANS higher (1.38 and 1.04).
The panel (a) contour holds only the vorticity above 0.2 of the core peak within 0.8 D of the core. The RANS peak is higher (1.29-1.52
times the DNS at x/D 4-15 in mean_features_table.txt) and its core sits closer to the centreline (|y_c|/D 0.6 against 1.0), so the
contour holds 85-90 % of the RANS half-pitch main-sign circulation at x/D 10-20 but only 53-60 % of that of the DNS, whose main-sign
vorticity is spread at lower levels outside the contour (interpretation from the tables above, medium confidence; the two tables come
from different grids and smoothing, which shows at x/D 5 where the RANS panel (a) value exceeds its half-pitch value by 3 %).
Panel (a) therefore measures the strength of the concentrated core; the half-pitch integral measures all main-sign vorticity in the
cross-section.

## 4. Sentences with the values filled

Owner's wording kept; only the placeholders are filled. Where a strict fill gives a wrong reading, a second version changes the fewest
words and the change is named.

**Line 371**, strict fill with the percentage of the initial 193M value:

> Comparing the vortex strengths initially the RANS is \textbf{1.47} times higher than the 193M DNS with the differnce reducing with streamwise distance. By $x/D\geq15$ the CRVP strengths between the simulations are within \textbf{12\,\%} of each other but the fractional difference remain high with the RANS \textbf{1.16} times stronger than the DNS and \textbf{1.31} times the LES by $x/D=20$. The HV legs in the DNS and LES also agree and are detectable for the entire length of $x/D$ 4-20 whereas in RANS they are undetectable past $x/D\sim4.1$\\

Recommended (absolute difference; "\,\%" removed; "past $x/D\sim4.1$" replaced by the station the data support):

> Comparing the vortex strengths initially the RANS is \textbf{1.47} times higher than the 193M DNS with the differnce reducing with streamwise distance. By $x/D\geq15$ the CRVP strengths between the simulations are within \textbf{0.011} of each other but the fractional difference remain high with the RANS \textbf{1.16} times stronger than the DNS and \textbf{1.31} times the LES by $x/D=20$. The HV legs in the DNS and LES also agree and are detectable for the entire length of $x/D$ 4-20 whereas in RANS they are undetectable from $x/D=5$\\

**Line 403**, strict fill:

> At $x/D=4,10$ and 20 $J_{w,RANS}^t$ is \textbf{0.37, 0.45} and \textbf{0.58} lower compared to the DNS.

Recommended ("lower compared to the DNS" replaced by "times that of the DNS"):

> At $x/D=4,10$ and 20 $J_{w,RANS}^t$ is \textbf{0.37, 0.45} and \textbf{0.58} times that of the DNS.

Deficit form, if preferred: "is \textbf{63, 55} and \textbf{42}\,\% lower compared to the DNS."
The preceding sentence "from $x/D=4$" holds for the LES; for the 193M DNS the crossing is at $x/D=4.3$.

**Line 406**:

> $J_{y,RANS}^t$ starts initially \textbf{3.5} times lower than  $J_{y,DNS}^t$ by $x/D=10$ the RANS turbulent outward sweep is 0.7 times that of the DNS with the values match towards the end of the domain at $x/D\sim 17.5$.

Same paragraph, data value and unit: "being $3.1\,gs^{-1}m^{-1}$ outward" (193M DNS) in place of "being $2gs^{-1}$ outward".

**Line 433**, strict fill and recommended (strict "0.59 times smaller" reads as the inverse):

> $L_{eff}$ in the RANS is the largest contributor and is only $\sim 0.47$ times that of the DNS while the $K^{1/2}$ term is $1.7$ times smaller than the DNS.

or, in the form of the $L_{eff}$ clause:

> $L_{eff}$ in the RANS is the largest contributor and is only $\sim 0.47$ times that of the DNS while the $K^{1/2}$ term is $0.59$ times that of the DNS.

**Line 462**:

> The RANS setting of $Pr_t=0.9$ is too high across $x/D$ 4-20 with the average above $z_x$ being  to large by a factor of $\sim1.33$ when compared to the DNS and below $z_x$ being $\sim 1.56$.

**Line 561**:

> For scale resolving simulations from the 20M cell LES upwards, the span averaged effectiveness ($\etab$) agrees with the reference 193M DNS to within $3\,\%$ and with the low FST experiment.

## 5. Not computed or not available

- HV-leg end location of the RANS between x/D 4 and 5: no plane exists between them.
- No definition reproduces "33 % narrower" (line 327).
- The stored `n7_swap_lateral.npz` holds no 193M lateral flux to z/D 2 (`lat_z2_193`); this file computes it from `ext2/n7ext_samples.npz` with the definitions of `n7_swap_lateral.py` and checks it against the stored values to z_x (exact match at x/D 4, 5, 10, 20).
