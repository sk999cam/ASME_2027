# 03 Consistency review of manuscript/main.tex (commit 10e4fdc)

Scope: every factual statement checked against (a) other sections, (b) the paper's own tables, captions and figure files, (c) the data
tables in `figures/code/data/`. main.tex was not changed. Line numbers refer to commit 10e4fdc. Data values outrank the text; where two
data sources disagree, both are given with their definitions.

Sources used (all read-only): `aposteriori_table.txt`, `generalisability_table.txt`, `prt_region_check.txt`, `prt_ratio_table.txt`,
`prt_x_table.txt`, `prt_span_method_fig8.txt`, `prt_volume_se.txt`, `sst_limiter_check.txt`, `qcr_meanflow_check.txt`,
`meff_split_runs.txt`, `meff_split_terms.txt`, `meff_les_table.txt`, `meff_les_table_fixed.txt`, `dns_misalignment_check.txt`,
`dns_misalignment_check_tables.txt`, `eta_lateral_table.txt`, `swap_lateral_table.txt`, `coolant_budget_les_table.txt`,
`mean_features_table.txt`, `spanwise_diffusivity_table.txt`, `resolution_table.txt`, `resolution_eta193_<case>.npz` (data of
fig_resolution.pdf), `convergence_b006_b010.txt`, `reference_convergence_6_10ft.txt`, `wall_yplus_table.txt`,
`feedback_1130_numbers.txt`; run record `4dns_filmcooled/analysis/substitution_c50b/README.md`; `manuscript/references.bib`;
the 13 included figure files.

---

## 1. Conflicts

Numbered, most serious first. 29 items.

### 1.1 Imposed stresses and heat flux are those of the 50M ILES, not the DNS (lines 522, 525, 537, 543)
- Text: 522 "The turbulent heat flux of the DNS was therefore imposed in RANS"; 525 "Imposed in the whole domain the DNS heat flux
  recovers 72 %", "the mismatch of the mean DNS heat flux and the the mean velocity of the RANS"; 537 "the DNS stress was imposed in
  the RANS ... both the stresses and the heat flux from the DNS"; 543 "Both of the runs with the stresses of the DNS".
- Data: `aposteriori_table.txt`, runs A, B, C, P2: "imposes 50M ILES inputs (C50b b006)"; Flag 1: "Runs A, B and P2 impose stresses /
  heat flux from the 50M ILES (C50b b006), not the 193M DNS; all differences are against the 193M DNS". Run record
  `analysis/substitution_c50b/README.md`: "Data. C50b stat3 batch 6 (6.0 FT). The RANS p0dns 50M runs on the same CGNS mesh, so each
  STAR cell is one 3DNS hex".
- The table rows (499-502) say "Resolved heat flux" / "Resolved stresses" and are correct; only the prose names the wrong source.
- Recommended (522): "The turbulent heat flux of the 50M ILES, which shares the mesh of the RANS 50M, was therefore imposed in the
  RANS, firstly in the whole domain and secondly in the film only ($x/D\geq3$), with the SST stresses kept."
- Recommended (525): "Imposed in the whole domain the resolved heat flux recovers $72\,\%$ of the $\etab$ deficit but over spreads
  the film ... as the mismatch of the mean heat flux of the 50M ILES and the mean velocity of the RANS likely causes the spread."
- Recommended (537): "A simulation was also performed in which the stresses of the 50M ILES were imposed in the RANS, and a further
  simulation in which both the stresses and the heat flux of the 50M ILES were imposed."
- Recommended (543): "Both of the runs with the resolved stresses have a $\BR$ $11\,\%$ below that of the base ..."
- Methods (line 310) say the 50M ILES "separates the effect of the model from that of the mesh"; a sentence stating that the 50M ILES
  supplies the imposed fields because it shares the RANS 50M mesh would also give the ILES a stated role.

### 1.2 Abstract: RANS deficit "21 % lower over the domain" (line 122)
- Line 339: "21 % lower between x/D 4-10 and 33 % lower between 10-20".
- Data (`aposteriori_table.txt`, gap-filled): base 0.213 / 0.146 / 0.171 against 193M 0.268 / 0.218 / 0.237 over x/D 4-10 / 10-20 /
  4-20 = 20.5 %, 33.0 %, 27.7 % low. RANS 5M: 21.0 %, 32.8 %, 27.8 % (`feedback_1130_numbers.txt` N1b).
- "21 %" holds over x/D 4-10 only. Over x/D 4-20 the value is 28 %.
- Recommended (abstract): "... but that of the RANS, on both the 5M and 50M meshes, is $28\,\%$ lower over $x/D$ of 4-20 ($21\,\%$
  near the hole and $33\,\%$ over $x/D$ of 10-20)." "at any mesh resolution" covers two meshes (5M, 50M) only.

### 1.3 "Stronger CRVP" in the RANS depends on the circulation definition (lines 371, 409, 525, 555; Conclusions 4 and 7)
- Text 371: DNS/LES "both are weaker than the RANS"; 409 "a stronger CRVP in RANS as shown in fig:budget (a)"; 525 "which has a
  stronger CRVP"; 555 "keeps more coolant at the wall by weakening the CRVP"; C4 "a much stronger CRVP".
- Definition A, fig:budget (a), fine planes, contour 0.2 of the local peak (`coolant_budget_les_table.txt` B, `mean_features_table.txt`):
  RANS/193M 1.47 (x/D 4), 1.38 (5), 1.29 (10), 1.09 (15), 1.16 (20). Volume analysis, same contour: 1.14, 1.22, 1.14 (x/D 4, 10, 20).
  Peak |omega_x|: RANS/193M 1.44, 1.29, 1.28, 0.92 (x/D 4, 10, 15, 20).
- Definition B, `qcr_meanflow_check.txt` 1b, circulation of the main-sign vorticity over the half pitch y/D 0-3, z/D 0-2: base 0.087
  against 193M 0.106 (x/D 4-20), 0.073 against 0.100 (10-20), 0.111 against 0.115 (4-10). Under B the RANS CRVP is weaker. Peak
  vorticity under the same file: 0.165 against 0.130 (4-20).
- The core position also differs between the two data sources: `mean_features_table.txt` |y_c|/D RANS 0.56-0.69, 193M 0.58-0.63
  (x/D 4-20); `qcr_meanflow_check.txt` 1d RANS 0.60, 193M 0.98 (4-20). Both claim the fig_mean_features definition. Not resolved here.
- The text is consistent with fig:budget (a) as drawn. The statement "stronger" is true for core circulation and peak vorticity, not
  for the total main-sign circulation of the half pitch. "much stronger" (C4) does not hold beyond x/D 10 (1.09-1.16).
- Recommended (371, first sentence): "The circulation of the CRVP core, $\Gamma/(U_\infty D)$ inside 0.2 of the local peak of
  $\omega_x$, is shown in \autoref{fig:budget} (a)." Recommended (409): "These excesses in fluxes match the velocity pattern of a
  more concentrated CRVP in the RANS, with a higher core circulation (\autoref{fig:budget} (a)) and peak vorticity."
- C4 "much stronger" to be replaced by "a stronger CRVP core" (owner updates the Conclusions last).

### 1.4 "Neither changes the lateral turbulent heat flux" (line 555; Conclusion 7)
- Text 555: "Neither part changes the lateral turbulent heat flux, which is why the mid-pitch coolant is not improved." C7 the same.
- Eq. (gdh), line 194, and tab:fluxterms line 382: the RANS turbulent flux is $(\mu_t/Pr_t)\partial\tilde c/\partial y$. Lowering
  $Pr_t$ from 0.9 to 0.4 raises the lateral diffusivity by 0.9/0.4 = 2.25 times at fixed $\mu_t$. Line 412 states that a scalar $Pr_t$
  gives $\alpha_y/\alpha_z=1$. What stays unchanged is the ratio $\alpha_y/\alpha_z$, not the lateral flux.
- Lateral flux of the QCR + $Pr_t$ 0.4 run: not in any data table (not verified). The mid-pitch eta does rise slightly (0.006 to
  0.010 at x/D 20, tab:apost).
- Recommended (555): "Neither part changes the ratio of the lateral to the wall-normal diffusivity, which stays 1, and this is
  consistent with the mid-pitch coolant not being restored." C7 to follow the same wording.

### 1.5 Cause of the missing mid-pitch coolant (lines 342, 345, 549) and the orphaned gamma = 1 row (line 495)
- Text 549: "All runs give a mid-pitch likely due to the difference in approach boundary layer" (unfinished).
- Data: at x/D 20, BR 1.5: experiment 0.035, 193M DNS 0.024, RANS 50M base 0.006 (`aposteriori_table.txt`). The 193M DNS and the RANS
  share the laminar approach layer, so the RANS-to-DNS gap (0.018) is not an approach-layer effect; only the DNS-to-experiment gap
  (0.011) can be. Sweep (RANS 5M, all five runs, all BR): 0.006-0.019 against experiment 0.026-0.050 (`generalisability_table.txt`).
- The run that tests the laminar layer of the RANS, gamma = 1 behind the hole (g1F), gives 4 % recovery and mid-pitch 0.005 with the
  model intermittency at mid-pitch raised from 0.020 to 0.923 at x/D 10, z/D 0.1 (`meff_split_runs.txt`). Its subsection is commented
  out (545-546), so the row at line 495 has no text and the evidence is absent from the paper.
- Recommended (549, last sentence): "All runs give a mid-pitch $\eta$ of 0.006-0.019 at $x/D=20$ against 0.026-0.050 in the experiment.
  Part of this difference is likely due to the turbulent approach layer of the experiment, but the 193M DNS, with the same laminar
  approach layer as the RANS, reaches 0.024 at $\BR=1.5$, so the remainder lies in the closure."
- Either restore one sentence on the gamma = 1 run (values above) in Section 4.3, or delete the row at line 495.

### 1.6 Generalisation across blowing ratio (lines 549-555)
Recomputed from `generalisability_table.txt` (gap-filled columns; error of $\etab$ over x/D 4-20 against the primary experiment).
Definition that reproduces the text: sum over BR of |model - experiment| / sum over BR of experiment.

| Run | MAE (text definition) | mean of per-BR \|%\| | centreline / exp, BR 0.5, 1, 1.5, 2, 3 | mid-pitch / exp at x/D 20 |
|---|---|---|---|---|
| base SST | 40.3 % | 42.7 % | 2.45, 1.93, 1.24, 0.91, 0.47 | 0.12-0.22 (mean 0.17) |
| Pr_t 0.4 near hole | 28.3 % | 30.0 % | 1.97, 1.58, 1.13, 0.98, 0.79 | 0.17-0.29 (mean 0.23) |
| QCR + Pr_t 0.4 | 17.5 % | 19.8 % | 1.33, 1.13, 0.99, 1.09, 0.99 | 0.21-0.44 (mean 0.31) |
| HF.1 | 18.5 % | 18.2 % | 1.01, 0.79, 0.69, 0.87, 0.89 | 0.27-0.73 (mean 0.44) |
| GGDH | 23.1 % | 24.5 % | 1.49, 1.21, 1.02, 1.04, 0.84 | 0.19-0.43 (mean 0.29) |

Conflicts:
- (a) 552 "Its centreline is 1.5 times that of the experiment at $\BR=0.5$": data 2.45 times (0.371 against 0.151). The "0.5 times at
  $\BR=3$" is correct (0.47).
- (b) 552 "The mid pitch always remains too low for every $\BR$ by $\sim23\,\%$": data 23 % OF the experiment (17-29 %), i.e. 71-83 % low.
- (c) 552 "$\sim18\%$ of." (base mid-pitch): 17 % mean, 12-22 % range.
- (d) 555 "the QCR with $Pr_t$ is the best performing": 17.5 % against HF.1 18.5 % under the text definition; under the mean of per-BR
  errors the order reverses (HF.1 18.2 %, QCR 19.8 %). The centreline separates them more clearly (mean |cl/exp - 1|: QCR 11 %, HF.1 15 %);
  the mid-pitch favours HF.1 (0.44 against 0.31 of the experiment). The value $Pr_t=0.4$ is missing from "QCR with $Pr_t$".
- (e) BR 3.0 rows of base and Pr_t 0.4 near the hole are flagged PROVISIONAL (not converged) in the table and are drawn open in
  fig:general; they enter the means without a statement in the text.
- (f) The experiment set is mixed: moderate FST, Tu 5.4-5.6 % at BR 0.5, 1.0, 2.0, 3.0; low FST, Tu 0.5 %, at BR 1.5 (table header).
  Not stated in the text or caption.
- (g) 549 "The two former runs were the best performing alterations to the baseline RANS found in this study": at BR 1.5 on the 50M
  mesh, Pr_t 0.4 near the hole recovers 43 %, less than Pr_t 0.3 (58 %), Pr_t 0.4 whole domain (51 %) and QCR alone (81 %)
  (tab:apost). The baseline SST is also in the sweep but not in this list.
- Recommended (552, third and fourth sentences): "Its centreline is 2.5 times that of the experiment at $\BR=0.5$ and 0.5 times at
  $\BR=3$, with a mid pitch that is 12-22\,\% of the experiment. $Pr_t=0.4$ near the hole gives an error of $28\,\%$ with its
  centreline too high at $\BR\leq1.5$ and too low above. Its mid pitch is 17-29\,\% of the experiment at every $\BR$."
- Recommended (555, first sentence): "Overall the QCR with $Pr_t=0.4$ and HF.1 give the lowest errors of the corrections tested,
  $18\,\%$ and $19\,\%$ in $\etab$ over $x/D$ of 4-20 (sum of the absolute errors over the five blowing ratios divided by the sum of the
  experimental values); the QCR with $Pr_t=0.4$ follows the centreline more closely and HF.1 the mid pitch."
- Recommended (549): "The $Pr_t=0.4$ near the hole and the QCR with $Pr_t=0.4$ were chosen from the runs at $\BR=1.5$ ... The baseline
  SST was run alongside." and add to the caption of fig:general: "Experiment: Tu 5.4\,\% except Tu 0.5\,\% at $\BR=1.5$."

### 1.7 Where the turbulent flux overtakes the mean flux (line 403; Conclusion 3)
- 403: "$J_w^t>J_w^m$ in the DNS and LES from $x/D=4$". C3: "for $x/D>4.5$".
- Data: `coolant_budget_les_table.txt` (vertical flux through z_x, steps 0.25 D): 193M 4.50, 20M LES 4.00, RANS never. At x/D 4 the
  193M has J_m 24.34 > J_t 22.33 g s^-1 m^-1. `mean_features_table.txt` (inclined surface z = z_x(x), vertical parts): 193M 4.25.
- Recommended (403): "$J_w^t>J_w^m$ from $x/D\sim4.5$ in the DNS and from $x/D=4$ in the LES, and the same is never true in the RANS."

### 1.8 Conclusion 4 "in equal amounts" and "inwards" (line 567)
- 403: "$J_{w,*}^s>J_{w,\#}^s$ at $x/D<10$ ... For $x/D\geq10$ $J_{w,*}^s \sim J_{w,\#}^s$".
- Data (`swap_lateral_table.txt`): J[193,R]/J[193] (coolant distribution) against J[R,193]/J[193] (velocity): 1.60 / 1.24 (x/D 5),
  2.07 / 1.57 (7), 2.65 / 2.71 (10), 2.65 / 2.99 (15), 2.47 / 2.95 (20). Equal at x/D 10 only; downstream of 10 the velocity effect is
  1.13-1.19 times the coolant effect; upstream the coolant effect is larger.
- The swap test is done for $J_w$ only (tab:fluxterms, "--" in the $J_y$ column). The inward excess has no swap test, so C4 "inwards
  ... in equal amounts" is not covered by a test.
- C4 lists for the owner: equal shares hold at x/D ~10; near the hole the lack of spread dominates; downstream of x/D 10 the velocity
  effect is 13-19 % larger; inward flux not separated.

### 1.9 Eddy-viscosity deficit: "slightly offset" and the omitted k term (Abstract line 122; Conclusion 5 line 569; line 433)
- Data (`meff_split_terms.txt`, below z_x, x/D 4-20): total ln ratio -0.542 (ratio 0.582) = rho +0.022, k^1/2 -0.268, L_eff -0.702,
  cos +0.407. Plain ratios: k^1/2 0.593, L 0.468, 1/cos_193 2.02.
- The alignment term offsets 58 % of the length term (0.407/0.702); "slightly offset" (C5) does not match. The k^1/2 term (-0.268) is
  half the total deficit; the Abstract ("due to a shorter eddy length-scale") and C5 name the length only; line 433 names both.
- Line 433 placeholder "$K^{1/2}$ term is $X$ times smaller": 0.59 times (k^1/2 ratio 0.593, 4-20).
- Station range of the mu ratio (abstract "0.55-0.67"): 0.555 (x/D 20), 0.578 (10), 0.661 (5) on the paper route; 0.565-0.683 over
  1 D slabs on the span route (`meff_les_table.txt`). "0.55-0.67" mixes the two routes; "0.56-0.66" (paper route) or "~0.6" (mean
  0.58) is consistent.
- Recommended (433): "... while the $k^{1/2}$ term is 0.59 times that of the DNS."

### 1.10 Turbulent Prandtl number values (Abstract 122; lines 462, 465; Conclusion 6 line 571)
- Abstract "$\sim0.3$": regional $Pr_t$ of the 193M over x/D 4-20, z/D >= 0.3 = 0.319 (`feedback_1130_numbers.txt` N8). This value
  is not stated in the Results; the Results give 0.24 (4-10) and 0.43 (10-20) (data 0.241, 0.431: correct).
- C6 "0.14-0.43": no source for 0.14. The dashed region of fig:prtmap gives 0.124 (`prt_region_check.txt`, region A); the
  column minimum excluding z/D < 0.2 at x/D 5 is 0.096 (`prt_span_method_fig8.txt`).
- 462 "the RANS $Pr_t$ is $\sim5$ times that of the DNS" in the dashed region: region A, ratio of the region sums 0.9/0.124 = 7.24.
  The dashed contour is defined as ratio >= 3 (`prt_region_check.txt`). "$\sim5$" is not a value of any table.
- 462 placeholder "below $z_x$ being $\sim X$": `prt_ratio_table.txt`, same estimator as the "1.33" above z_x (ratio of
  w-weighted Pr_t sums): 1.56 +- 0.14 (mean 4-20). A second estimator (`prt_region_check.txt`, ratio of flux sums): 3.92 below z_x
  outside A, 1.49 above z_x. The two estimators disagree by a factor 2.5 below z_x; the text must use the one of "1.33" (1.56).
- Recommended (462): "... with the average above $z_x$ being too large by a factor of $\sim1.33$ when compared to the DNS and below
  $z_x$ by $\sim1.6$. The value is the most mismatched in the highlighted region in \autoref{fig:prtmap} (a), where the RANS $Pr_t$
  is $\sim7$ times that of the DNS."
- Add to 465 if the Abstract keeps "0.3": "Over $x/D$ of 4-20 together it is $\sim0.32$."
- C6 to read "0.24-0.43" (regional values), or "0.12-0.43" if the dashed region is included with its definition.

### 1.11 "wall normal components" of the misaligned stress (line 443)
- Text: "Around $90\,\%$ of the misaligned stress lies in the wall normal components".
- Data (`dns_misalignment_check.txt` section 3): the normal-stress components (xx+yy+zz) carry 0.87-0.99 of |a_perp|^2 below z_x;
  within them xx carries 0.51-0.65, zz 0.22-0.37, yy 0.03-0.11. The wall-normal component zz is the second contributor, not the main one.
- Recommended: "Around $90\,\%$ of the misaligned stress lies in the normal-stress components, mainly the streamwise one, with the wall
  strongly damping the wall-normal fluctuations relative to the lateral ones."
- The values "0.64 under the jet core to 0.33 at mid-pitch" are the volume mean of the pointwise cos (estimator M: 0.638, 0.332); the
  stress-weighted ratio R gives 0.340 and 0.243. State "volume-averaged" once.

### 1.12 Resolution shares (line 292): two data sources disagree
- Text: above the plate 0.24 / 5.2 / 24 / 44 / 92 %; film 1.1 / 5.1 / 18 / 30 / 90 % (193M, 100M, 50M, 20M, 5M); hole 26 %.
- Data of fig_resolution.pdf (`resolution_eta193_<case>.npz`, recomputed here): domain 0.24 / 5.16 / 23.5 / 44.3 / 91.9 %; film
  1.13 / 5.09 / 17.9 / 30.1 / 90.4 %; hole 193M 26.4 %. Text and figure agree.
- `resolution_table.txt` and `feedback_1130_numbers.txt` N3 (histograms `length_hist_x20_<tag>.npz` on /mnt, eta mapped through the
  mesh family): domain 0.24 / 2.74 / 16.8 / 31.4 / 91.9 %; film 1.13 / 4.36 / 15.7 / 25.5 / 90.4 %. The 100M, 50M and 20M values are
  lower. The 193M and 5M agree.
- The two sources map the 193M eta onto the coarser meshes differently (header of fig_resolution.py: "mapped onto the other meshes
  at the nearest 193M node"). Not resolved here. The owner should decide which mapping the paper uses and make the figure, the text
  and `resolution_table.txt` agree.
- "the diffuser being the worst resolved region with $34\,\%$": 33.8 % (N3, including the hole). Confirmed.

### 1.13 Convergence of the RANS: residual level (line 244)
- Text: "fall of residuals by 6-8 decades to a level of $10^{-6}$ on all".
- Data (`aposteriori_table.txt`, "largest normalised residual of the nine equations", from convergence.md): base 1.31e-4 (equation:
  intermittency); all corrected runs 1.2e-4 to 7.5e-4. No run in the table reaches 1e-6 on all equations.
- The definitions may differ (largest normalised residual against fall from the initial value). Recommended: "Convergence was judged
  by the fall of the residuals, the largest normalised residual being below $2\times10^{-4}$ (intermittency equation), with the RANS 5M
  and RANS 50M agreeing in $\BR$ to within $0.06\,\%$ and $\etab$ averaged between $x/D$ of 4-20 to within $0.13\,\%$." (5M against 50M:
  -0.13 % over 4-20, `feedback_1130_numbers.txt` N1c; "0.1 %" is the rounded value.)

### 1.14 Film width: "33 % narrower on average" (line 327) and "0.75" (line 409)
- 409 "by $x/D=20$ the RANS width is $0.75$ that of the DNS": half width of the coolant field theta summed over z on the cross plane
  (`mean_features_table.txt`, N5B): RANS/193M 0.885 (x/D 5), 0.797 (10), 0.750 (20). Confirmed, a cross-plane quantity.
- 327 "the RANS film $33\,\%$ narrower on average", attributed to the plate maps of fig:overview: no width in any table gives 33 %.
  Plate-eta half width (`eta_lateral_table.txt`): RANS 50M/193M 0.90 (x/D 4), 0.56 (10), 0.47 (20). The cross-plane half width gives
  12-25 % narrower. The value 32.9 % in N5A is the mean |eta_RANS - eta_193| over the plate as a share of the 193M plate mean, not a width.
- Recommended (327): "... with the RANS film narrower: the half width of the plate $\eta$ is 0.56 of that of the DNS at $x/D=10$ and
  0.47 at $x/D=20$." Recommended (409): "... by $x/D=20$ the half width of the coolant in the cross plane of the RANS is 0.75 that of
  the DNS." Define both once (Section 5).

### 1.15 Caption of fig:meffsplit does not describe the file (line 438)
- Caption: "(a) $\ln(\mu/\meff^{193})$ below $z_x$, RANS 50M with its split and 20M LES; RANS factor ratios (b) below and (c) above $z_x$."
- File fig_meff_split_film.pdf: two panels, (a) below $z_x$, (b) above $z_x$, each the total and the four terms ($\rho$, $k^{1/2}$,
  $\Leff$, $\cos\theta$) of the RANS 50M only; no LES curve; no panel (c).
- Text 433 refers to (a) below and (b) above: consistent with the file. "that of the LES is within $10\,\%$ for the DNS" (433) is not
  shown in any figure; data `meff_les_table_fixed.txt`: LES/193M below z_x 1.067 (mean 4-20), slabs 0.978-1.091. Confirmed by data.
- Recommended caption: "Split of the eddy-viscosity ratio of the RANS 50M to the 193M DNS into density, $k^{1/2}$, $\Leff$ and
  $\cos\theta$ terms (Equation~\ref{eq:logsplit}): (a) below and (b) above $z_x$."

### 1.16 Wrong panel references (lines 345, 391, 475)
- 345 "\autoref{fig:etax} (c) shows the DNS/LES $\eta$ rising ... to 0.024": mid-pitch and gamma are in panel (d); (c) is y/D = +-1.5.
- 475 "moves the centreline effectiveness towards that of the 193M DNS (\autoref{fig:apost} (a))": (a) is $\etab$; the centreline is
  in tab:apost (and at |y/D| = 0 of panel (c)). Recommended: "(\autoref{tab:apost})".
- 391 "shown in \autoref{fig:planes} (b) and (c) by the dashed lines": fig_overview_planes.png has no panel letters; the dashed
  control volume appears in the columns x/D = 4 and 10. Recommended: "shown by the dashed lines at $x/D$ of 4 and 10 in
  \autoref{fig:planes}", or add panel letters to the figure.
- 345 "for the DNS (grey) and LES (yellow)": the LES gamma curve is orange (#E69F00, dash-dot) in the file; the DNS curve is grey dashed.

### 1.17 "agree with the low FST experimental values over $x/D$ of 2-4" (line 339)
- fig_eta_x (a): between x/D 2.4 and 4 the DNS and LES lie above the low-FST experiment (DNS ~0.38 at 2.5 against ~0.355).
- Data (`aposteriori_table.txt`): 193M against experiment 0.268 / 0.270 (4-10), 0.218 / 0.223 (10-20), 0.237 / 0.241 (4-20): within
  0.005 over x/D 4-20; 20M LES within 0.011.
- Recommended: "... $\etab$ agree with the low FST experimental values within 0.011 over $x/D$ of 4-20."

### 1.18 Blowing ratio of the 193M DNS: 1.520 or 1.527 (Table 1 line 265; lines 247, 336)
- Table 1 and 336: 1.520. `convergence_b006_b010.txt` 1(i): Table 1 definition (median mass flow over diffuser sections s/D -3.0 to
  -0.8): 1.5197 (b010). Second definition (coolant-face monitor over the batch window): 1.5273. The same file, section 3, still lists
  "Table 1 1.521" (older rounding). `qcr_meanflow_check.txt`, `meff_split_runs.txt` (via convergence.md) and `aposteriori_table.txt`
  flag 5 use 1.527.
- Both values are valid under their definitions. With 1.520 the RANS 50M excess is 4.7 % (1.592/1.520); with 1.527 it is 4.3 %.
- Recommended: add to the caption of tab:rungs "$\BR$: median over the diffuser sections"; keep 4.7 % with 1.520.

### 1.19 Coolant flow rate and units of the fluxes (lines 392, 406)
- 392: "in both the 193M DNS and 50M RANS the coolant flow rate stays constant at $\sim5.7gs^{-1}$". Data: 193M hole mass flow
  5.568 g s^-1 (diffuser sections) or 5.596 g s^-1 (monitor); RANS 50M 1.592/1.520 x 5.568 = 5.83 g s^-1. The two differ by 4.7 % (line
  336), so one value for both conflicts with line 336. Constancy over x/D 4-20: not verified (no table).
- Recommended: "... the coolant flow rate stays constant, at $5.6\,g\,s^{-1}$ in the 193M DNS and $5.8\,g\,s^{-1}$ in the 50M RANS."
- 406: "the net flux per unit length at $x/D = 5$ between the wall and $z/D=2$ being $2gs^{-1}$ outward": a flux per unit length has
  units g s^-1 m^-1 (fig:budget axes, tab:fluxterms). The value is not in any table (not verified).

### 1.20 Mesh name in the Methods (line 244)
- "RANS 5M and RANS 50M, 320M LES, 50M ILES ...": Table 1 and all other text: 20M LES. Recommended: "20M LES".

### 1.21 Buffer zone position (line 250)
- 250: "Due to the 3DNS simulations having a buffer zone beyond $x/D=20$". fig_config_regions.pdf (a): outlet buffer x/D 22.1-25; far
  film to 22.1. Recommended: "No data are reported beyond $x/D=20$, ahead of the outlet buffer zone that starts at $x/D=22.1$."

### 1.22 Source of the experimental effectiveness (lines 339, 508; also 185, 247)
- 339: "The experimental values, taken from \citea{schroeder2016b}" (bib title: "Thermal Field Measurements for a Shaped Hole at Low
  and High Freestream Turbulence Intensity"). tab:apost line 508: "Experiment, low FST~\cite{schroeder2014}" (bib title "Adiabatic
  Effectiveness Measurements for a Baseline Shaped Film Cooling Hole"). Lines 185 and 247 attribute the database and the effectiveness
  peak to schroeder2014. The same data are attributed to two sources. One source per dataset is recommended; which one is the owner's call.

### 1.23 "the $44\,\%$ recovery in the run with both is due to the heat flux" (line 543)
- Data: heat flux alone (C) 72.5 %; stresses alone (A) -30.0 %; both (B) 44.5 %. 72.5 - 30.0 = 42.5, close to 44.5, but runs A and B are
  at BR 1.420 and 1.416 (11 % low) with a changed approach layer (Re_theta 224 at x/D -2, flag 6), so the shares are not on the same
  operating point. The sentence states an additive attribution that no run isolates.
- Recommended: "The stresses on their own give a share of $-30\,\%$; with the heat flux added the share is $44\,\%$, against $72\,\%$
  for the heat flux alone at the blowing ratio of the base."

### 1.24 HF.1 and GGDH rows are at a different blowing ratio (tab:apost lines 503-504; fig:apost; line 525)
- `aposteriori_table.txt`: hf1_5M and ggdh_5M are RANS 5M runs at BR 1.500; the 50M base is at BR 1.5925; the RANS 5M of Table 1 is at
  1.591. The generalisation sweep (Section 4.3.5) uses BR-tuned 5M runs at BR_act 1.500. Neither tab:apost nor line 522-525 states the
  BR of these two rows. Recommended footnote in tab:apost: "RANS 5M at $\BR=1.500$".

### 1.25 Placeholder sentence on the CRVP (line 371) is internally inconsistent
- "By $x/D\geq15$ the CRVP strengths between the simulations are within X % of each other but the fractional difference remain high":
  a percentage difference is a fractional difference. Data (fig:budget (a)): RANS/193M 1.47 at x/D 4, 1.09 at 15, 1.16 at 20; absolute
  difference 0.0053 (15) and 0.0067 (20) in Gamma/(U_inf D); RANS/LES 1.22 (15), 1.31 (20).
- Recommended: "Initially the RANS core circulation is 1.5 times that of the 193M DNS, with the difference reducing with streamwise
  distance to 1.1 times at $x/D=15$ and 1.2 times at $x/D=20$, where it is 1.3 times that of the LES."

### 1.26 Lateral diffusivity statements and fig:latdiff caption (line 412, 417)
- 412 "At the edges of the film $y/D\geq \pm 1.5$": the plotted class is flanks |y/D| >= 1.5 AND z/D >= 0.3, LSQ estimator, 2 D bins
  (`spanwise_diffusivity_table.txt` D). DNS 3.64 (x/D 4-6) to 1.71 (18-20): "~3.6 to ~1.7" confirmed. "over the entire film ~1":
  class z/D >= 0.3, 0.93-1.09: confirmed for LSQ; the LOG estimator gives 1.34-1.37 for the same class.
- The figure also draws the 50M ILES (between LES and DNS near the hole: 2.91 against 2.74 and 3.64 at x/D 4-6); neither caption nor
  text names it. The ILES trend supports the resolution argument of 412 and could be cited.
- Recommended caption: "... on the film flanks, $|y/D|\geq1.5$, $z/D\geq0.3$, in bins of $2D$; bands: jackknife standard error."

### 1.27 LES "close" in the coolant budget (Conclusion 1, line 561)
- LES turbulent vertical flux 1.07-1.19 of the 193M (x/D 4-20) and lateral fluxes within 0.85-1.0: close. LES mean vertical flux
  0.92 (x/D 4), 0.39 (10), -1.05 (20) of the 193M (`coolant_budget_les_table.txt`); small in absolute terms (0.94 against 2.40
  g s^-1 m^-1 at x/D 10) but not within a stated tolerance. C1 to state "close in the turbulent flux" or give the tolerance.

### 1.28 Conclusion 1 placeholder (line 561)
- 20M LES against 193M: 2.2 % over x/D 4-20, 1.5 % (4-10), 2.7 % (10-20); 50M ILES +0.9 %, 100M DNS +1.1 % (4-20) (N1a). "to within 3 %"
  covers all scale-resolving runs and windows. The experiment is 0.9-2.3 % above the 193M.

### 1.29 Pr_t 0.9 "too high across $x/D$ 4-20" (line 462)
- Drawn area of the map with Pr_t < 0.9: 93 % (x/D 4-20, z/D 0-2); the wall layer of the 193M has Pr_t 1.00 at z+ 13.4 and 0.88-0.89
  at z+ 27-30 (x/D 10-20) (`prt_span_method_fig8.txt`). Recommended: "is too high over $93\,\%$ of the drawn area".

---

## 2. Repeated quantities

| Quantity | Line | Value in text | Region / definition in text | Data value (source) | Status |
|---|---|---|---|---|---|
| RANS deficit in $\etab$ | 122 | 21 % | "over the domain" | 27.7 % over 4-20 (aposteriori) | conflict (1.2) |
| | 339 | 21 % / 33 % | x/D 4-10 / 10-20 | 20.5 % / 33.0 % | ok |
| | 563 (C2) | "too low" | -- | -- | ok |
| Scale-resolving vs reference | 122 | within 0.006 | span-averaged | max 0.0059 (LES, 10-20) | ok |
| | 561 (C1) | X % | -- | 2.7 % max | placeholder (1.28) |
| BR 193M DNS | 265, 336 | 1.520 | Table 1 | 1.5197 diffuser sections; 1.527 monitor | definition (1.18) |
| BR RANS 50M | 262, 336 | 1.592 | | 1.5919 / 1.5925 | ok |
| BR range | 247 | 1.498-1.592 | Table 1 | same | ok |
| Extra coolant RANS | 336 | 4.7 % | vs 193M | 4.7 % (1.520), 4.3 % (1.527) | ok with 1.520 |
| BR runs A, B | 481, 543 | 1.416 / 1.420; 11 % below | | 1.4161 / 1.4198; 11.1 % / 10.8 % | ok |
| Coolant flow | 392 | ~5.7 g s^-1 both runs | z/D <= 2, x/D 4-20 | 5.57 (193M), 5.83 (RANS) | conflict (1.19) |
| mu ratio below z_x | 51-52, 122 | 0.55-0.67 | near wall | 0.555-0.661 stations; 0.565-0.683 slabs | range mixes routes (1.9) |
| | 433 | ~0.6 | x/D 4-20 | 0.582 | ok |
| | 569 (C5) | ~0.6 | | 0.582 | ok |
| L_eff ratio below z_x | 53, 433 | 0.43-0.50 / ~0.47 | | 0.435-0.494 stations; 0.468 mean | ok |
| k^1/2 ratio below z_x | 433 | X | | 0.593 | placeholder |
| 1/cos ratio | 54-55, 433 | 2.5 to 1.7 | near hole to x/D 20 | 2.44 (x/D 5), 1.73 (20) | ok |
| mu ratio above z_x | 433 | 6 % higher | | 1.056 | ok |
| L, k^1/2 above | 433 | 0.80, 1.13 | | 0.800, 1.130 | ok |
| LES mu below z_x | 433 | within 10 % | | 0.978-1.091 | ok (not in figure) |
| z_x | 352 | 0.59 to 0.94 | x/D 4 to 20 | 0.59, 0.94 | ok |
| Pr_t ratio above z_x | 462 | 1.33 | mean | 1.333 | ok |
| Pr_t ratio below z_x | 462 | X | | 1.56 (same estimator) / 3.92 (flux sums) | placeholder (1.10) |
| Pr_t ratio dashed region | 462 | ~5 | | 7.24 | conflict (1.10) |
| Regional Pr_t 193M | 122 | ~0.3 | "in the film" | 0.319 (4-20) | not in Results (1.10) |
| | 465 | 0.24 / 0.43 | 4-10 / 10-20, z/D>=0.3 | 0.241 / 0.431 | ok |
| | 571 (C6) | 0.14-0.43 | | 0.12 (region A) - 0.43 | conflict (1.10) |
| Pr_t in RANS | 196, 400, 462 | 0.9 | | 0.9 | ok |
| alpha_y/alpha_z | 412 | 3.6 to 1.7 | flanks | 3.64 (4-6) to 1.71 (18-20) | ok |
| | 412 | ~1 | whole film | 0.93-1.09 (LSQ) | ok, estimator |
| Film width | 327 | 33 % narrower | plate maps, "on average" | plate half width 0.90/0.56/0.47; no 33 % | conflict (1.14) |
| | 409 | 0.75 | x/D 20 | 0.750 (cross-plane theta) | ok, definition |
| Up-wash / inward | 409 | 1.66 / 1.89 | x/D 10 | 1.656 / 1.886 | ok |
| J_y^m RANS/DNS | 406 | 1.56 | x/D 10 | 1.564 | ok |
| J_y^t RANS/DNS | 406 | X; 0.7; match ~17.5 | initially; x/D 10 | 0.29 (x/D 4); 0.70; 17.5 | ok, placeholder |
| J_w^t RANS/DNS | 403 | X, 0.45, X | x/D 4, 10, 20 | 0.37, 0.45, 0.58 (budget table); 0.40, 0.44, 0.58 (inclined surface) | placeholder |
| Onset J_w^t > J_w^m | 403 | x/D 4 | DNS and LES | 193M 4.50 (4.25 inclined); LES 4.00 | conflict (1.7) |
| | 565 (C3) | x/D > 4.5 | DNS | 4.50 | ok |
| CRVP RANS/193M | 371 | X | initially | 1.47 (x/D 4) | placeholder (1.25) |
| HV legs RANS | 327 / 371 | not visible by 10 / undetectable past 4.1 | | detected at x/D 4 only | ok |
| QCR mean flux | 555 | -13 %, 19 % of gap | x/D 4-20 | -13.2 %, 0.19 | ok |
| x/D thresholds | 403, 565 | 4, 4.5 | | see above | conflict (1.7) |
| | 352, 371, 412 etc. | 10, 20 | windows | 4-10, 10-20 | ok |
| | 406 | 17.5 | J_y^t match | 17.50 (N10) | ok |
| | 472, 494 | 7.5, 3 | Pr_t regions | x/D < 7.5; tanh at 2.75, 0.401 at 3 | ok |
| Recovered shares | 475, tab | 41-58, 51, 43, 28 | x/D 4-20, two windows | 40.7, 51.2, 57.9, 43.4, 28.1 | ok |
| | 525, 540, 543 | 72, 81, 110, -30, 44 | | 72.5, 80.5, 110.3, -30.0, 44.5 | ok |
| | 506 | 92 | LES | 92.2 | ok |
| Pr_t 0.4 centreline | 475 | 9 % | x/D 20 | 0.423 vs 0.387 = 9.3 % | ok |
| QCR+0.4 vs DNS | 540 | 0.212 vs 0.218 | x/D 10-20 | same | ok |
| HF.1 / GGDH mid-pitch | 525 | 0.013 / 0.009 vs 0.024 | x/D 20 | same | ok |
| Generalisation MAE | 552, 555 | 40, 28, 23, 19, 18 % | across BR | 40.3, 28.3, 23.1, 18.5, 17.5 | ok (definition unstated) |
| Re_theta | 231 | ~140 inlet, ~180 hole | Blasius | not in tables; run B 224 at x/D -2 | not verified |
| Tu | 231 | 5.5 %, 0.43D | inlet | not in tables | not verified |
| Tu experiment | 339 | 0.5 %, 13.2 % | low / high FST | 0.5 %, 13.2 % (N2) | ok |
| Tu sweep experiment | -- | not stated | | 5.4-5.6 % (BR != 1.5), 0.5 % (BR 1.5) | missing (1.6f) |
| Resolution shares | 292 | see 1.12 | | figure npz agrees; resolution_table disagrees | two sources (1.12) |
| Median Delta/eta film 193M | 292 | 0.8 | | 0.80 | ok |
| Convergence 6 vs 10 FT | 244 | BR 0.07 %, etab 0.36 % | x/D 4-20 | 0.073 %, 0.355 % | ok |
| RANS 5M vs 50M | 244 | BR 0.06 %, etab 0.1 % | 4-20 | 0.063 %, 0.13 % | ok (rounded) |
| Residuals | 244 | 10^-6 | all | max normalised 1.2e-4 to 7.5e-4 | conflict (1.13) |
| y+ | 260-265 | 0.57, 0.66, 0.55, 0.66, 0.66, 0.65 | x/D 4-20 | same (convention B for STAR) | ok |
| Averaging | 244, 261-265 | 6 / 10 TF | | 6.000 / 10.000 FT | ok |
| rho_inf | 231 | 0.9003 kg m^-3 | inlet | BR normalisation 3.664e-3 kg s^-1 implies 0.9003; prt_region_check uses 0.88918 | two values, different stations (Section 5) |
| U_inf | 231 | 86.28 m s^-1 | | 86.2812 | ok |
| T0,c | 247 | 199 K | | 199.0 K | ok |

---

## 3. Figure and table references

| Line | Reference | Matches? | Note |
|---|---|---|---|
| 223-225 | fig:config caption | yes | 8 regions as drawn; buffer starts at x/D 22.1 (conflicts with 250, item 1.21) |
| 228, 250 | fig:config | yes | |
| 254 | tab:rungs caption | yes | BR definition not stated (1.18) |
| 244, 247, 272, 280 | tab:rungs | yes | "320M LES" in 244 (1.20) |
| 292 | fig:resolution (a)(b)(c) | yes | text equals figure data; resolution_table.txt differs (1.12) |
| 304-306 | fig:overview caption | yes | the bwr colour bar sits under the plate maps (right column), which are coloured by eta (jet); the bar belongs to the planes of the 3D views. Reader may read it as the map scale |
| 327 | fig:overview | partly | surface eta shown; "33 % narrower" not reproduced (1.14) |
| 327 | fig:planes | yes | "streamwise circulation ($\omega_x$)": the quantity drawn is streamwise vorticity |
| 339 | fig:etax (a), (b), (c), (d) | yes | at x/D 2.4-4 the RANS at y/D +-1.5 lies above the low-FST experiment (0.152 against 0.137 at x/D 4); "below the experiment" holds from x/D ~4.5 |
| 342 | fig:etalat | yes | values 0.25 / 0.137 at y/D +-1.5, x/D 4: 0.249 / 0.137 |
| 345 | fig:etax (c) | no | mid-pitch and gamma are panel (d); LES colour orange not yellow (1.16) |
| 352 | fig:meff (a), (b) | yes | |
| 364-367 | fig:budget caption | yes | panels match file |
| 371 | fig:budget (a) | yes | definition of Gamma not stated in caption or text (Section 5) |
| 374, 400 | tab:fluxterms | yes | |
| 391 | fig:planes (b), (c) | no | no panel letters in file (1.16) |
| 403 | fig:budget (b), (c) | yes | dashed = turbulent, solid = mean as stated; swap * green, # pink |
| 406 | fig:budget (d) | yes | |
| 409 | fig:budget (a) | yes, under its definition | (1.3) |
| 412 | fig:latdiff | yes | 50M ILES drawn but not named; class definition missing in caption (1.26) |
| 430, 433 | fig:meffsplit (a), (b) | text yes, caption no | caption describes three panels and the LES (1.15) |
| 455-456 | fig:prtmap caption | yes | dashed = ratio >= 3 not stated |
| 462 | fig:prtmap (a) | yes | "~5" (1.10) |
| 469, 475 | tab:apost | yes | all cells match aposteriori_table.txt (gap-filled NEW columns), see below |
| 475 | fig:apost (a) | no | centreline not in (a) (1.16) |
| 475 | fig:apost (c) light blue dashed | yes | Pr_t 0.4 is light blue dashed |
| 495 | tab:apost gamma = 1 row | not referred to | subsection commented out (1.5) |
| 498 | tab:apost "QCR, Pr_t 0.4 near the hole" row | not referred to | 109 %, not mentioned in the text |
| 493, 494 | tab:apost Pr_t 0.4 near hole / film | yes (475) | |
| 503-504 | tab:apost HF.1, GGDH | yes (525) | BR 1.500, 5M, not stated (1.24) |
| 508 | tab:apost experiment | yes | cited to schroeder2014; text 339 cites schroeder2016b (1.22) |
| 517-518 | fig:apost caption | yes | panels (a) etab, (b) mid-pitch, (c) lateral profile x/D 10-20 as drawn |
| 525 | fig:apost (b), (c) | yes | resolved heat flux in the film rises at mid-pitch |
| 540 | fig:apost (a), (b), (c) | yes | QCR + Pr_t 0.4 above the DNS near the hole in (a) |
| 532-533 | fig:general caption | yes | open markers at BR 3 for base and Pr_t 0.4 near hole as in the table flags; experiment Tu mix not stated (1.6f) |
| 549, 552 | fig:general (a) | yes | |

tab:apost cell check against `aposteriori_table.txt` (NEW, gap-filled columns: rec(4-20), cl20, mp20, etab10-20): all 76 numerical
cells match after rounding (QCR 80.5 % printed as 81 %; resolved heat flux 72.5 % as 72 %; stresses and heat flux 44.5 % as 44 %;
rounding is not uniform half-up but within 0.5 point). Footnote a values 1.416 / 1.420 match.

Equations: eq:factors and eq:logsplit are not referred to by \autoref; eq:count is referred to in the caption of tab:rungs only.
All 13 figures and 3 tables are referred to in the text at least once.

---

## 4. Causal statements

| Line | Statement | Test that isolates it? | Recommendation |
|---|---|---|---|
| 292 | diffuser worst resolved "caused by the local flow separation" | no; separation is located, not tested as cause of mesh share | "where the flow separates" |
| 336 | 4.7 % more coolant "due to the formation of two separation lobes" ... "so the RANS is able to recover more pressure" | no; lobe areas not in any data table (not verified) | "consistent with"; or cite the data |
| 336 | lobes oscillate at St 0.27 "which causes the BR to oscillate too with a lag" | not verified | "with which the BR oscillates, with a lag" |
| 339 | "The BR sets the adiabatic wall effectiveness" | no | delete or "$\etab$ depends on $\BR$" |
| 342 | match in etab "explains"/compensation of profile | supported by eta_lateral bands (descriptive) | keep |
| 342 | "pitch wise differences ... can be accounted for by the difference in initial boundary layer state" | no; no run with a turbulent approach layer | "are likely due to" |
| 345 | mid-pitch rise "follows the state of the mid-pitch boundary layer transitioning" | correlation only (gamma and eta rise together) | "coincides with" |
| 348 | spread "is governed by the instantaneous motion of turbulent eddies" | budget shows J_w^t > J_w^m from x/D 4.5 (supported for the vertical flux) | keep for x/D > 4.5 |
| 412 | lower LES alpha_y/alpha_z near the hole "is an effect of resolution" | partial: 50M ILES lies between LES and DNS (2.91 / 2.74 / 3.64 at x/D 4-6); fluctuation/correlation claim not in any table | "is likely an effect of resolution, as the 50M ILES lies between the 20M LES and the 193M DNS" |
| 433 | RANS deficit "carried by its short length scale ... and its total amount of turbulent kinetic energy" | exact split (identity), isolates the terms | keep |
| 433 | "offset in this way by coincidence not by design" | interpretation | keep as interpretation, or "the offset is not part of the model" |
| 433 | Boussinesq "holds stronger" away from the wall | measured cos 0.77-0.83 above z_x against 0.50 below | keep |
| 443 | "misalignment of the DNS below z_x is caused by the wall" | no isolating test; data show the low-cos layer in all spanwise classes incl. mid-pitch without a vortex pair (`dns_misalignment_check.txt` 4.4: "Not established ... that the vortex pair has no effect") | "is consistent with the wall: it is present at mid-pitch, where there is no vortex pair, as well as under the film" |
| 443 | "The Boussinesq assumption is unable to model this anisotropy so fails in this region" | by construction (cos = 1) | keep |
| 446 | short length "means that the RANS dissipates its turbulence too quickly" | not tested; the SST limiter is active in 14 % (recomputed) to 32 % (actual) of the volume below z_x (`sst_limiter_check.txt`) and also shortens mu_t/(rho k^1/2); not mentioned | add the limiter as a second candidate, with its share |
| 446 | transition model "A possible cause" | hedged; the gamma = 1 split was not possible (`meff_split_runs.txt`) | keep hedged |
| 446 | "This cannot be the only cause, as the deficit is also present under the jet core, where the layer of the RANS is already turbulent" | not verified (no RANS gamma under the core in the tables) | "is likely not the only cause" |
| 465 | LES reproduces Pr_t "because it resolves the eddies" | inference | "as it resolves" acceptable |
| 475 | "Most of the effect of a lower Pr_t is therefore set near the hole" | yes: 43 % near hole, 28 % film only, 51 % whole | keep |
| 525 | spread "likely causes" | hedged | keep; source = 50M ILES (1.1) |
| 525 | "The mean flow ... is unchanged in both runs, so the heat flux in the film alone restores the shape" | the run isolates the heat-flux input; "mean flow unchanged" not verified (BR 1.5868 for C, 1.5923 for P2 against 1.5925) | "Only the heat flux is changed in these runs, so the heat flux in the film restores the shape of the film" |
| 540 | QCR "acts purely via the mean flow" | yes for mu_eff: QCR mu ratio below z_x 0.585 against 0.582 base; above z_x 1.000 against 1.056 | keep below z_x; "almost no effect" above |
| 543 | low centreline "not just due to closure" | hedged, BR 11 % low | keep |
| 543 | "44 % recovery ... is due to the heat flux" | no (1.23) | rewrite (1.23) |
| 549 | mid-pitch "likely due to the difference in approach boundary layer" | contradicted for the RANS-DNS gap (1.5) | rewrite (1.5) |
| 552 | GGDH error "lies mainly away from the centreline" | supported: centreline 0.84-1.21 of exp from BR 1.0, etab 54 % low at BR 3 | keep |
| 555 | QCR "keeps more coolant at the wall by weakening the CRVP" | J_w^m -13 % tested; CRVP weaker only over x/D 4-10 (main-sign circulation 0.093 vs 0.111); over 10-20 circulation 0.090 vs 0.073 and peak 1.57 times base | "by weakening the CRVP near the hole ($x/D<10$)" |
| 555 | "The corrections works best because its two parts correct different errors" | partial (each part run separately at BR 1.5) | "The combination likely works as its two parts correct different errors" |
| 555 | "which is why the mid-pitch coolant is not improved" | contradicted by the model form (1.4) | rewrite (1.4) |
| 567 (C4) | "due to, in equal amounts, a much stronger CRVP and the inability of the coolant to spread" | swap test isolates the two for J_w only, equal at x/D 10 only (1.8) | state the x/D ranges |
| 569 (C5) | "sue to a shorter length scale" | exact split; omits k (1.9) | name both |
| 122 | eddy viscosity low "due to a shorter eddy length-scale" | same | name both |

---

## 5. Definitions and methods

| Item | Where used | Defined? | Data definition | Note |
|---|---|---|---|---|
| Centreline | 339, 472-475, tab:apost | 339 "$y/D=0$" | \|y/D\| < 0.1, 0.1 D x bins; station x/D 20 = bins 19.5-20.0 | state the band and station window once |
| Mid-pitch | 339, tab:apost | 339 "$y/D=\pm3$" | \|\|y/D\| - 2.91\| < 0.1 (aposteriori, generalisability); \|y/D\| 2.8-3.0 (eta_lateral); STAR tables +-0.15 | "y/D = +-3" differs from the data band centred at 2.91 |
| Recovery | 469, tab:apost | 469 "share of the gap ... over x/D 4-20" | 1 - sum over windows 4-10 and 10-20 of (193M - run) / same for base | the two-window sum is not stated; single window 4-20 gives 48.6 % for Pr_t 0.4 instead of 51.2 % |
| Generalisation error | 552, 555 | "mean absolute error" | sum \|model - exp\| / sum exp (reproduces text) | not stated; per-BR mean changes the HF.1/QCR order (1.6d) |
| Film width | 327, 409 | no | plate-eta half width (eta_lateral) or cross-plane theta half width (mean_features) | (1.14) |
| Intermittency gamma | 345, fig:etax | "following \citea{dellacasagrande2023}" | detector: high-pass spanwise stress with Otsu threshold (project rule); band \|y/D\| 2.81-3.0 at z/D 0.1 | detector, threshold and plane not stated; the RANS gamma (model variable, tab:apost row) is a different quantity |
| alpha_y / alpha_z | 412, fig:latdiff | "ratio of lateral to wall normal diffusivity" | alpha_y = -{v"T"}/(dT/dy), alpha_z likewise; LSQ ratio of volume sums; class flank \|y/D\| >= 1.5, z/D >= 0.3 | estimator and class not stated; LOG estimator gives 1.3-1.5 for "whole film" instead of ~1 |
| Regional Pr_t | 465 | yes, "best fit over the region" | (sum A/sum B)/(sum C/sum E), masked mesh-bin sums, z/D >= 0.3 | consistent |
| Pr_t map ratio | 462, fig:prtmap | partly | ratio of w-weighted Pr_t sums; cells with Pr_t <= 0 or z+ < 11 dropped | z+ >= 11 mask and Pr_t > 0 rule not stated; caption "grey: masked" |
| Dashed region | 462, fig:prtmap | "high-ratio region" | connected cells with ratio >= 3 containing the maximum | threshold not stated |
| Strain mask | 250 | yes | \|S*\|D/U_inf > 0.05 of the 193M | consistent |
| z_x | 352 | yes | first point where RANS and DNS eddy viscosity are equal | consistent; one line for all runs stated |
| CRVP circulation | 371, fig:budget (a) | no | Gamma inside 0.2 of the local peak of omega_x, fine planes, mean of two sides | needed because a second definition gives the opposite sign of the difference (1.3) |
| HV legs | 327, 371 | named | WV pick, opposite sign 0.3-1.6 D outboard, closed 0.5-of-peak contour | "undetectable" means below the pick, state once |
| "initially" | 371, 406, 412 | no | x/D 4 station (budget) or 4-6 bin (diffusivity) | state x/D |
| Swap terms * and # | 384-385, 400, 403 | yes | # = (rho w)_RANS c_DNS, * = (rho w)_DNS c_RANS | consistent with data J[R,193], J[193,R] |
| J_w, J_y | 395-399 | yes, "per unit length" | g s^-1 m^-1, per metre of x, one pitch | line 406 "2 g s^-1" lacks m^-1 (1.19); line 392 "5.7 g s^-1" is a total flow and correct in units |
| Control volume sides | 391, eq. Jy | y/D = +-0.5 | +-0.5 D, wall to z_x | consistent |
| c (coolant) | 392 | yes | (h0,inf - h0)/(h0,inf - h0,c) | "$\Delta h_0=h_{0,\infty} h_{0,c}$" lacks the minus sign (formula error) |
| Recovered "eta deficit" vs "etab deficit" | 525 | "of the $\eta$ deficit" | etab | wording only |
| BR | 233, tab:rungs | Eq. br | 193M: median over diffuser sections; monitor gives 1.527 | (1.18) |
| rho_inf | 231 | 0.9003 kg m^-3 | BR normalisation 3.664e-3 kg s^-1 = 0.9003 x 86.28 x pi(7.75 mm)^2/4 (consistent); `prt_region_check.txt` normalises with 0.88918 kg m^-3 | different reference stations; no conflict in the paper, but the Pr_t-region normalisation uses another density |
| Mesh resolution eta mapping | 288-289 | "One eta field is used for all meshes" | two mappings in the data (1.12) | state the mapping |
| Experiment, low/high FST | 339 | Tu 0.5 %, 13.2 % | same (N2) | consistent |
| Experiment, sweep | 549 | not stated | Tu 5.4-5.6 % except BR 1.5 (0.5 %) | (1.6f) |
| Experiment approach layer | 345 | "trip upstream" | tripped, turbulent (N2) | consistent |
| y+ convention | tab:rungs | "mean wall y+" | 3DNS first node; STAR cell height 2 z_c (same 40 um) | convention not stated; STAR centroid gives 0.27-0.29 |
| theta | nomenclature 153 | two meanings | momentum thickness and stress-strain angle | not a factual conflict |
| QCR "no component along the strain" | 443, 540 | stated | QCR cos theta 0.86 below z_x; mu_eff unchanged (0.585 vs 0.582) | consistent below z_x |
| Turbulence onset "laminar approach layer held by gamma-Re_theta" | 207 | yes | RANS mid-pitch model gamma 0.020 at z/D 0.1 | consistent |

---

## 6. Aims, Abstract and Conclusions

### Aims (lines 211-216)
| Aim | Answer in Results | Answer in Conclusions | Gap |
|---|---|---|---|
| 1. Resolution of each mesh, validation against 193M DNS and experiment, minimum resolution | 292 (shares), 339-345 (etab and profiles; 20M LES within 0.006) | C1 (20M LES upwards), C2 (RANS 5M = 50M) | The minimum resolution is not stated as such; 100M DNS and 50M ILES agreement (1.1 %, 0.9 % over 4-20) is not given in the Results text; resolution data source unresolved (1.12) |
| 2. Budget RANS 50M against 193M, wall-normal and lateral, mean and turbulent | 371-409 | C3, C4 | C4 "inwards" not separated by a test (1.8) |
| 3. Turbulent heat flux of RANS and LES through mu_t and Pr_t | 412-465 | C5, C6 | C5 omits k; C6 range (1.9, 1.10) |
| 4. Test corrections; generalisation to other BR | 469-555 | C7 (BR 1.5 only) | Generalisation across BR absent from the Conclusions; resolved heat flux and imposed stresses absent |

### Abstract, item by item (lines 119-122)
| Statement | Supported by Results? | Fact it must agree with |
|---|---|---|
| RANS "known to give a film that is too narrow with an elevated centreline" | intro 182 (cited) | -- |
| 7-7-7 at DR and BR 1.5, laminar approach, SST + gamma-Re_theta | yes | BR 1.498-1.592 achieved |
| mesh family 5-193M; reference 193M DNS | yes | |
| scale-resolving from 20M within 0.006 | yes | max 0.0059 (LES, 10-20) |
| RANS "21 % lower over the domain" | no | 28 % over 4-20; 21 % over 4-10; 33 % over 10-20 (1.2) |
| turbulence carries more coolant away from the wall than the mean flow in the reference | yes, x/D > 4.5 | onset 4.50 (193M) |
| near-wall eddy viscosity 0.55-0.67 "due to a shorter eddy length-scale" | partly | mean 0.58, stations 0.56-0.66; length 0.47 and k^1/2 0.59 both contribute; alignment offsets 58 % of the length term |
| Pr_t of the reference in the film ~0.3 | value exists (0.319, 4-20) but not in Results | Results give 0.24 / 0.43 |
| "highly anisotropic" | yes | alpha_y/alpha_z 3.6 to 1.7 on the flanks; ~1 over the film |
| simple Pr_t correction matches centreline but not spread | yes | Pr_t 0.4: centreline 9 % high at x/D 20, mid-pitch 0.010 vs 0.024 |
| Not in Abstract | -- | QCR + Pr_t 0.4 result (110 %, etab 10-20 0.212 vs 0.218); resolved heat flux in the film restores the film shape; generalisation across BR |

### Conclusions, item by item (lines 561-573)
| Item | Supported? | Facts it must agree with |
|---|---|---|
| C1 | yes, placeholder | within 2.7 % (all windows, all scale-resolving runs); experiment 0.9-2.3 % above 193M; LES mean vertical flux not close in relative terms (1.27) |
| C2 | yes | 5M vs 50M: BR 0.06 %, etab 0.13 %; "mesh independent above 5M" rests on two meshes |
| C3 | yes | 193M onset x/D 4.50 (4.25 inclined surface); text 403 says 4 (1.7) |
| C4 | partly | equal shares at x/D 10 only; inward not swap-tested; CRVP "much stronger" only near the hole and only under the core-circulation definition (1.3, 1.8) |
| C5 | partly | alignment offsets 58 % of the length term (not "slightly"); k^1/2 0.59 omitted; above z_x mu ratio 1.06 |
| C6 | partly | 0.24-0.43 regional (0.12 in the dashed region); anisotropy at the edges supported |
| C7 | partly | QCR weakens the main-sign circulation over x/D 4-10 only; lower Pr_t raises lateral diffusivity, the ratio alpha_y/alpha_z is what stays 1 (1.4) |

### Results present in the Results but absent from the Conclusions
1. Resolved heat flux in the film restores the film shape (59 % recovery, centreline within 0.03 at x/D 5, 10, 20, mid-pitch rising to 0.031).
2. Resolved heat flux in the whole domain over-spreads (72 %, centreline 0.339, mid-pitch 0.037).
3. Resolved stresses alone worsen the prediction (-30 %) and lower BR by 11 %.
4. Generalisation across BR 0.5-3.0 (errors 18-40 %; no setting restores the mid pitch; mid-pitch 0.006-0.019 against 0.026-0.050).
5. Lower Pr_t: recovery saturates at 41-58 %; most of the effect near the hole.
6. HF.1 and GGDH at BR 1.5 do not restore the mid-pitch coolant.
7. Misalignment of the 193M stress below z_x lies in the normal-stress components; cos 0.64 under the core, 0.33 at mid-pitch.
8. Mid-pitch transition of the DNS/LES layer coincides with the rise of mid-pitch eta from x/D ~10.
9. RANS passes 4.7 % more coolant (diffuser separation lobes).
10. QCR reduces the mean vertical coolant flux by 13 % (19 % of the gap).

---

## 7. Status of the known issues (00_known_issues.md, section B)

| # | Item | Status | Evidence |
|---|---|---|---|
| 1 | Baseline centreline at BR 0.5 | confirmed | 0.3706 / 0.1514 = 2.45; BR 3: 0.1698 / 0.3626 = 0.47 (generalisability_table.txt) |
| 2 | Pr_t 0.4 mid-pitch "by ~23 %" | confirmed | mean 0.23 of experiment, range 0.17-0.29 |
| 3 | Heat flux and stresses "of the DNS" | confirmed | aposteriori_table.txt runs A, B, C, P2 and Flag 1; substitution_c50b/README.md: C50b b006 on the shared mesh (1.1) |
| 4 | "Stronger CRVP" | corrected | holds for fig:budget (a) (core circulation, contour 0.2 of peak: 1.09-1.47) and peak vorticity; fails for half-pitch main-sign circulation (0.087 vs 0.106). Core position: two tables disagree (mean_features 0.56-0.69 vs 0.58-0.63; qcr check 0.60 vs 0.98). Up-wash 1.66 and inward 1.89 at x/D 10 confirmed (mean_features 1.656, 1.886) |
| 5 | QCR "weakening the CRVP" | confirmed | 0.093 vs 0.111 (4-10), DNS 0.115; 10-20 0.090 vs 0.073; peak 10-20 1.57 times base |
| 6 | Abstract | confirmed / corrected | 21 % wrong for the domain (28 %); 0.55-0.67 mixes routes (stations 0.56-0.66); "~0.3" has a source (0.319 over 4-20, N8) but not in Results; "within 0.006" confirmed per window (0.0040, 0.0059, 0.0052) |
| 7 | C3 4.5 vs 403 "from x/D 4" | confirmed | 193M 4.50 (budget), 4.25 (inclined surface); LES 4.00 |
| 8 | C4 "equal amounts" | confirmed, extended | equal only at x/D 10; velocity effect 13-19 % larger downstream; inward flux has no swap test |
| 9 | C5 "slightly offset" | confirmed | cos term +0.407 vs L -0.702 vs k^1/2 -0.268; factors 2.02, 0.47, 0.59 |
| 10 | C6 "0.14-0.43" | confirmed | no 0.14 in any table; 0.124 region A; 0.24 / 0.43 regional |
| 11 | fig:meffsplit caption | confirmed | file has two RANS-only panels; "LES within 10 %" verified by data (0.978-1.091, mean 1.067) |
| 12 | "320M LES"; BR 1.520 vs 1.527 | corrected | "320M" confirmed; 1.520 = diffuser-section median (b010 1.5197), 1.527 = coolant-face monitor; both valid, state definition |
| 13 | fig:etax (c) for mid-pitch | confirmed | panel (d) |
| 14 | Film width 33 % and 0.75 | corrected | 0.75 confirmed as cross-plane theta half width at x/D 20; 33 % not a width (plate half width 0.90 / 0.56 / 0.47; 32.9 % is mean \|Delta eta\| / plate mean) |
| 15 | x/D 2-4 | confirmed | figure shows DNS above experiment at x/D 2.4-4; agreement over 4-20 within 0.005 |
| 16 | 475 fig:apost (a) for centreline; 9 % | confirmed | 9 %: 0.423 / 0.387 = 1.093 |
| 17 | "best performing" | confirmed | prtloc 43 % < pr03 58 %, pr04 51 %, qcr 81 %; baseline in sweep; Tu 5.4 % / 0.5 % mix |
| 18 | QCR "best" | confirmed | 17.5 % vs 18.5 % (text definition); per-BR mean 19.8 % vs 18.2 %; centreline 11 % vs 15 % |
| 19 | Mid-pitch gap | confirmed | 193M 0.024 vs exp 0.035 at BR 1.5; RANS 0.006 (50M), 0.006-0.019 (5M sweep); g1F 3.7 %, mid-pitch 0.005 |
| 20 | gamma = 1 row orphaned | confirmed | lines 545-546 commented out; row 495 unreferenced; also row 498 (QCR, Pr_t 0.4 near the hole) unreferenced |
| 21 | "germinability" | confirmed (typo; left to the language reviewer) | |
| 22 | Missing from Conclusions | confirmed | resolved heat flux in the film; generalisation (Section 6 list) |
| 23 | Title 4.3.5 "and Designs" | confirmed | only BR varied; one hole design |
| 24 | "we can rank" (552), "we can derive" (288) | confirmed (style; left to the language reviewer) | |

---

## 8. Not verified

1. Separation lobes: area ratio 2 at 2D along the metering centreline, St 0.27, BR lag (line 336): no data table.
2. Re_theta ~140 at the inlet and ~180 at the hole; Tu 5.5 % and length scale 0.43D (line 231): not in figures/code/data.
3. Coolant p0 81110 Pa (line 247), mesh scale factors s and cell counts (Table 1), 13 classes, 23 blocks, 5M per-line s 0.2-0.46 (line 280).
4. BR drift below 1 % before averaging (line 244).
5. Constancy of the coolant flow over x/D 4-20 within z/D <= 2 (line 392) and the net outward 2 g s^-1 m^-1 at x/D 5 to z/D 2 (line 406).
6. LES fluctuation levels within 10 % of the DNS at the film edges and the stronger w-T correlation (line 412).
7. RANS layer already turbulent under the jet core (line 446): no RANS intermittency under the core in the tables.
8. Mean flow unchanged in the resolved heat-flux runs (line 525).
9. Lateral turbulent flux of the QCR + Pr_t 0.4 run (lines 555, C7): no table.
10. Which mapping of eta_K is correct for the resolution shares (1.12): the two data sources were not reconciled here.
11. Which core-position table is correct (mean_features_table.txt vs qcr_meanflow_check.txt, 1.3).
12. Claims attributed to the literature (lines 182-207, 446, 465): not judged, per the scope; all 35 cited keys are present in references.bib.
13. Placeholder-dependent statements: line 371 (three X), 403 (two X), 406 (one X), 433 (one X), 462 (one X), 549 and 552 (unfinished
    sentences), 561 (C1 X). Values from the tables are given in items 1.6, 1.9, 1.10, 1.25, 1.28 and Section 2; the X in 371, 403 and 406
    depend on the definitions fixed in Section 5.
