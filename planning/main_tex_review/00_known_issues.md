# Known issues in manuscript/main.tex (commit 10e4fdc), noted before the review

Input for the three review agents. Nothing here has been changed in main.tex. Line numbers refer to commit 10e4fdc.
The owner fixes main.tex; these files only recommend.

## A. Placeholders (X) to be given values

| Line | Text | Known value, if any |
|---|---|---|
| 371 | RANS CRVP strength "\textbf{X} times higher than the 193M DNS" initially | to compute from the data of fig:budget (a) |
| 371 | "within \textbf{X\,\%} of each other" by x/D >= 15 | to compute |
| 371 | RANS "\textbf{X} times stronger than the DNS and \textbf{X} times the LES by x/D = 20" | to compute |
| 403 | J_w^t of the RANS at x/D 4 and 20 relative to the DNS ("\textbf{X,0.45} and \textbf{X}") | to compute; 0.45 at x/D 10 to be confirmed |
| 406 | J_y^t of the RANS "starts initially \textbf{X} times lower" | to compute |
| 433 | "$K^{1/2}$ term is $X$ times smaller" | 0.59 (figures/code/data, eddy-viscosity split, below z_x, x/D 4-20) |
| 462 | Pr_t ratio RANS/DNS "below $z_x$ being $\sim X$" | to compute as the area mean of the map below z_x; region check gives Pr_t 0.124 (dashed region), 0.230 (below z_x outside it), 0.604 (above z_x) in figures/code/data/prt_region_check.txt |
| 561 | Conclusion 1 "to within $X\,\%$" | 20M LES 0.232 against 0.237 over x/D 4-20 = 2 %; 3 % over x/D 10-20 (aposteriori_table.txt) |

Unfinished sentences that also need a value or an ending:
- 549: "All runs give a mid-pitch likely due to the difference in approach boundary layer" (values: 0.006-0.019 at x/D 20, experiment 0.026-0.050).
- 552: "with a mid pitch that is always $\sim18\%$ of." (mean 17 % of the experiment, range 12-22 %).

## B. Statements that do not match the data or another part of the text

1. **Baseline centreline at BR 0.5 (line 552).** Text: 1.5 times the experiment. Data: 0.371 against 0.151 = 2.45 times (145 % high). The 0.5 times at BR 3 is correct (0.47). Source: generalisability_table.txt.
2. **Pr_t = 0.4 mid-pitch (line 552).** "too low ... by ~23 %" reads as 23 % below; it is ~23 % OF the experiment (77 % low).
3. **Heat flux and stresses "of the DNS" imposed (lines 522, 525, 537, 543).** The table source and the test draft say the imposed heat fluxes and stresses are those of the 50M ILES. To verify against the run records before recommending.
4. **"Stronger CRVP" in the RANS (lines 371, 409, 525; conclusion 4).** A check of 4 Dec (figures/code/data/qcr_meanflow_check.txt) gives the circulation of the main-sign vorticity over a half pitch (y/D 0-3, z/D 0-2) LOWER in the RANS than in the 193M DNS: 0.087 against 0.106 over x/D 4-20; 0.073 against 0.100 over x/D 10-20. Peak vorticity is higher (0.165 against 0.130) and the core lies closer to the centreline (|y_c|/D 0.5-0.6 against 1.0). fig:budget (a) uses its own definition of CRVP circulation; the two definitions must be compared and the wording made to fit the definition actually plotted. Up-wash 1.66 times and inward velocity 1.89 times at x/D 10 (line 409) are to be confirmed.
5. **QCR "weakening the CRVP" (line 555; conclusion 7).** Holds near the hole only: circulation 0.093 against 0.111 over x/D 4-10 (and the DNS is 0.115 there, so the QCR moves away from the DNS in circulation). Over x/D 10-20 the QCR peak vorticity is 1.6 times the baseline.
6. **Abstract (line 122).** "21 % lower over the domain": 21 % is the x/D 4-10 value (line 339: 21 % over 4-10, 33 % over 10-20); over x/D 4-20 it is 28 % (0.171 against 0.237). "0.55-0.67" for the near-wall eddy viscosity against "~0.6" (0.58) in the text. "Pr_t ~ 0.3" against 0.24 and 0.43 in the text. "within 0.006": to check per window.
7. **Conclusion 3 (line 565).** "x/D > 4.5"; line 403 says "from x/D = 4".
8. **Conclusion 4 (line 567).** "in equal amounts": line 403 says equal for x/D >= 10 only; for x/D < 10 the lack of spread dominates.
9. **Conclusion 5 (line 569).** "slightly offset": the alignment factor is 2.0 against 0.59 (k^1/2) and 0.47 (length); the low k is a second cause that the item omits.
10. **Conclusion 6 (line 571).** "0.14-0.43": the regional values in the text are 0.24 and 0.43 (line 465); no source for 0.14 is known (the dashed region gives 0.12).
11. **fig:meffsplit caption (line 438).** Describes three panels with the 20M LES; the figure file fig_meff_split_film.pdf is now two panels (a) below and (b) above z_x. Text at 433 says "(a)" below and "(b)" above. "LES within 10 % of the DNS" (line 433) is unverified.
12. **Table tab:rungs and text (lines 244, 261-265).** Text lists "320M LES" (20M LES). 193M DNS BR is 1.520 in the table and line 336; other records give 1.527 (meff_split_runs / qcr_meanflow_check header). RANS 50M BR 1.592 against 1.5925: fine. To verify which is right.
13. **Mid-pitch panel reference (line 345).** "fig:etax (c) shows the DNS/LES eta rising ... to 0.024": mid-pitch is panel (d).
14. **Film width.** Line 327: RANS film "33 % narrower on average"; line 409: RANS width 0.75 of the DNS at x/D 20. To check both against the data and state the definition.
15. **Line 339.** "etab agree with the low FST experimental values over x/D of 2-4": range to check (elsewhere results are for x/D 4-20).
16. **Section 4.3.1 (line 475).** Centreline cited as fig:apost (a); caption says (a) is etab, (b) mid-pitch, (c) lateral profile. "9 % different" for Pr_t 0.4 centreline at x/D 20: 0.423 against 0.387 = 9 %, correct.
17. **Line 549.** "The two former runs were the best performing alterations": Pr_t 0.4 near the hole recovers 43 %, less than Pr_t 0.3 (58 %) or QCR alone (81 %). Baseline SST was also run in the sweep and is not listed in the sentence. Experiment conditions of the sweep (Tu 5.4 %, low FST at BR 1.5) not stated.
18. **Line 555.** "QCR with $Pr_t$": value 0.4 missing. HF.1 is at 19 % against 18 %, so "best" rests on one point in etab; with the mean of per-BR percentage errors HF.1 is 18 % and QCR 20 %. The centreline separates them (11 % against 15 %).
19. **Mid-pitch gap to the experiment.** Partly an approach-layer effect (193M DNS 0.024 against experiment 0.035 at x/D 20, BR 1.5); the RANS-to-DNS gap (0.006-0.010 against 0.024) is not, since both have the laminar layer, and the gamma = 1 run (4 %, mid-pitch 0.005) shows the laminar layer of the RANS is not its cause. Line 549 attributes the whole gap to the approach layer.
20. **Section 4.3.4 (intermittency) is commented out (line 545-546)** but the gamma = 1 row is still in tab:apost (line 495) and nothing in the text now refers to it.
21. **Research aim 4 (line 215).** "germinability" (generalisability).
22. **Missing from the Conclusions:** the resolved heat flux in the film as the only test that restores the film shape; the generalisation across blowing ratio (aim 4).
23. **Section title 4.3.5** "and Designs": only blowing ratios are tested, no second design.
24. **Passive-voice rule of the project:** "we can rank" (552), "we can derive" (288).

## C. Rules for recommended wording
Passive voice, no "we/I/our"; British spelling; exponents as $3\times10^{-6}$; names "193M DNS, 100M DNS, 50M ILES, 20M LES, RANS 50M, RANS 5M"; nothing beyond x/D 20; causal wording only where a test isolates the cause; neutral tone. The owner's macros: \autoref, \citea{}, $Pr_t$, \meff, \Leff, \etab, \BR, `\\` + `\noindent` between paragraphs.
