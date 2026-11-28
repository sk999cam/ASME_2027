# Log

Newest entry first. One entry per working block, taken from the commit history. Times are commit times (UTC).
The repository-root `log.md` holds session entries up to 26 Nov.

## 2026-11-28

- 07:58, 7e3fe63. New Figure 4, `fig_overview_planes.png` (cross-planes, 193M, 20M LES, RANS 50M). Citations cut to
  the primary source (53 to 46 references). RK4 time scheme stated. Convergence of the reference between 6 and
  10 FT restored with a source table (`reference_convergence_6_10ft.txt`). L_eff against the dissipation length
  recomputed (`leff_dissipation_length.txt`); the former statement does not hold and stays out. Manuscript
  markers closed. Plan rebuilt.
- 01:33, a8dfbb8. Integrity re-run corrections applied: LES core height as mean and station bound, swap factors
  to matching precision, periodic share to the source range, intermittency on one grid. Re-run section added to
  `planning/integrity_check/integrity_check.tex`.
- 01:29, 3865fed. 20M LES counterparts completed: volume Pr_t, turbulent fluxes through z/D 0.25-1.0, cross-plane
  turbulence and length scale, spanwise diffusivities. Only the 3D overview layout remained open for the LES.
- 01:14, 060cb9f. 20M LES counterparts added for in-text quantities (core height, centreline upwash and inward
  velocity, plume half-width and centroid, plane-mean intermittency, eddy-viscosity factors;
  `les_counterparts_table.txt`). RANS 50M drawn blue in the effectiveness figure. Wall-layer Pr_t limit justified.
- 01:08, 6e994a4. Verification-pass findings applied: circulation definition disclosed, LES mean and lateral
  fluxes over the full range, mid-pitch gap to the experiment no longer attributed to one cause, design-guidance
  aim in abstract and conclusions, symbols defined at first use. LES circulation extended to x/D 4 and 10. Report
  added: `planning/verification/verification.tex`.
- 00:51, 27396aa. 20M LES added to the coolant budget figure and text (circulation, vertical flux through z_x,
  swap total, lateral flux; `coolant_budget_les_table.txt`).

## 2026-11-27

- 23:59, 5051c26. Integrity-check corrections applied: citations corrected to their sources (Schroeder 2014/2015
  uncertainties, Kaszeta and Simon, Haydt 2018, Saumweber 2003); numbers corrected to their data sources; three
  values without a source removed or marked open. Report added: `planning/integrity_check/`.
- 23:28, 47891ec. Manuscript and plan reframed as a budget of known RANS errors; results start at x/D 4. Figures
  redrawn at printed size with 10 pt text. 20M LES added beside the RANS 50M in the eddy-viscosity map and split
  and in the a posteriori figure and table. Unused figures moved to `figures/unused/`.
- 04:10, 6fa3e15 (auto-sync; holds the work of 26 Nov). Figures redrawn or added (bubble motion, budget maps,
  flow features, 3D overview, span Pr_t, spots and others). Maths audit added (`planning/maths_audit/`).
  `planning/tracking.md` and `planning/work_spec_e9_2026-11-26.md` created. Plan rewritten; annotated plan of
  26 Nov archived.

## 2026-11-26

- 04:10, 9222b81 (auto-sync; changes made after e0913c1 of 25 Nov 17:02). Pr_t figures redrawn (`fig_prt_classes`,
  `fig_prt_classic`, `fig_prt_data`) and `fig_prt_regions.pdf` added; bubble-motion figure redrawn. Annotated plan
  25b archived. Plan revised. The work of 26 Nov itself is in the auto-sync 6fa3e15 of 27 Nov 04:10.
