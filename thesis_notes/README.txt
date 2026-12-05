thesis_notes/ -- notes on linking the ASME 2027 paper with the GPPS 2026 paper as thesis chapters (not paper text)

Files here
  thesis_link_transition.tex   one-page note for the owner (source)
  thesis_link_transition.pdf   built note (one page)
  build_thesis_link.sh         build: bash build_thesis_link.sh (pdflatex twice)

Parked boundary-layer transition material (left out of the ASME 2027 paper by the owner, 4 Dec 2026)
  planning/transition_draft/                  everything for the parked section
    transition_section.tex / .pdf             draft subsection "Boundary-Layer State" and revised Results opening
    build_transition_section.sh               build script (stand-in class, manuscript/references.bib)
    fig_bl_transition.pdf                     draft figure: H, C_f, integrated k; centreline and mid-pitch;
                                              193M DNS, 20M LES, RANS 50M
    fig_bl_transition_all.pdf                 same figure with all six simulations
    bl_transition_table.txt                   numbers behind the figure (thresholds, Blasius check, Re_theta,
                                              mid-pitch intermittency)
    cache/                                    extracted profiles per run (c100b, c193b, c20bw, c50b .npz)
  figures/code/fig_bl_transition.py           script that draws the figure and writes the table
  figures/fig_spots.png                       intermittency detector figure (193M DNS); detector definition in
                                              manuscript/main_claude.tex, subsection "The Layer Between the Jets"

Open figure decisions (owner)
  1. Three simulations or all six in fig_bl_transition.
  2. Keep or drop the centreline H panel (H < 1.4 under the jet is not a boundary-layer value).
  3. 20M LES centreline upturn from x/D 18.8 (outlet buffer): trim or mark.

Known inconsistency to resolve before reuse
  Mid-pitch gamma at x/D 10 and 15: bl_transition_table.txt (0.18/0.17, 0.74/0.77) differs from the values used for
  Figure 5 of the manuscript (0.20/0.24, 0.76/0.78); the x/D 20 value 0.94 agrees.

GPPS 2026 paper: /home/sk999/Documents/sample_writing/GPPS_2026_Review.pdf (read only).
