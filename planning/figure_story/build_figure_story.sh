#!/bin/bash
# Rebuild planning/figure_story/figure_story.pdf from figure_story.tex (pdflatex twice).
# Figures are read from ASME_2027/figures/ as they are; nothing is redrawn.
set -euo pipefail
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for pass in 1 2; do
    if ! pdflatex -interaction=nonstopmode -halt-on-error figure_story.tex > /dev/null; then
        echo "pdflatex failed on pass $pass; errors:" >&2
        grep -A3 '^!' figure_story.log >&2 || true
        exit 1
    fi
done
grep -c "Overfull" figure_story.log || true
echo "built figure_story.pdf ($(pdfinfo figure_story.pdf | awk '/^Pages/ {print $2}') pages)"
