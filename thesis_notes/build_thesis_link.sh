#!/bin/bash
# Build thesis_notes/thesis_link_transition.pdf (pdflatex twice).
# Usage: bash /home/sk999/Documents/ASME_2027/thesis_notes/build_thesis_link.sh
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$DIR"
for pass in 1 2; do
    if ! pdflatex -interaction=nonstopmode -halt-on-error thesis_link_transition.tex > /dev/null; then
        echo "pdflatex failed on pass $pass" >&2; grep -A3 '^!' thesis_link_transition.log >&2 || true; exit 1
    fi
done
echo "built $DIR/thesis_link_transition.pdf ($(pdfinfo thesis_link_transition.pdf | awk '/^Pages/ {print $2}') pages)"
