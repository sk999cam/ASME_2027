#!/bin/bash
# Build planning/transition_draft/transition_section.pdf with the stand-in class of the manuscript.
# Usage: bash /home/sk999/Documents/ASME_2027/planning/transition_draft/build_transition_section.sh
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$DIR/../.."
TEX=transition_section
cd "$DIR"
cp "$ROOT/planning/local_tex/asmeconf_standin.cls" asmeconf.cls
ln -sfn "$ROOT/manuscript/asmeconf.bst" asmeconf.bst
ln -sfn "$ROOT/manuscript/references.bib" references.bib
run_tex() {
    if ! pdflatex -interaction=nonstopmode -halt-on-error "$TEX.tex" > /dev/null; then
        echo "pdflatex failed ($1)" >&2; grep -A3 '^!' "$TEX.log" >&2 || true; exit 1
    fi
}
run_tex "pass 1"
bibtex "$TEX" > /dev/null || echo "bibtex reported warnings; see $DIR/$TEX.blg" >&2
run_tex "pass 2"
run_tex "pass 3"
undef=$(grep -c "undefined" "$TEX.log" || true)
[[ "$undef" != "0" ]] && { echo "warning: undefined:" >&2; grep "undefined" "$TEX.log" | head >&2; }
echo "built $DIR/$TEX.pdf ($(pdfinfo "$TEX.pdf" | awk '/^Pages/ {print $2}') pages)"
