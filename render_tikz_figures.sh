#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="$ROOT/.figure-build"
OUTPUT_DIR="${1:-$ROOT/figure-pdfs}"

FIGURES=(
    figures/fig_single_fm_stack.tex
    figures/fig_spin_valve_stack.tex
    figures/fig4_spin_valve_weyl_angle.tex
    figures/fig_delta_pair_stack.tex
    figures/fig_spin_mixing_example.tex
    figures/fig_barrier_stack.tex
    figures/fig_magnetic_barrier.tex
    figures/fig_mixing_discs.tex
    figures/fig_rashba_interface.tex
    figures/fig_orbital_stack.tex
    figures/fig_orbital_conversion.tex
    figures/fig_spin_orbital_stack.tex
    figures/fig_spin_orbital_bilayer.tex
)

mkdir -p "$BUILD_DIR" "$OUTPUT_DIR"
OUTPUT_DIR="$(cd "$OUTPUT_DIR" && pwd)"

for figure in "${FIGURES[@]}"; do
    name="$(basename "$figure" .tex)"
    wrapper="$BUILD_DIR/$name.tex"

    cat > "$wrapper" <<EOF
\\documentclass{article}
\\usepackage[T1]{fontenc}
\\usepackage[utf8]{inputenc}
\\usepackage{lmodern}
\\usepackage{amsmath,amssymb}
\\usepackage{bm}
\\usepackage{xcolor}
\\usepackage{tikz}
\\usepackage{pgfplots}
\\usepgfplotslibrary{groupplots}
\\pgfplotsset{compat=1.18}
\\input{figures/plot_style.tex}
\\usepackage[active,tightpage]{preview}
\\PreviewEnvironment{tikzpicture}
\\setlength\\PreviewBorder{2pt}
\\setlength\\textwidth{6.5in}
\\newcommand{\\rmat}{\\mathbf{r}}
\\begin{document}
\\input{$figure}
\\end{document}
EOF

    (
        cd "$ROOT"
        latex -interaction=nonstopmode -halt-on-error -output-directory="$BUILD_DIR" "$wrapper" >/dev/null || {
            tail -n 20 "$BUILD_DIR/$name.log" >&2
            exit 1
        }
        dvips -q -E -o "$BUILD_DIR/$name.eps" "$BUILD_DIR/$name.dvi"
        epstopdf "$BUILD_DIR/$name.eps" --outfile="$OUTPUT_DIR/$name.pdf"
    )

    printf 'wrote %s\n' "$OUTPUT_DIR/$name.pdf"
done
