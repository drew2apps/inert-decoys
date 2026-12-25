#!/bin/sh
# Build the four papers (pdflatex, bibtex). Numbers of theorems in the other papers are printed numbers in the sources.
set -e
cd "$(dirname "$0")"
for P in classification nonosc; do cp shared/macros.tex $P/; done
for P in companion classification nonosc nsite; do cp shared/refs.bib $P/; done
mkdir -p classification/figs nonosc/figs
cp figs/fig_mechanism.pdf figs/fig_bifurcation.pdf figs/fig_timeseries.pdf figs/fig_design.pdf classification/figs/
run() { (cd $1 && pdflatex -interaction=nonstopmode -halt-on-error $2.tex > build_$2.log 2>&1) || { tail -30 $1/build_$2.log; exit 1; }; }
for J in companion/main classification/main nonosc/main nsite/main companion/supplement; do
  D=$(dirname $J); B=$(basename $J)
  run $D $B; (cd $D && bibtex $B > bibtex.log); run $D $B; run $D $B; echo "$J built"
done
