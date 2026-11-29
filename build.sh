#!/bin/sh
# Build the project report gBoundB50EH2.pdf and the notes, then remove the files LaTeX produced.
#   cd ~/gitProjects/gBoundB50EH2 && sh build.sh          the report, and every note whose source changed after its PDF was committed
#   cd ~/gitProjects/gBoundB50EH2 && sh build.sh all      the report and every note
#   cd ~/gitProjects/gBoundB50EH2 && sh build.sh report   the report only
# The report: gBoundB50EH2.tex inputs report/[0-9]*.tex (one file per session; 00 is the plan) in order of name.
# A clean build (0 undefined references, no BibTeX warning) leaves only the sources and the PDF; otherwise build/
# stays and the script names the log to read.
cd "$(dirname "$0")" || exit 1
ROOT=$(pwd)
PATH=/Library/TeX/texbin:$HOME/.local/texlive/texbin:$PATH
# andrzej.bst and ac.bib come from Andrzej's Dropbox, wherever it is on this laptop. Without Dropbox (mubasher) they
# come from report/bib/: the entries the report cites, which this script refreshes on the laptop with Dropbox.
ACBIB=
for d in "$HOME/Dropbox/pro/Tables/Archive" "$HOME/Library/CloudStorage/Dropbox/pro/Tables/Archive"; do
  if [ -f "$d/ac.bib" ]; then ACBIB=$d; break; fi
done
if [ -n "$ACBIB" ]; then BIB=$ACBIB; BST=$ACBIB/BibTeX; else BIB=$ROOT/report/bib; BST=$ROOT/report/bib; fi
BIBINPUTS="$BIB:${BIBINPUTS:-}"; BSTINPUTS="$BST:${BSTINPUTS:-}"; export BIBINPUTS BSTINPUTS

# the engine: latexmk (pdfLaTeX); without TeX, tectonic (XeTeX), from PATH or from B60Volkov
TECTONIC=$(command -v tectonic || true)
[ -n "$TECTONIC" ] || [ ! -x "$HOME/gitProjects/B60Volkov/report/tools/tectonic" ] \
  || TECTONIC=$HOME/gitProjects/B60Volkov/report/tools/tectonic
compile() {  # $1 = a .tex file in the current folder; output and log go to build/
  mkdir -p build
  if command -v latexmk >/dev/null 2>&1; then
    latexmk -g -pdf -interaction=nonstopmode -outdir=build "$1" >/dev/null 2>&1
  elif [ -n "$TECTONIC" ]; then
    "$TECTONIC" --outdir build --keep-logs --keep-intermediates -Z search-path="$BIB" -Z search-path="$BST" "$1" \
      >/dev/null 2>&1
  else
    echo "neither latexmk nor tectonic found"; exit 1
  fi
}

# $1 = folder with build/, $2 = document name, $3 = product; prints the checks, then cleans or keeps build/
finish() {
  log=$1/build/$2.log; blg=$1/build/$2.blg
  if [ ! -f "$1/build/$2.pdf" ]; then echo "$3: NOT BUILT; read $log"; return 1; fi
  und=$(grep -c 'undefined' "$log"); bw=0; [ -f "$blg" ] && bw=$(grep -c '^Warning--' "$blg")
  echo "$3: pages $(LC_ALL=C sed -n 's/^Output written on .*(\([0-9]*\) pages.*/\1/p' "$log");\
 overfull boxes $(grep -c '^Overfull' "$log"); undefined $und; BibTeX warnings $bw"
  cp "$1/build/$2.pdf" "$3"
  if [ "$und" = 0 ] && [ "$bw" = 0 ]; then rm -rf "$1/build"; else echo "  kept $1/build/: read $log and $blg"; fi
}

# the report: one \input line per session file, in order of name
mkdir -p build
LC_ALL=C ls report/[0-9]*.tex | sed 's/\.tex$//; s/.*/\\input{&}/' > build/sessions.tex
compile gBoundB50EH2.tex
# keep report/bib/ (the cited part of ac.bib) up to date for the laptop without Dropbox; it says when it changed
[ -z "$ACBIB" ] || [ ! -f build/gBoundB50EH2.aux ] \
  || python3 report/bib/subset.py build/gBoundB50EH2.aux "$ACBIB/ac.bib" "$ACBIB/BibTeX/andrzej.bst" report/bib
finish . gBoundB50EH2 gBoundB50EH2.pdf
[ "${1:-}" = report ] && exit 0

# the notes (derivations); an unchanged note is not rebuilt, so its committed PDF stays as it is
[ "${1:-}" = all ] && ALL=1
changed() {  # true when $1 (a .tex) must be built into $2 (its .pdf)
  [ "${ALL:-}" = 1 ] && return 0
  [ -f "$2" ] || return 0
  git ls-files --error-unmatch "$1" >/dev/null 2>&1 || return 0   # source not committed yet
  git diff --quiet HEAD -- "$1" || return 0                        # source changed since the last commit
  t_tex=$(git log -1 --format=%ct -- "$1"); t_pdf=$(git log -1 --format=%ct -- "$2")
  [ -n "$t_pdf" ] || return 0
  [ "$t_tex" -gt "$t_pdf" ]                                         # source committed after its PDF
}
for tex in notes/*.tex; do
  [ -f "$tex" ] && grep -q '^\\documentclass' "$tex" || continue
  doc=$(basename "$tex" .tex)
  changed "$tex" "notes/$doc.pdf" || continue
  (cd notes && compile "$doc.tex")
  finish notes "$doc" "notes/$doc.pdf"
done
