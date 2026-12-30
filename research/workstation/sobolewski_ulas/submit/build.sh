#!/bin/bash
# Rebuilds both submission packages from ../paper and ../paper_baseb.  Nothing here submits or uploads anything.
set -e
cd "$(dirname "$0")"
ROOT=..
build () {  # $1 = source dir, $2 = package dir, $3 = short name
  P=$2; rm -rf $P/source $P/supplement; mkdir -p $P/source $P/supplement
  cp $ROOT/$1/main.tex $P/source/$3.tex
  sed -i 's/ (draft)}/}/' $P/source/$3.tex
  if [ "$3" = "fu_binary_hankel" ]; then
    python3 - "$P/source/$3.tex" <<'PY'
import sys
f=sys.argv[1]; s=open(f).read()
add=r"""\section*{Disclosure statement}
No potential conflict of interest was reported by the author.

\section*{Funding}
No funding was received for this work.

\section*{Data availability statement}
The programs and the logs of the runs that support this article are provided as supplementary material.

"""
i=s.index(r"\begin{thebibliography}"); s=s[:i]+add+s[i:]
open(f,'w').write(s)
PY
  fi
  (cd $P/source && for i in 1 2 3; do pdflatex -interaction=nonstopmode $3.tex >/dev/null; done; pdflatex -interaction=nonstopmode $3.tex | grep -E "Overfull|undefined|^!|Output written" ; rm -f *.aux *.log *.out)
  mv $P/source/$3.pdf $P/$3.pdf
  cp -r $ROOT/$1/supplement/. $P/supplement/
  find $P/supplement -name "__pycache__" -prune -exec rm -rf {} \; ; find $P/supplement -name "*.pyc" -delete
  (cd $P && rm -f $3_source.zip $3_supplement.zip && (cd source && zip -q -r ../$3_source.zip .) && (cd supplement && zip -q -r ../$3_supplement.zip .))
  rm -rf $P/source $P/supplement
}
build paper       paper1_binary       fu_binary_hankel
build paper_baseb paper2_base_b       fu_base_b_hankel
# Zenodo PDFs: the manuscripts as they are (date without "(draft)"), without the journal-specific statements.
zen () {  # $1 = source dir, $2 = k, $3 = short name, $4 = package dir
  T=$(mktemp -d); cp $ROOT/$1/main.tex $T/$3.tex; sed -i 's/ (draft)}/}/' $T/$3.tex
  (cd $T && for i in 1 2 3 4; do pdflatex -interaction=nonstopmode $3.tex >/dev/null; done)
  mkdir -p zenodo_paper$2; cp $T/$3.pdf zenodo_paper$2/; cp $4/$3_supplement.zip zenodo_paper$2/; rm -rf $T
}
zen paper 1 fu_binary_hankel paper1_binary
zen paper_baseb 2 fu_base_b_hankel paper2_base_b
ls -la paper1_binary paper2_base_b
