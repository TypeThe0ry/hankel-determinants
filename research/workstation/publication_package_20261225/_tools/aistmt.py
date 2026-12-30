import re,sys,pathlib
for b in sys.argv[1:]:
    src=''.join(p.read_text() for p in sorted(pathlib.Path(b,'source').glob('*.tex')))
    m=re.search(r'\\section\*\{Use of AI tools\}(.*?)(\\section\*|\\begin\{thebibliography\}|\\bibliography)',src,re.S)
    t=m.group(1).strip()
    out=("# AI-use statement\n\nThis is the text of the section \"Use of AI tools\" in `paper.pdf` (LaTeX source shown). "
         "Paste it into any portal field about AI use. TT must confirm it is true and complete before any deposit or submission; "
         "if TT edits it, edit `source/` too, rebuild with `pdflatex main.tex` (twice) and replace `paper.pdf`.\n\n"
         "Journal policies (see README): journals additionally expect the author's own verification of the proofs and text written "
         "or rigorously revised by the author. Zenodo and arXiv accept the paper with this disclosure.\n\n---\n\n"+t+"\n")
    pathlib.Path(b,'AI_STATEMENT.md').write_text(out); print(b,len(t))
