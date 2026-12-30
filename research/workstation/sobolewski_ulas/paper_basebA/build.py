"""Assemble Paper A from paper_baseb (Section 2, labels I:) and paper_allkb (Section 3, labels S:)."""
import re, sys
B='/data/projects/math/sobolewski_ulas/'
def body(p):
    s=open(B+p+'/main.tex').read().split('\\maketitle',1)[1]
    for end in ('\\section{Numerical checks}','\\section{What is proved by hand','\\section*{Use of AI tools}'):
        if end in s: s=s.split(end,1)[0]
    return s
def tail(p,start,stop):
    s=open(B+p+'/main.tex').read(); i=s.index(start); return s[i:s.index(stop,i)]
def must(s,a,b):
    if s.count(a)!=1: sys.exit('not unique (%d): %s'%(s.count(a),a[:70]))
    return s.replace(a,b)
def prefix(s,k):
    s=re.sub(r'\\(label|ref|eqref)\{([^}]*)\}',lambda m:'\\%s{%s}'%(m.group(1),m.group(2) if re.match(r'([IS]:|part)',m.group(2)) else k+':'+m.group(2)),s)
    s=s.replace('\\subsection','\\subsubsection').replace('\\section','\\subsection')
    s=s.replace('\\subsection{Introduction and results}','\\subsection{Results}').replace('\\subsection{Introduction}','\\subsection{Results}')
    return s
i=body('paper_baseb')
i=i.replace('\\cite{Sch}','\\cite{Sch1}')
# numerical checks of part I become a subsection
i+=tail('paper_baseb','\\section{Numerical checks}','\\section*{Use of AI tools}')
s=body('paper_allkb')
s=must(s,"the conjecture was proved for $k=0$ in~\\cite{F2}, and in~\\cite{F3}","the conjecture was proved for $k=0$ in Section~\\ref{partI} (Theorem~\\ref{I:main}), and in~\\cite{F3}")
s=must(s,"We remove the last base-$b$ digit, as in~\\cite{F2,F3},","We remove the last base-$b$ digit, as in Section~\\ref{partI} and~\\cite{F3},")
s+=tail('paper_allkb','\\section{What is proved by hand','\\section*{Use of AI tools}')
for k,t,x in (('I','The unshifted determinants, weights and a ternary digit count',prefix(i,'I')),('S','The shifted determinants in every base',prefix(s,'S'))):
    pass
open(B+'paper_basebA/parts.tex','w').write(''.join('\n%%%%%%%% PART %s\n\\section{%s}\\label{part%s}\n%s\n'%(k,t,k,x.strip()) for k,t,x in (('I','The unshifted determinants, weights and a ternary digit count',prefix(i,'I')),('S','The shifted determinants in every base',prefix(s,'S')))))
print('ok')
