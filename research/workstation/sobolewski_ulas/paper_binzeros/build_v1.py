"""Assemble the merged Paper C from the four notes (run: python build.py)."""
import re, sys, os
B='/data/projects/math/sobolewski_ulas/'
def body(p):
    s=open(B+p+'/main.tex').read()
    s=s.split('\\maketitle',1)[1]
    for end in ('\\section*{Verification}','\\section*{Use of AI tools}'):
        if end in s: s=s.split(end,1)[0]
    return s
def must(s,a,b):
    if s.count(a)!=1: sys.exit('not unique (%d): %s'%(s.count(a),a[:70]))
    return s.replace(a,b)
def prefix(s,k):
    s=re.sub(r'\\(label|ref|eqref)\{([^}]*)\}',lambda m:'\\%s{%s}'%(m.group(1),m.group(2) if re.match(r'[RZQC]:',m.group(2)) else k+':'+m.group(2)),s)
    s=s.replace('\\subsection','\\subsubsection').replace('\\section','\\subsection')
    s=s.replace('\\subsection{Introduction}','\\subsection{Results}')
    return s
parts=[]
# Part R: roots
r=body('paper_roots')
parts.append(('R','Roots of the determinants',prefix(r,'R')))
z=body('paper_zcount')
parts.append(('Z','How often the determinants vanish at a root of unity',prefix(z,'Z')))
q=body('paper_q61')
q=must(q,"By the computer-assisted Theorem~11 of the manuscript \\cite{Fu} (not yet independently refereed), the hypothesis holds","By the computer-assisted Theorem~\\ref{R:thm:cert}, the hypothesis holds")
q=must(q,"the converse, their Conjecture~5.7, was proved in the trureturing repository (\\cite[Section~5.1]{Sch}, reference~[6] there; we have not checked that proof).","the converse, their Conjecture~5.7, is Theorem~\\ref{C:thm:main} (it was first proved in the trureturing repository \\cite{TR}).")
q=must(q,"Hence, granting the converse just cited, $Z_{2\\zeta}$","Hence $Z_{2\\zeta}$")
parts.append(('Q','Zero sets at roots of unity are not automatic',prefix(q,'Q')))
c=body('paper_c57')
sh=open(B+'paper_short/main.tex').read()
thmSU=sh[sh.index('\\begin{theorem}[{\\cite[Theorem 4.2]{SU}}]'):sh.index('\\begin{definition}\\label{def:data}')]
proof=sh[sh.index('\\begin{proof}\nIt suffices to prove'):]
proof=proof[:proof.index('\\end{proof}')+len('\\end{proof}')]
proof=proof.replace('\\texttt{check\\_base\\_symbolic.py}','\\texttt{check\\_base\\_symbolic.py} of the supplement')
proof=proof.replace('$c_K=2^b$','$c_K=\\varepsilon_K2^b$ (with $\\varepsilon_K=1$, as $n\\ge5$)')
c=must(c,"Let $d_\\w(m)=s_\\w(m+1)-s_\\w(m)$ and let $\\cG_\\w(n)$ be the determinant of the $n\\times n$ matrix with entries $d_\\w(i+j)$ in the columns $j<n-1$ and $1$ in the last column.\n",
 "Let $d_\\w(m)=s_\\w(m+1)-s_\\w(m)$ and let $\\cG_\\w(n)$ be the determinant of the $n\\times n$ matrix with entries $d_\\w(i+j)$ in the columns $j<n-1$ and $1$ in the last column.\n\n"+thmSU+"Only $w_0,\\dots,w_{K+1}$ enter $\\cH_\\w(n)$ and $\\cG_\\w(n)$, and in both cases $2^{K-1}<m\\le2^K$.\n\n")
i=c.index('\\begin{proof}\nFor $n\\le4$'); j=c.index('\\end{proof}',i)+len('\\end{proof}')
c=c[:i]+proof+"\nThe identities were also checked against determinants for random weights modulo $2^{61}-1$ and $2\\le n\\le1030$ (\\texttt{check\\_run\\_formula\\_modp.py}).\n"+c[j:]
c=must(c,"(so the positions $p,\\dots,p+L-1$ of a run of length $L$ have $r_k=L,\\dots,1$)","(so the positions $p,\\dots,p+L-1$ of a run of length $L$ have $r_k=L,\\dots,1$; this is the depth $\\lambda_k$ of Section~\\ref{R:sec:run}, where $r_k$ denotes a run length instead; for $w_j=t^j$ one has $w_k^2/u_k=t^k\\gamma_t(\\lambda_k)$, so that the quotient form of Proposition~\\ref{C:prop:run} is Theorem~\\ref{R:thm:run})")
parts.append(('C','The determinants at twice a root of unity',prefix(c,'C')))
out=open(B+'paper_binzeros/parts.tex','w')
for k,t,s in parts:
    out.write('\n%%%%%%%%%%%%%%%% PART %s\n\\section{%s}\\label{part%s}\n'%(k,t,k)+s.strip()+'\n')
out.close()
print('ok')
