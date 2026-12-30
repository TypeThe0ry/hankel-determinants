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
 "Let $d_\\w(m)=s_\\w(m+1)-s_\\w(m)$ and let $\\cG_\\w(n)$ be the determinant of the $n\\times n$ matrix with entries $d_\\w(i+j)$ in the columns $j<n-1$ and $1$ in the last column.\n\n"+thmSU)
i=c.index('\\begin{proof}\nFor $n\\le4$'); j=c.index('\\end{proof}',i)+len('\\end{proof}')
c=c[:i]+proof+"\nThe identities were also checked against determinants for random weights modulo $2^{61}-1$ and $2\\le n\\le1030$ (\\texttt{check\\_run\\_formula\\_modp.py}).\n"+c[j:]
c=must(c,"(so the positions $p,\\dots,p+L-1$ of a run of length $L$ have $r_k=L,\\dots,1$)","(so the positions $p,\\dots,p+L-1$ of a run of length $L$ have $r_k=L,\\dots,1$; this is the depth $\\lambda_k$ of Section~\\ref{R:sec:run}, where $r_k$ denotes a run length instead; for $w_j=t^j$ one has $w_k^2/u_k=t^k\\gamma_t(\\lambda_k)$, so that the quotient form of Proposition~\\ref{C:prop:run} is Theorem~\\ref{R:thm:run})")
parts.append(('C','The determinants at twice a root of unity',prefix(c,'C')))

def post(s):
    R=[
    # E2
    (", as polynomial identities in $w_0,\\dots,w_{K+1}$, with a sign $\\pm$ depending only on $n$,", ", as polynomial identities in $w_0,\\dots,w_{K+1}$,"),
    # E4 label
    ("\\begin{proposition}\nSchubr's conjecture holds for all orders $2\\le n\\le2^{16}$", "\\begin{proposition}\\label{R:prop:survey}\nSchubr's conjecture holds for all orders $2\\le n\\le2^{16}$"),
    # E5
    ("in exact rational arithmetic in $\\Q(i)$ (see the Use of AI tools)", "in exact rational arithmetic in $\\Q(i)$, written by a referee sub-agent (see the Use of AI tools)"),
    # E7
    ("$H(n,0)=H(n,2)=0$ for $n\\ge3$ (see the Introduction)", "$H(n,0)=H(n,2)=0$ for $n\\ge3$ (see the first paragraph of Section~\\ref{partR})"),
    # N4,N5
    ("For $N\\ge1$ let $U(N)=U(\\mathrm{bin}(N))$, with $\\mathrm{bin}(N)$ the binary word of $N$ without leading zeros.", "For $N\\ge1$ let $U(N)=U(\\mathrm{bin}(N))$, with $\\mathrm{bin}(N)$ the binary word of $N$ without leading zeros; in the notation of Section~\\ref{partR}, $U(N)=U(N+1,\\zeta)$."),
    ("Schubr's set $\\mathcal E=\\{0\\}", "Schubr's set $\\mathcal E=E=\\{0\\}"),
    # N7
    ("(the run lengths of $n-1$ read from", "(here, unlike in Section~\\ref{partZ}, the run lengths of $n-1$ read from"),
    # N6
    ("We use the recursion of Sobolewski and Ulas \\cite[Theorem~4.2]{SU} in the following unrolled form;", "We use the recursion of Sobolewski and Ulas \\cite[Theorem~4.2]{SU} in the following unrolled form (the bordered determinant $\\cG_\\w(n)$ defined below is, for $w_j=t^j$, the determinant $\\widetilde G(n,t)$ of Section~\\ref{R:sec:run});"),
    # N1
    ("where $r_k$ denotes a run length instead;", "where, as in Section~\\ref{partZ}, $r_k$ denotes a run length instead;"),
    # N4 exponent note
    ("\\item $E_k=2^k$ for type (b)", "\\item $E_k=2^k$ for type (b) (these exponents are unrelated to the set $E$ of Sections~\\ref{partR}--\\ref{partQ})"),
    ]
    for a,b in R: s=must(s,a,b)
    # E2: quotient line
    i=s.index('\\label{C:prop:run}'); j=s.index('\\end{proposition}',i)
    s=s[:j]+"In particular $\\cH_\\w(n)=(-1)^n\\cG_\\w(n)\\sum_kw_k^2/u_k$ whenever all $u_k\\ne0$.\n"+s[j:]
    # E6 priority sentence after the proof
    i=s.index('\\texttt{check\\_run\\_formula\\_modp.py}).\n',i)+len('\\texttt{check\\_run\\_formula\\_modp.py}).\n')
    s=s[:i]+"A run-length formula of this kind was, according to the public record \\cite{TR29614}, written down on 12~November 2026 in work of the trureturing project in correspondence with B.~Sobolewski; we have not seen that manuscript and claim no priority for Proposition~\\ref{C:prop:run}.\n"+s[i:]
    # N2: rename Z -> D in part C
    k=s.index('PART C'); c=s[k:]
    for a,b in [("Let $Z=\\{k:d\\mid r_k\\}$","Let $D=\\{k:d\\mid r_k\\}$"),("$|Z|\\ge2$","$|D|\\ge2$"),("$i\\in Z$","$i\\in D$"),("$Z=\\{k_0\\}$","$D=\\{k_0\\}$"),("contributes to $Z$","contributes to $D$"),("$Z=\\varnothing$","$D=\\varnothing$"),("The sets $Z$ in","The sets $D$ in")]:
        if a not in c: sys.exit('N2 '+a)
        c=c.replace(a,b)
    return s[:k]+c

out=open(B+'paper_binzeros/parts.tex','w')
txt=''.join('\n%%%%%%%%%%%%%%%% PART %s\n\\section{%s}\\label{part%s}\n'%(k,t,k)+s.strip()+'\n' for k,t,s in parts)
out.write(post(txt))
for k,t,s in []:
    out.write('\n%%%%%%%%%%%%%%%% PART %s\n\\section{%s}\\label{part%s}\n'%(k,t,k)+s.strip()+'\n')
out.close()
print('ok')
