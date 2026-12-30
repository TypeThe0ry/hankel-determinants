# Section 7 (digit a=b-1, all b>=4; Theorem 7.1, Lemma 7.2, Proposition 7.4, Lemma 7.5).  Usage: python check_digit_bminus1.py BMAX N1 N2
# (1) Proposition 7.4: the closed formulas for (delta,tau) and (C,E), each up to one common sign,
#     against the actual block determinants (Props 3.1, 3.2) for random integer symmetric W, q=1,2,3.
# (2) Lemma 7.5: the sets {q: pi_q=0} and {q: g_q=0} from the closed recursions, q<=N1, against the descriptions.
# (3) Theorem 7.1: zero set from the closed recursions (n<=N1) and from det H_n mod two primes (n<=N2).
import sys, os, re, random, sympy as sp
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from identities import data
from zero_sets import zeroset
BMAX,N1,N2=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def tauM(M):
    n=M.shape[0]; B=M.row_join(sp.ones(n,1)).col_join(sp.ones(1,n).row_join(sp.zeros(1,1))); return -B.det()
def blockdet(P,K,m,T,W,q):
    sz=[q if r in T else q+1 for r in range(m)]
    return sp.BlockMatrix([[P[r,s]*W[:sz[r],:sz[s]]+K[r,s]*sp.ones(sz[r],sz[s]) for s in range(m)] for r in range(m)]).as_explicit().det()
def R(d,t,b): return sum((d-t)**k*(-t)**(b-1-k) for k in range(b))          # ((d-t)^b-(-t)^b)/d
def V(d,t,b): return sum((b-1-i)*(t-d)**i*t**(b-2-i) for i in range(b-1))
def table(b,d,t,dp,tp):
    g=dp*t-d*tp; r={}
    for rho in range(b):
        if rho==0: r[rho]=((d*R(d,t,b),b*t*R(d,t,b)),(R(d,t,b),(-1)**b*t**(b-1)))
        elif rho==1: r[rho]=((g*t**(b-2),g*V(d,t,b)),(R(d,t,b),(-1)**b*t**(b-1)))
        elif rho==2: r[rho]=((0,t**(b-4)*g*g),(t**(b-3)*g,0))
        elif rho==b-1: r[rho]=((g*tp**(b-2),g*V(dp,tp,b)),(tp**(b-3)*g,0))
        elif rho==b-2: r[rho]=((0,tp**(b-4)*g*g),(0,0))
        else: r[rho]=((0,0),(0,0))
    return r
def samesign(u,v): return tuple(u)==tuple(v) or tuple(u)==tuple(-z for z in v)
random.seed(1)
for b in range(4,BMAX+1):
    PD,KD,PZ,KZ,w=data(b,b-1); fails=0; cases=0
    for q in (1,2,3):
        for trial in range(2):
            while True:
                W=sp.zeros(q+1,q+1)
                for i in range(q+1):
                    for j in range(i,q+1): W[i,j]=W[j,i]=random.randint(-4,4)
                d1,d0,t1,t0=W.det(),W[:q,:q].det(),tauM(W),tauM(W[:q,:q])
                if t0!=0 and t1!=0 and d0!=0: break
            tab=table(b,d0,t0,d1,t1)
            for rho in range(b):
                T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
                dl=blockdet(PD,KD,b,T,W,q); tl=blockdet(PD,KD+sp.ones(b,b),b,T,W,q)-dl
                C=blockdet(PZ,KZ,b-1,TZ,W,q); E=blockdet(PZ,KZ+w*w.T,b-1,TZ,W,q)-C
                cases+=1; fails+= not(samesign((dl,tl),tab[rho][0]) and samesign((C,E),tab[rho][1]))
    print('b=%d (1) table: %d cases, %d failures'%(b,cases,fails),flush=True)
    # closed recursions, projectively normalized
    def nz(p):
        x,y=F(p[0]),F(p[1])
        return (x/y,F(1)) if y else ((F(1),F(0)) if x else (F(0),F(0)))
    def rep(n):
        s=''
        while n: s=str(n%b)+s; n//=b
        return s or '0'
    mid=''.join(str(k) for k in range(2,b-2)); mid3=''.join(str(k) for k in range(3,b-2))
    DS={0:(F(1),F(0)),1:(F(0),F(1))}
    for q in range(2,N1//b+3):
        p,r=divmod(q,b); DS[q]=nz(table(b,*DS[p],*DS[p+1])[r][0])
    gz=lambda q: DS[q+1][0]*DS[q][1]-DS[q][0]*DS[q+1][1]==0
    hi='[%d%d]'%(b-2,b-1)
    patZ=r'1\d*'+(r'|[%s]\d*|%s\d*[%s]\d*'%(mid,hi,mid3) if mid3 else (r'|[%s]\d*'%mid if mid else ''))+(r'|%s\d*2\d*[1-9]\d*'%hi if b>=5 else '')
    patG=r'1\d*'+(r'|\d*[%s]\d*'%mid if mid else '')
    badZ=[q for q in range(1,N1//b+2) if (DS[q]==(0,0))!=(bool(re.fullmatch(patZ,rep(q))) and not re.fullmatch(r'10*',rep(q)))]
    badG=[q for q in range(1,N1//b+1) if gz(q)!=bool(re.fullmatch(patG,rep(q)))]
    print('b=%d (2) D-sets q<=%d: %d / %d disagreements, |Z|=%d'%(b,N1//b,len(badZ),len(badG),sum(DS[q]==(0,0) for q in range(1,N1//b+2))),flush=True)
    HS={1:(F(0),F(1))}
    for n in range(2,N1+1):
        q,r=divmod(n,b); n0=-(-n//b)
        C,E=table(b,*DS[q],*DS[q+1])[r][1]; h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
    pat=r'0|1\d*'+(r'|\d*[%s]\d*'%mid if mid else '')+r'|%d[1%d]*'%(b-2,b-2)
    bad1=[n for n in range(1,N1+1) if (HS[n][0]==0)!=bool(re.fullmatch(pat,rep(n-1)))]
    Z=set(zeroset(b,b-1,N2))
    bad2=[n for n in range(1,N2+1) if (n in Z)!=bool(re.fullmatch(pat,rep(n-1)))]
    print('b=%d (3) recursion n<=%d: %d disagreements; direct n<=%d: %d zeros, %d disagreements'%(b,N1,len(bad1),N2,len(Z),len(bad2)),flush=True)
