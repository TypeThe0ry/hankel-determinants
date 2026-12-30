# Section 8 (digit a=b-2, all b>=5).  Usage: python check_digit_bminus2.py BMAX N1 N2
# (1) the table of the closed formulas (forms_bminus2.table), each pair up to one sign, against the
#     block determinants of Propositions 3.1, 3.2 for random integer symmetric W (q=1..4), 5<=b<=BMAX;
# (2) the sets {q: pi_q=0}, {q: g_q=0} of the D-lemma, from the closed recursions (q <= N1/b);
# (3) the theorem: zero set from the closed recursions (n<=N1) and det H_n modulo two primes (n<=N2);
# (4) the interval facts on J_b, sampled (5<=b<=60) -- the proof is by hand; this is only a sanity check.
import sys, os, re, random
from fractions import Fraction as Fr
import flint, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from identities import data
from zero_sets import zeroset
from forms_bminus2 import table, Up
BMAX,N1,N2=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def det(M): return int(flint.fmpz_mat(M).det()) if M else 1
def tauM(W):
    n=len(W); return -det([r+[1] for r in W]+[[1]*n+[0]])
def blockdet(P,K,m,T,W,q):
    sz=[q if r in T else q+1 for r in range(m)]; off=[sum(sz[:r]) for r in range(m)]; N=sum(sz)
    M=[[0]*N for _ in range(N)]
    for r in range(m):
        for s in range(m):
            for i in range(sz[r]):
                for j in range(sz[s]): M[off[r]+i][off[s]+j]=int(P[r,s])*W[i][j]+int(K[r,s])
    return det(M)
def samesign(u,v):
    u=tuple(Fr(z) for z in u); v=tuple(Fr(z) for z in v); return u==v or u==tuple(-z for z in v)
def rep(n,b):
    s=''
    while n: s='0123456789abcdefghij'[n%b]+s; n//=b
    return s or '0'
def dg(lo,hi): return ''.join('0123456789abcdefghij'[k] for k in range(lo,hi+1))
random.seed(11)
for b in range(5,BMAX+1):
    PD,KD,PZ,KZ,w=data(b,b-2); KD1=KD+sp.ones(b,b); KZ1=KZ+w*w.T; fails=cases=0
    for q in (1,2,3,4):
        for tr in range(2):
            while True:
                W=[[0]*(q+1) for _ in range(q+1)]
                for i in range(q+1):
                    for j in range(i,q+1): W[i][j]=W[j][i]=random.randint(-5,5)
                d1=det(W); d0=det([r[:q] for r in W[:q]]); t1=tauM(W); t0=tauM([r[:q] for r in W[:q]])
                if t0 and t1: break
            tab=table(b,d0,t0,d1,t1)
            for rho in range(b):
                T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
                dl=blockdet(PD,KD,b,T,W,q); tl=blockdet(PD,KD1,b,T,W,q)-dl
                C=blockdet(PZ,KZ,b-1,TZ,W,q); E=blockdet(PZ,KZ1,b-1,TZ,W,q)-C
                cases+=1; fails+=not(samesign((dl,tl),tab[rho][0]) and samesign((C,E),tab[rho][1]))
    print('b=%d (1) table: %d cases, %d failures'%(b,cases,fails),flush=True)
    def nz(p):
        x,y=Fr(p[0]),Fr(p[1]); return (x/y,Fr(1)) if y else ((Fr(1),Fr(0)) if x else (Fr(0),Fr(0)))
    a=b-2
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    def dd(q):
        if q==0: return (1,0)
        M=[[c(i+j+1)-c(i+j) for j in range(q)] for i in range(q)]
        return (det(M),tauM(M))
    D={q:nz(dd(q)) for q in range(0,b+2)}
    for q in range(b+2,N1//b+3):
        p,r=divmod(q,b)
        if D[p]==(0,0) or (D[p+1]==(0,0) and r): D[q]=(Fr(0),Fr(0)); continue
        D[q]=nz(table(b,*D[p],*D[p+1])[r][0])
    hi='[%s]'%dg(b-3,b-1)
    patZ='1[0-9a-j]*'+('|[%s][0-9a-j]*'%dg(2,b-4) if b>=6 else '')+('|%s[0-9a-j]*[%s][0-9a-j]*'%(hi,dg(4,b-4)) if b>=8 else '')+('|%s[0-9a-j]*3[0-9a-j]*[1-9a-j][0-9a-j]*'%hi if b>=7 else '')
    patG='[%s][0-9a-j]*'%dg(1,b-4)+('|%s[0-9a-j]*[%s][0-9a-j]*'%(hi,dg(3,b-4)) if b>=7 else '')
    Q=N1//b
    badZ=[q for q in range(1,Q+1) if (D[q]==(0,0))!=(bool(re.fullmatch(patZ,rep(q,b))) and not re.fullmatch('10*',rep(q,b)))]
    badG=[q for q in range(0,Q) if (D[q+1][0]*D[q][1]-D[q][0]*D[q+1][1]==0)!=(q>0 and bool(re.fullmatch(patG,rep(q,b))))]
    print('b=%d (2) D-sets q<=%d: %d / %d disagreements'%(b,Q,len(badZ),len(badG)),flush=True)
    HS={1:(Fr(0),Fr(1))}
    for n in range(2,N1+1):
        q,r=divmod(n,b); n0=-(-n//b)
        if D[q]==(0,0) and r<=2 or (r>=1 and (D[q]==(0,0) or D[q+1]==(0,0))):
            C=E=0
        else:
            C,E=table(b,*D[q],*D[q+1])[r][1]
        h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
    pat='0|[%s][0-9a-j]*'%dg(1,b-4)+('|[0-9a-j]*[%s][0-9a-j]*'%dg(3,b-4) if b>=7 else '')+'|%s[2%s]*'%(dg(b-3,b-3),dg(b-3,b-3))
    bad1=[n for n in range(1,N1+1) if (HS[n][0]==0)!=bool(re.fullmatch(pat,rep(n-1,b)))]
    Z=set(zeroset(b,a,N2))
    bad2=[n for n in range(1,N2+1) if (n in Z)!=bool(re.fullmatch(pat,rep(n-1,b)))]
    print('b=%d (3) recursion n<=%d: %d disagreements; direct n<=%d: %d zeros, %d disagreements'%(b,N1,len(bad1),N2,len(Z),len(bad2)),flush=True)
def U(n,x):
    a,bb=0.0,1.0
    for _ in range(n): a,bb=bb,bb-x*a
    return a
ok=True
for b in range(5,61):
    lo,hi=-3/(b*(b-1)),3/((b-1)*(b-2))
    for i in range(401):
        x=lo+(hi-lo)*i/400
        Q2=sum((b-1-j)*U(j,x) for j in range(1,b-1)); P1=sum((i2+1)*U(i2,x) for i2 in range(1,b-1))+U(b-2,x)+x**(b-2)
        phi=-U(b,x)/P1; psi=1/Q2
        ok&= lo<=phi<0<psi<=hi and 1+x*U(b-1,x)>0 and (x==0 or phi!=x/b)
print('(4) interval facts sampled for 5<=b<=60:',ok)
