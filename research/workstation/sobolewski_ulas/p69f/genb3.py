# fast check of the a=b-2 closed forms: block determinants via flint, formulas via Fractions
import sys, random
from fractions import Fraction as Fr
import flint
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data
def U(n,x):
    a,b=Fr(0),Fr(1)
    for _ in range(n): a,b=b,b-x*a
    return a
def Fb(b,x): return 1-(U(b+1,x)-x*U(b-1,x))+x**b
def det(M): return int(flint.fmpz_mat(M).det())
def tauM(W):
    n=len(W); B=[row+[1] for row in W]+[[1]*n+[0]]; return -det(B)
def blockdet(P,K,m,T,W,q):
    sz=[q if r in T else q+1 for r in range(m)]; off=[sum(sz[:r]) for r in range(m)]; N=sum(sz)
    M=[[0]*N for _ in range(N)]
    for r in range(m):
        for s in range(m):
            for i in range(sz[r]):
                for j in range(sz[s]): M[off[r]+i][off[s]+j]=int(P[r,s])*W[i][j]+int(K[r,s])
    return det(M) if N else 1
def table(b,d,t,dp,tp):
    g=dp*t-d*tp; x=Fr(d,t); y=Fr(dp,tp)
    def R2(x,t): return t**(b-1)*Fb(b,x)/x
    def P1(x,t): return t**(b-2)*(b*x*U(b,x)-Fb(b,x))/x**2
    def Q2(x,t): return t**(b-4)*(b*x+U(b+2,x)-1)/x**2
    def S(x,t): return t**(b-3)*(1-U(b+1,x))/x
    r={}
    r[0]=((d*R2(x,t),b*t*R2(x,t)),(R2(x,t),t**(b-1)*(1+x*U(b-1,x))))
    r[1]=((g*t**(b-2)*U(b,x),g*P1(x,t)),r[0][1])
    r[2]=((g*g*t**(b-4),g*g*Q2(x,t)),(g*S(x,t),g*t**(b-3)))
    for rho in range(3,b-2): r[rho]=((0,0),(0,0))
    if b>=6:
        r[3]=((0,g**3*t**(b-6)),(g*g*t**(b-5),0))
        if b>=7: r[b-3]=((0,g**3*tp**(b-6)),(0,0))
    r[b-2]=((g*g*tp**(b-4),g*g*Q2(y,tp)),(g*g*tp**(b-5),0))
    r[b-1]=((g*tp**(b-2)*U(b,y),g*P1(y,tp)),(g*S(y,tp),g*tp**(b-3)))
    return r
def cmp(u,v):
    u=tuple(Fr(z) for z in u); v=tuple(Fr(z) for z in v)
    if u==v: return '+'
    if u==tuple(-z for z in v): return '-'
    if (u[0],-u[1])==v or (-u[0],u[1])==v: return 's'
    return 'BAD'
random.seed(7)
for b in range(5,int(sys.argv[1])+1):
    PD,KD,PZ,KZ,w=data(b,b-2); out={}
    import sympy as sp
    KD1=KD+sp.ones(b,b); KZ1=KZ+w*w.T
    for q in (1,2,3,4):
      for tr in range(2):
        while True:
            W=[[0]*(q+1) for _ in range(q+1)]
            for i in range(q+1):
                for j in range(i,q+1): W[i][j]=W[j][i]=random.randint(-5,5)
            d1=det(W); d0=det([r[:q] for r in W[:q]]); t1=tauM(W); t0=tauM([r[:q] for r in W[:q]])
            if t0 and t1 and d0 and d1: break
        tab=table(b,d0,t0,d1,t1)
        for rho in range(b):
            T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
            dl=blockdet(PD,KD,b,T,W,q); tl=blockdet(PD,KD1,b,T,W,q)-dl
            C=blockdet(PZ,KZ,b-1,TZ,W,q); E=blockdet(PZ,KZ1,b-1,TZ,W,q)-C
            out.setdefault(rho,set()).add(cmp((dl,tl),tab[rho][0])+cmp((C,E),tab[rho][1])+'q%d'%(q%2))
    print(b,{r:sorted(v) for r,v in out.items()},flush=True)
