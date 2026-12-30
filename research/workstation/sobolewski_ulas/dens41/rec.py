# generic recursion tables for digit count (b,a), from paper_digits/supplement (Lemma 7.2 first formula + interpolation)
import sys, os, flint
from fractions import Fraction as F
SUP='/data/projects/math/sobolewski_ulas/paper_digits/supplement'
sys.path.insert(0, SUP)
from identities import data
def tables(b,a):
    PD,KD,PZ,KZ,w=data(b,a)
    M=lambda S:[[int(S[i,j]) for j in range(S.shape[1])] for i in range(S.shape[0])]
    PD,KD,PZ,KZ=M(PD),M(KD),M(PZ),M(KZ); w=[int(v) for v in w]
    KD1=[[KD[i][j]+1 for j in range(b)] for i in range(b)]
    KZ1=[[KZ[i][j]+w[i]*w[j] for j in range(b-1)] for i in range(b-1)]
    def psi(P,K,T,x,y):
        m=len(P); Pm=flint.fmpq_mat(P); A=flint.fmpq_mat([[y*P[i][j]+K[i][j] for j in range(m)] for i in range(m)])
        Ai=A.inv(); Pi=Pm.inv(); lam=y-x
        B=flint.fmpq_mat([[Pi[i,j]-lam*Ai[i,j] for j in T] for i in T]) if T else None
        return A.det()*(B.det() if T else 1)/Pm.det()
    def fit(P,K,T):
        m=len(P); t=len(T); dx,dy=t,m-t
        xs=[flint.fmpq(k+2,7) for k in range(dx+2)]; ys=[flint.fmpq(-k-3,5) for k in range(dy+2)]
        V=[[psi(P,K,T,x,y) for y in ys] for x in xs]
        Vx=flint.fmpq_mat([[x**i for i in range(dx+1)] for x in xs[:-1]]).inv(); Vy=flint.fmpq_mat([[y**j for j in range(dy+1)] for y in ys[:-1]]).inv()
        C=Vx*flint.fmpq_mat([r[:-1] for r in V[:-1]])*Vy.transpose()
        c=[[F(int(C[i,j].p),int(C[i,j].q)) for j in range(dy+1)] for i in range(dx+1)]
        for xi,row in zip(xs,V):
            for yj,val in zip(ys,row):
                X,Y=F(int(xi.p),int(xi.q)),F(int(yj.p),int(yj.q))
                assert sum(c[i][j]*X**i*Y**j for i in range(dx+1) for j in range(dy+1))==F(int(val.p),int(val.q))
        return c,dx,dy
    tabs={}
    for rho in range(b):
        T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
        tabs[rho]=(fit(PD,KD,T),fit(PD,KD1,T),fit(PZ,KZ,TZ),fit(PZ,KZ1,TZ))
    return tabs
def hom(c,dx,dy,d,t,dp,tp):
    return sum(c[i][j]*d**i*t**(dx-i)*dp**j*tp**(dy-j) for i in range(dx+1) for j in range(dy+1) if c[i][j])
def ev(tabs,rho,p,pp):
    A,A1,C,C1=tabs[rho]; args=(*p,*pp)
    a0=hom(*A,*args); a1=hom(*A1,*args); c0=hom(*C,*args); c1=hom(*C1,*args)
    return (a0,a1-a0),(c0,c1-c0)   # (delta,tau) new ; (C,E)
