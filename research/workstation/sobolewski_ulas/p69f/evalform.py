# compute A,B,C,E for (b,a) via Lemma 7.2 (T-form), factor
import sys, sympy as sp
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data
d,t,dp,tp=sp.symbols('d t dp tp'); x,y=d/t,dp/tp; lam=y-x
def Psi(P,K,T):
    m=P.shape[0]; tt=len(T); Y=(y*P+K)
    Pi=P.inv(); Yi=Y.inv()
    Bm=(Pi-lam*Yi).extract(T,T) if tt else sp.zeros(0,0)
    val=tp**(m-tt)*t**tt*Y.det()*(Bm.det() if tt else 1)/P.det()
    return sp.factor(sp.together(val))
b,a=int(sys.argv[1]),int(sys.argv[2])
PD,KD,PZ,KZ,w=data(b,a)
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    A=Psi(PD,KD,T); B=sp.factor(Psi(PD,KD+sp.ones(b,b),T)-A)
    C=Psi(PZ,KZ,TZ); E=sp.factor(Psi(PZ,KZ+w*w.T,TZ)-C)
    print('rho=%d\n  A=%s\n  B=%s\n  C=%s\n  E=%s'%(rho,A,B,C,E),flush=True)
