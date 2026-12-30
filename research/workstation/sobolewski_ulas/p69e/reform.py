# check: det X = tau1^{m-t} tau0^t det(xP+K) det(P_SS + (y-x)(P (xP+K)^{-1} P)_SS)   (Lemma 2.2 reformulated)
import sys, random
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data
import sympy as sp
def tau(M):
    n=M.shape[0]; B=M.row_join(sp.ones(n,1)).col_join(sp.ones(1,n).row_join(sp.zeros(1,1))); return -B.det()
def one(P,K,m,T,q):
    while True:
        Wm=sp.zeros(q+1,q+1)
        for i in range(q+1):
            for j in range(i,q+1): v=random.randint(-5,5); Wm[i,j]=v; Wm[j,i]=v
        Wq=Wm[:q,:q]; d1,d0=Wm.det(),Wq.det(); t1,t0=tau(Wm),tau(Wq)
        if t0==0 or t1==0: continue
        x=sp.Rational(d0,t0); y=sp.Rational(d1,t1); G=x*P+K
        if G.det()==0: continue
        break
    S=[i for i in range(m) if i not in T]; t=len(T)
    sizes=[q if r in T else q+1 for r in range(m)]
    X=sp.BlockMatrix([[P[r,s]*Wm[:sizes[r],:sizes[s]]+K[r,s]*sp.ones(sizes[r],sizes[s]) for s in range(m)] for r in range(m)]).as_explicit()
    core=(P[S,S]+(y-x)*(P*G.inv()*P)[S,S]).det() if S else 1
    return X.det()-t1**(m-t)*t0**t*G.det()*core
random.seed(2); bad=0
for b in (3,4,5,6,7):
  for a in range(1,b):
    PD,KD,PZ,KZ,w=data(b,a)
    for q in (1,2,3,4):
      for rho in range(b):
        bad+= one(PD,KD,b,[r for r in range(b) if r>=rho],q)!=0
        bad+= one(PZ,KZ,b-1,[r-1 for r in range(1,b) if r>=rho],q)!=0
        bad+= one(PZ,KZ+w*w.T,b-1,[r-1 for r in range(1,b) if r>=rho],q)!=0
  print(b,'bad so far',bad,flush=True)
