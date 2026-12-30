# verify the claimed general-b formulas for digit a=b-1 against actual block determinants (random symmetric W)
import sys, random
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data
import sympy as sp
def tau(M):
    n=M.shape[0]; B=M.row_join(sp.ones(n,1)).col_join(sp.ones(1,n).row_join(sp.zeros(1,1))); return -B.det()
def X(P,K,m,T,Wm,q):
    sizes=[q if r in T else q+1 for r in range(m)]
    return sp.BlockMatrix([[P[r,s]*Wm[:sizes[r],:sizes[s]]+K[r,s]*sp.ones(sizes[r],sizes[s]) for s in range(m)] for r in range(m)]).as_explicit().det()
def V(d,t,b): return sum((j+1)*(t-d)**(b-2-j)*t**j for j in range(b-1))
def Wf(d,t,b): return sum((t-d)**k*t**(b-1-k) for k in range(b))
def R(d,t,b): return sp.cancel(((d-t)**b-(-t)**b)/d) if d!=0 else b*(-t)**(b-1)*(-1)  # R(0,t)= coefficient: d/dd((d-t)^b) at 0 = b(-t)^{b-1}
bad=[]
random.seed(5)
for b in range(4,10):
    a=b-1; PD,KD,PZ,KZ,w=data(b,a); Jall=sp.ones(b,b)
    for q in (1,2,3):
      for trial in range(2):
        while True:
            Wm=sp.zeros(q+1,q+1)
            for i in range(q+1):
                for j in range(i,q+1): v=random.randint(-4,4); Wm[i,j]=v; Wm[j,i]=v
            Wq=Wm[:q,:q]; d1,d0=Wm.det(),Wq.det(); t1,t0=tau(Wm),tau(Wq)
            if t0!=0 and t1!=0 and d0!=0: break
        g=d1*t0-d0*t1
        for rho in range(b):
            T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
            dl=X(PD,KD,b,T,Wm,q); tl=X(PD,KD+Jall,b,T,Wm,q)-dl
            C=X(PZ,KZ,b-1,TZ,Wm,q); E=X(PZ,KZ+w*w.T,b-1,TZ,Wm,q)-C
            Rv=sp.expand(((d0-t0)**b-(-t0)**b)/d0)
            if rho==0: cd,ct=d0*Rv,b*t0*Rv
            elif rho==1: cd,ct=g*t0**(b-2),g*V(d0,t0,b)
            elif rho==2: cd,ct=0,t0**(b-4)*g**2
            elif rho==b-2: cd,ct=0,t1**(b-4)*g**2
            elif rho==b-1: cd,ct=g*t1**(b-2),g*V(d1,t1,b)
            else: cd,ct=0,0
            if rho in (0,1): cC,cE=Rv,None
            elif rho==2: cC,cE=t0**(b-3)*g,0
            elif rho==b-1: cC,cE=t1**(b-3)*g,0
            else: cC,cE=0,0
            if b==4 and rho==2: cd,ct=0,g**2   # rho=2=b-2
            okD = (dl==cd and tl==ct) or (dl==-cd and tl==-ct)
            okC = (C==cC or C==-cC)
            if cE is None: okE = (C!=0 and sp.Rational(-E,C)==sp.Rational(t0**(b-1),Wf(d0,t0,b)))
            else: okE = (E==cE)
            if not(okD and okC and okE): bad.append((b,q,rho,okD,okC,okE))
    print(b,'bad',[x for x in bad if x[0]==b],flush=True)
