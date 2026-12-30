import sys, os, sympy as sp
from fractions import Fraction as F
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data, detM, to_inv, d0,t0,d1,t1
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
PD,KD,PZ,KZ,w=data(b,a); Fn={}
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    dd=to_inv(detM(PD,KD,T),b); tt=sp.expand(to_inv(detM(PD,KD+sp.ones(b,b),T),b)-dd)
    dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.expand(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
    Fn[rho]=[sp.lambdify((d0,t0,d1,t1),e) for e in (dd,tt,dz,wz)]
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def nz(p):
    x,y=F(p[0]),F(p[1])
    return (x/y,F(1)) if y else ((F(1),F(0)) if x else (F(0),F(0)))
DS={0:(F(1),F(0)),1:nz((c(1)-c(0),1))}
for q in range(2,N//b+3):
    m,r=divmod(q,b); DS[q]=nz((Fn[r][0](*DS[m],*DS[m+1]),Fn[r][1](*DS[m],*DS[m+1])))
HS={1:nz((c(0),1))}
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    C,E=F(Fn[r][2](*DS[q],*DS[q+1])),F(Fn[r][3](*DS[q],*DS[q+1]))
    h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
import pickle
pickle.dump({'D':{q:(str(v[0]),str(v[1])) for q,v in DS.items()},'H':{n:(str(v[0]),str(v[1])) for n,v in HS.items()}},open('rec_%d_%d.pkl'%(b,a),'wb'))
print('nonzero m:',' '.join(rep(n-1) for n in range(1,N+1) if HS[n][0]!=0))
print('Zq:',' '.join(rep(q) for q in range(1,N//b) if DS[q]==(0,0)))
