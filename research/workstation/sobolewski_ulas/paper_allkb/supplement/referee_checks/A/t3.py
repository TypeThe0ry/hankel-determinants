from common import *
import sys
b=int(sys.argv[1]); NJ=int(sys.argv[2]); NQ=int(sys.argv[3])
def XYf(X,Y,a,a2): return XY(X,Y,a,a2,b)
nDD=lambda a,a2: not XYf('D','D',a,a2)
nGG=lambda a,a2: not XYf('G','G',a,a2)
nHH=lambda a,a2: not XYf('H','H',a,a2)
nTT=lambda a,a2: not XYf('T','T',a,a2)
inn=lambda k,n: nTT(n,n+k) or nHH(n,n+k)
def P(j,q):
    if q==0: return True
    if nGG(q,q+j) and nDD(q,q+j+1): return True
    A=nDD(q,q+j) and nHH(q+1,q+j+2); B=nDD(q+1,q+j+1) and nHH(q,q+j+1)
    if A!=B: return True
    return A and B and nTT(q,q+j+1) and nTT(q+1,q+j+2) and nDD(q,q+j+1)
bad=0;cnt={}
for j in range(NJ):
  for tau in range(b):
    k=b*j+tau; mu=b-tau
    for q in range(NQ):
      for rho in range(b):
        n=b*q+rho
        if n<1 or (n,k)==(1,0): continue
        if not nHH(n,n+k): continue
        ok=None;key=None
        if tau==0 and rho in (0,1):
            key='t0r01'; ok=nDD(q,q+j) and inn(j,q+rho)
        elif tau==0 and rho in (2,b-1):
            key='t0r2'; ok=nGG(q,q+j)
        elif tau>=1 and rho==0:
            key='r0'; ok=nDD(q,q+j) and (tau<2 or nDD(q,q+j+1)) and inn(j+1,q)
        elif tau>=2 and rho==mu+1:
            key='rmu1'; ok=nDD(q+1,q+j+1) and nDD(q,q+j+1) and inn(j+1,q+1)
        elif tau>=1 and rho==1:
            key='r1'+('H1' if mu>=2 else 'H3'); ok=(mu<2 or nDD(q,q+j)) and nDD(q,q+j+1) and P(j,q)
        elif tau>=1 and rho==mu and mu>=2:
            key='rmuH2'; ok=nDD(q+1,q+j+1) and nDD(q,q+j+1) and P(j,q)
        elif mu>=3 and rho in (2,mu-1):
            key='r2'; ok=nGG(q,q+j) and nDD(q,q+j+1)
        elif tau>=3 and rho in (mu+2,b-1):
            key='rmu2'; ok=nGG(q,q+j+1) and nDD(q+1,q+j+1)
        else:
            key='none'; ok=False
        cnt[key]=cnt.get(key,0)+1
        if not ok: bad+=1; print('FAIL',key,j,tau,q,rho) if bad<20 else None
print('b',b,'bad',bad,sorted(cnt.items()))
