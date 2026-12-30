"""Evaluates theta_n = det H_n/S_n for n <= N, for any base b and digit a, through the proven identities
(identities.py), with x_q = delta_q/tau_q.  Every quantity divided by is checked to be nonzero; if a check
fails the program stops and reports n (the recursion then does not decide that case).
Usage: python recursion_general.py b a N"""
import sys, sympy as sp
from fractions import Fraction as Fr
from identities import data, detM, to_inv, d0,t0,d1,t1
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
PD,KD,PZ,KZ,w=data(b,a)
F={}
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    dd=to_inv(detM(PD,KD,T),b); tt=sp.expand(to_inv(detM(PD,KD+sp.ones(b,b),T),b)-dd)
    dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.expand(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
    F[rho]=[sp.lambdify((d0,t0,d1,t1),e) for e in (dd,tt,dz,wz)]
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
# normalized pairs (delta_q, tau_q) as Fractions: use (x,1) if tau!=0, else (1,0)
Q=N//b+2
pair={0:(Fr(1),Fr(0)),1:(Fr(d(0)),Fr(1))}
def norm(p):
    D,T=p
    if T==0: return None
    return (D/T,Fr(1))
for q in range(2,Q+1):
    m,r=divmod(q,b); p0=pair[m]; p1=pair[m+1] if m+1 in pair else None
    if p1 is None: break
    D,T=F[r][0](*p0,*p1),F[r][1](*p0,*p1)
    D,T=Fr(D),Fr(T)
    if D==0 and T==0: print('stop: delta_%d=tau_%d=0'%(q,q)); sys.exit()
    pair[q]=(D/T,Fr(1)) if T!=0 else (Fr(1),Fr(0))
# track (det H_n, S_n) up to a common nonzero factor:  (h,s)_n = (dz*h - wz*s, dz*s)_{n0}
hs={1:(Fr(c(0)),Fr(1))}
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    dz=Fr(F[r][2](*pair[q],*pair[q+1])); wz=Fr(F[r][3](*pair[q],*pair[q+1]))
    h0,s0=hs[n0]; h,s=dz*h0-wz*s0, dz*s0
    if h==0 and s==0: print('stop: h=S=0 at n=%d'%n); break
    k=s if s!=0 else h
    hs[n]=(h/k,s/k)
Z=[n for n in hs if hs[n][0]==0]; ZS=[n for n in hs if hs[n][1]==0]
print('b=%d a=%d: n<=%d; det H_n=0 exactly for n in %s; S_n=0 for %d values of n'%(b,a,max(hs),Z,len(ZS)))
