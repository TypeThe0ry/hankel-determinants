# abstract check: the reduction scheme with proven zero rules reproduces Conjecture rule (only-if direction)
import sys
from fractions import Fraction as Fr
from functools import lru_cache
sys.setrecursionlimit(100000)
def inI(x,l,lo,hi): L=3**(l-1); return lo(L)<=x%(3*L)<=hi(L)
def both(a,b,lo,hi): return any(inI(a,l,lo,hi) and inI(b,l,lo,hi) for l in range(1,16))
ZD=lambda t,n: n>0 and both(n,n+t,lambda L:L+1,lambda L:2*L-1)
ZG=lambda t,n: n>0 and both(n,n+t,lambda L:L,lambda L:2*L-1)
ZT=lambda k,n: n>0 and both(n,n+k,lambda L:L+1,lambda L:2*L)
IH=lambda k,n: both(n,n+k,lambda L:L+2,lambda L:2*L-1)
@lru_cache(None)
def sig(t,n):
    assert not ZD(t,n)
    if n==0: return Fr(0)
    s,tau=divmod(t,3); q,rho=divmod(n,3)
    if (tau,rho) in ((0,1),(0,2),(1,1),(2,2)): return Fr(1)
    K={(0,0):lambda:3*sig(s,q),(1,0):lambda:2*sig(s,q)+sig(s+1,q),(1,2):lambda:2*sig(s,q+1)+sig(s+1,q),
       (2,0):lambda:sig(s,q)+2*sig(s+1,q),(2,1):lambda:sig(s,q+1)+2*sig(s+1,q)}[(tau,rho)]()
    return 1-1/(1+K)
flags=[]
@lru_cache(None)
def NZ(k,n):
    if n==0: return True
    j,tau=divmod(k,3); q,rho=divmod(n,3)
    inner=lambda kk,nn: (not ZT(kk,nn)) or NZ(kk,nn)
    if tau==0:
        if rho==0: return (not ZD(j,q)) and inner(j,q)
        if rho==1: return (not ZD(j,q)) and inner(j,q+1)
        return (not ZT(j,q+1)) and (not ZG(j,q))
    if tau==1:
        if rho==0: return (not ZD(j,q)) and inner(j+1,q)
        if rho==1: return (not ZD(j,q)) and Pnz(j+1,q,k,n)
        return (not ZD(j,q+1)) and Pnz(j+1,q,k,n)
    if rho==0: return (not ZD(j+1,q)) and (not ZD(j,q)) and inner(j+1,q)
    if rho==1: return (not ZD(j+1,q)) and Pnz(j+1,q,k,n)
    return (not ZD(j+1,q)) and (not ZD(j,q+1)) and inner(j+1,q+1)
def Pnz(m,q,k,n):
    if q==0 or (not ZG(m-1,q) and not ZD(m,q)): return True
    d,e=not ZD(m-1,q),not ZD(m-1,q+1); h0,h1=NZ(m,q),NZ(m,q+1)
    t1,t2=d and h1, e and h0
    if t1!=t2: return True
    if not t1: return False
    if ZT(m,q) or ZT(m,q+1) or ZD(m,q):
        flags.append(('both',m,q,k,n,IH(k,n))); return False
    return sig(m,q)!=Fr(2,3) or flags.append(('g23',m,q,k,n,IH(k,n))) or False
N=int(sys.argv[1]); bad=0
for k in range(1,N):
  for n in range(1,3*N):
    if NZ(k,n)==IH(k,n):
      bad+=1
      if bad<10: print('MISMATCH',k,n,NZ(k,n),IH(k,n))
print('bad',bad)
from collections import Counter
print(Counter((f[0],f[5]) for f in flags))
print([f for f in flags if not f[5]][:10])
