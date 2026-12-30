import flint
from fractions import Fraction as Fr
from functools import lru_cache
def sb(z,b):
    s=0
    while z: s+=z%b; z//=b
    return s
def nu(m,b):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def w(m,b): return 1+nu(m,b)
def det(M):
    n=len(M)
    if n==0: return 1
    return int(flint.fmpz_mat(n,n,[int(x) for r in M for x in r]).det())
def bord(M):  # 1^T adj(M) 1
    n=len(M)
    if n==0: return 0
    B=[list(r)+[1] for r in M]+[[1]*n+[0]]
    return -det(B)
def Hm(k,r,s,b): return [[sb(i+j+k,b) for j in range(s)] for i in range(r)]
def Wm(t,r,s,b): return [[w(i+j+t+1,b) for j in range(s)] for i in range(r)]
@lru_cache(None)
def h(k,n,b): return det(Hm(k,n,n,b))
@lru_cache(None)
def T(k,n,b): return bord(Hm(k,n,n,b))
@lru_cache(None)
def gam(k,n,b): return det([r+[1] for r in Hm(k,n+1,n,b)])
@lru_cache(None)
def D(t,n,b): return det(Wm(t,n,n,b))
@lru_cache(None)
def S(t,n,b): return bord(Wm(t,n,n,b))
@lru_cache(None)
def G(t,n,b): return det([r+[1] for r in Wm(t,n+1,n,b)])
def P(m,mu,q,x,b):
    c=b-1
    d=D(m-1,q,b); e=D(m-1,q+1,b); g=G(m-1,q,b)
    h0=h(m,q,b); h1=h(m,q+1,b); T0=T(m,q,b); T1=T(m,q+1,b); ga=gam(m,q,b)
    return d*h1+c*e*h0+((x+2*mu-b)*d-Fr(mu*mu,c)*S(m-1,q,b))*T1+c*((x+2*mu-b)*e-Fr(mu*mu,c)*S(m-1,q+1,b))*T0-2*mu*g*ga
def Phi(m,q,b): c=b-1; return D(m-1,q,b)*T(m,q+1,b)+c*D(m-1,q+1,b)*T(m,q,b)
def sig(t,n,b): return Fr(S(t,n,b),D(t,n,b))
def cpow(r,c):
    """return (sign,e) if r=±c^e else None"""
    r=Fr(r)
    if r==0: return None
    s=1 if r>0 else -1; r=abs(r); e=0
    while r.numerator%c==0 and r!=1 and r.numerator>=c: r/=c; e+=1
    while r.denominator%c==0 and r!=1: r*=c; e-=1
    return (s,e) if r==1 else None
