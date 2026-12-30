import flint
from fractions import Fraction as Fr
from functools import lru_cache
B=None
def setb(b):
    global B; B=b; hT.cache_clear(); DS.cache_clear(); G.cache_clear(); gam.cache_clear()
def nu(z):
    v=0
    while z%B==0: z//=B; v+=1
    return v
def sb(z):
    r=0
    while z: r+=z%B; z//=B
    return r
w=lambda z:1+nu(z)
def bord(f,n):
    if n==0: return (1,0)
    A=flint.fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)])
    Bm=flint.fmpz_mat(n+1,n+1,[(f(i+j) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return (int(A.det()),-int(Bm.det()))
@lru_cache(None)
def hT(k,n): return bord(lambda z:sb(z+k),n)
@lru_cache(None)
def DS(t,n): return bord(lambda z:w(z+t+1),n)
@lru_cache(None)
def G(t,n):  # det[W_{(n+1)x n} | 1]
    M=flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if j<n else 1) for i in range(n+1) for j in range(n+1)])
    return int(M.det())
@lru_cache(None)
def gam(k,n):
    M=flint.fmpz_mat(n+1,n+1,[(sb(i+j+k) if j<n else 1) for i in range(n+1) for j in range(n+1)])
    return int(M.det())
def sig(t,n):
    D,S=DS(t,n); return Fr(S,D) if D else None
def P(mlev,mu,q,x):
    c=B-1
    d,Sd=DS(mlev-1,q); e,Se=DS(mlev-1,q+1); g=G(mlev-1,q)
    h0,T0=hT(mlev,q); h1,T1=hT(mlev,q+1); ga=gam(mlev,q)
    return d*h1+c*e*h0+((x+2*mu-B)*d-Fr(mu*mu,c)*Sd)*T1+c*((x+2*mu-B)*e-Fr(mu*mu,c)*Se)*T0-2*mu*g*ga
def Phi(mlev,q):
    c=B-1
    d,_=DS(mlev-1,q); e,_=DS(mlev-1,q+1); _,T0=hT(mlev,q); _,T1=hT(mlev,q+1)
    return d*T1+c*e*T0
