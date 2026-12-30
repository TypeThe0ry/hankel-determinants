# rc.py: self-contained exact quantities for the referee checks (base 3, c=2).
from functools import lru_cache
from flint import fmpz_mat, fmpq
B=3; C=2
def nu(x):
    k=0
    while x%B==0: x//=B; k+=1
    return k
def s3(x):
    t=0
    while x: t+=x%B; x//=B
    return t
def w(x): return 1+nu(x)
def fW(t): return lambda i,j: w(i+j+t+1)
def fH(k): return lambda i,j: s3(i+j+k)
@lru_cache(None)
def _DS(kind,par,n):
    f=fW(par) if kind=='W' else fH(par)
    if n==0: return (1,0)
    A=[[f(i,j) for j in range(n)] for i in range(n)]
    M=fmpz_mat(n,n,[x for r in A for x in r])
    Bm=fmpz_mat(n+1,n+1,[(A[i][j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return (int(M.det()), int(-Bm.det()))
@lru_cache(None)
def _bord(kind,par,n):
    f=fW(par) if kind=='W' else fH(par)
    return int(fmpz_mat(n+1,n+1,[(f(i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
def D(t,n): return _DS('W',t,n)[0]
def S(t,n): return _DS('W',t,n)[1]
def G(t,n): return _bord('W',t,n)
def h(k,n): return _DS('H',k,n)[0]
def T(k,n): return _DS('H',k,n)[1]
def gam(k,n): return _bord('H',k,n)
def sig(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else None
def th(k,n):
    tt=T(k,n); return fmpq(h(k,n),tt) if tt else None
def pair(m,q):
    """quantities of the pair of level m at q"""
    d=D(m-1,q); e=D(m-1,q+1); T0=T(m,q); T1=T(m,q+1)
    Phi=d*T1+C*e*T0
    return dict(d=d,e=e,T0=T0,T1=T1,Phi=Phi,G=G(m-1,q),g=gam(m,q),S0=S(m-1,q),S1=S(m-1,q+1),h0=h(m,q),h1=h(m,q+1))
def P(m,q,mu,x):
    p=pair(m,q)
    return (p['d']*p['h1']+C*p['e']*p['h0']+((x+2*mu-3)*p['d']-fmpq(mu*mu*p['S0'],C))*p['T1']
            +C*((x+2*mu-3)*p['e']-fmpq(mu*mu*p['S1'],C))*p['T0']-2*mu*p['G']*p['g'])
def inD(x):
    if x<0: return False
    while x:
        if x%B not in (0,B-1): return False
        x//=B
    return True
