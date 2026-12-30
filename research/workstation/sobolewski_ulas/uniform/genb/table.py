# For base b, k=b*j+tau, n=b*q+rho: classify h,T. Report for each (tau,rho):
#  - T==0 always?  - if T!=0: is theta - theta^{(j+1)}_{q'} (q'=q or q+1) affine in sigmas? (exact fit)
import flint, sys, itertools
from fractions import Fraction as Fr
from collections import defaultdict
b=int(sys.argv[1]); c=b-1; J=int(sys.argv[2]); Q=int(sys.argv[3])
def nu(z):
    v=0
    while z%b==0: z//=b; v+=1
    return v
def sb(z):
    r=0
    while z: r+=z%b; z//=b
    return r
w=lambda z:1+nu(z)
from functools import lru_cache
@lru_cache(None)
def hT(k,n):
    if n==0: return (1,0)
    A=flint.fmpz_mat(n,n,[sb(i+j+k) for i in range(n) for j in range(n)])
    B=flint.fmpz_mat(n+1,n+1,[(sb(i+j+k) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return (int(A.det()),-int(B.det()))
@lru_cache(None)
def DS(t,n):
    if n==0: return (1,0)
    A=flint.fmpz_mat(n,n,[w(i+j+t+1) for i in range(n) for j in range(n)])
    B=flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return (int(A.det()),-int(B.det()))
def sig(t,n):
    D,S=DS(t,n); return Fr(S,D) if D else None
def th(k,n):
    h,T=hT(k,n); return Fr(h,T) if T else None
res=defaultdict(list)
for tau in range(b):
  for rho in range(b):
    rows=[]; zeroT=True
    for j in range(0 if tau else 1,J):
      for q in range(1,Q):
        k=b*j+tau; n=b*q+rho
        h,T=hT(k,n)
        if T==0: continue
        zeroT=False
        feats=[sig(j,q),sig(j,q+1),sig(j+1,q),sig(j+1,q+1)]
        for qq in (q,q+1):
          t0=th(j+1 if tau else j,qq)
          rows.append((qq-q,feats,th(k,n),t0))
    if zeroT: print((tau,rho),'T==0 always'); continue
    found=None
    for off in (0,1):
      R=[r for r in rows if r[0]==off and r[3] is not None and None not in r[1]]
      if len(R)<8: continue
      import sympy
      a=sympy.symbols('a0:5')
      eqs=[sympy.Eq(r[2]-r[3], a[0]+sum(a[i+1]*r[1][i] for i in range(4))) for r in R[:12]]
      sol=sympy.solve(eqs,a,dict=True)
      if sol:
        s=sol[0]
        ok=all(r[2]-r[3]==s.get(a[0],a[0])+sum(s.get(a[i+1],0)*r[1][i] for i in range(4)) for r in R)
        if ok: found=(off,s); break
    print((tau,rho),'theta-type' if found else 'other', found)
