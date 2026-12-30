# Pade denominators q_n (deg<=n, q*F - p = O(x^{2n}), deg p<n) at normal indices, factored.
import sys
from flint import fmpz_mat, fmpq_poly, fmpz_poly, fmpq
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
b=int(sys.argv[1]); NM=int(sys.argv[2])
def normal(n):
    for d in (n,n-1,n-2):
        if d>=0:
            x=d; ok=True
            while x:
                if x%b not in (0,b-1): ok=False
                x//=b
            if ok: return True
    return False
for n in range(2,NM+1):
    if not normal(n): continue
    # unknown q_0..q_n ; equations coefficient x^{n+i}, i=0..n-1
    M=fmpz_mat(n,n+1,[sd(n+i-j,b) for i in range(n) for j in range(n+1)])
    X,nul=M.nullspace()
    assert nul==1
    v=[fmpq(int(X[j,0])) for j in range(n+1)]
    q=fmpq_poly(v); q=q/ q.coeffs()[0] if q.coeffs()[0]!=0 else q
    den=q.denom(); qz=fmpz_poly([int(c*den) for c in q.coeffs()])
    c,fs=qz.factor()
    # exact order
    N=2*n
    while True:
        coef=sum(v[j]*sd(N-j,b) for j in range(n+1))
        if coef!=0: break
        N+=1
    print(n,'deg',q.degree(),'order',N,'factors',[(str(f) if f.degree()<=6 else 'deg%d'%f.degree(),e) for f,e in fs])
