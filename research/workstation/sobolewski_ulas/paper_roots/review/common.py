# Independent referee helpers (not derived from the supplement)
from flint import fmpz_poly, fmpq_poly, fmpz
T = fmpz_poly([0,1])
def S(v):  # weighted digit sum as polynomial in t
    c=[];j=0
    while v:
        c.append(v&1); v>>=1
    return fmpz_poly(c) if c else fmpz_poly([0])
def bareiss(M):
    n=len(M); M=[r[:] for r in M]; sign=1; prev=fmpz_poly([1])
    for k in range(n-1):
        if M[k][k]==0:
            p=next((r for r in range(k+1,n) if M[r][k]!=0),None)
            if p is None: return fmpz_poly([0])
            M[k],M[p]=M[p],M[k]; sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                num=M[i][j]*M[k][k]-M[i][k]*M[k][j]
                q,r=divmod(num,prev); assert r==0
                M[i][j]=q
        prev=M[k][k]
    return sign*M[n-1][n-1]
def H(n): return bareiss([[S(i+j) for j in range(n)] for i in range(n)])
def Gt(n): return bareiss([[S(i+j+1)-S(i+j) for j in range(n-1)]+[fmpz_poly([1])] for i in range(n)])
def depths(n):
    m=n-1; b=bin(m)[2:][::-1]; K=len(b)-1; lam=[0]*(K+1)
    for i in range(K,-1,-1):
        lam[i]=1 if i==K or b[i+1]!=b[i] else lam[i+1]+1
    return lam
def Ufrac(n):
    """U(n,t) as (numerator, denominator) in Z[t], common denominator prod (t^l-2^l)."""
    lam=depths(n); L=max(lam)
    den=[None]+[T**l-2**l for l in range(1,L+1)]
    D=fmpz_poly([1])
    for l in range(1,L+1): D*=den[l]
    N=fmpz_poly([0])
    for i,l in enumerate(lam):
        q,r=divmod(D,den[l]); assert r==0
        N+= T**i * 2**(l-1) * q
    return N,D
def v2(x):
    x=int(x)
    if x==0: return None
    k=0
    while x%2==0: x//=2;k+=1
    return k
def root_vals(coeffs):
    """2-adic valuations of roots (multiset as dict val->count) via lower Newton polygon of points (i,v(c_i))."""
    from fractions import Fraction as Fr
    pts=[(i,v2(c)) for i,c in enumerate(coeffs) if int(c)!=0]
    hull=[]
    for p in pts:
        while len(hull)>=2:
            (x1,y1),(x2,y2)=hull[-2],hull[-1]
            # remove middle if it lies on or above segment hull[-2]->p
            if (y2-y1)*(p[0]-x1) >= (p[1]-y1)*(x2-x1): hull.pop()
            else: break
        hull.append(p)
    out={}
    for (x1,y1),(x2,y2) in zip(hull,hull[1:]):
        val=Fr(y1-y2,x2-x1)   # root valuation = -slope
        out[val]=out.get(val,0)+(x2-x1)
    # roots equal to 0 (leading zeros in coefficients)
    if pts and pts[0][0]>0: out['zero']=pts[0][0]
    return out
