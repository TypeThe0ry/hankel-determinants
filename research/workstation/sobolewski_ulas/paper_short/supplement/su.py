from flint import fmpq_poly, fmpq, fmpq_mat
from functools import lru_cache
import sys
sys.setrecursionlimit(10000)
T=fmpq_poly([0,1])
def sw(n,w):
    s=0; j=0
    while n:
        if n&1: s=s+w[j]
        n>>=1; j+=1
    return s
def det_poly(rows):
    # determinant of matrix of fmpq_poly via evaluation/interpolation-free: use fraction-free Bareiss on polys
    n=len(rows); M=[r[:] for r in rows]; prev=fmpq_poly([1]); sign=1
    for c in range(n-1):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return fmpq_poly([0])
        if p!=c: M[c],M[p]=M[p],M[c]; sign=-sign
        for r in range(c+1,n):
            for cc in range(c+1,n):
                M[r][cc]=(M[r][cc]*M[c][c]-M[r][c]*M[c][cc])//prev
        prev=M[c][c]
    return M[n-1][n-1]*sign
def direct(n,w):
    Z=fmpq_poly([0]); O=fmpq_poly([1])
    Hm=[[Z+sw(i+j,w) for j in range(n)] for i in range(n)]
    Gm=[[ (Z+sw(i+j+1,w)-sw(i+j,w)) if j<n-1 else O for j in range(n)] for i in range(n)]
    return det_poly(Hm),det_poly(Gm)
@lru_cache(maxsize=None)
def hg(n,j):
    # weights (1,t,...,t^k, x) with x=t^(k+1+j)/2^j, 2^k<n<=2^(k+1)
    k=(n-1).bit_length()-1
    if n<5:
        w=[T**i for i in range(k+1)]+[T**(k+1+j)*fmpq(1,2**j)]+[fmpq_poly([0])]*3
        if n==1: w=[fmpq_poly([1]),T**(1+j)*fmpq(1,2**j)]+[fmpq_poly([0])]*3
        return direct(n,w)
    x=T**(k+1+j)*fmpq(1,2**j); wk=T**k; u=x-2*wk; sg=(-1)**n
    if n<=3*2**(k-1):
        m=2**(k+1)-n+1; h,g=hg(m,0); e=2*n-2**(k+1)-1
        return sg*u**(e-1)*(-u*h+sg*wk*wk*g), sg*u**e*g
    else:
        m=n-2**k; h,g=hg(m,j+1); c=fmpq(2)**(2*n-3*2**k-1)
        return c*u**(2**k-1)*(u*h+sg*wk*wk*g), c*u**(2**k)*g
if __name__=="__main__":
    ok=True
    for n in range(1,26):
        w=[T**i for i in range(8)]
        d=direct(n,w); r=hg(n,0)
        if d!=r: ok=False; print('MISMATCH',n,d[0],r[0])
    print('recursion matches direct for n<=25:',ok)
    print([int(hg(n,0)[0](fmpq(1))) for n in range(1,17)])
