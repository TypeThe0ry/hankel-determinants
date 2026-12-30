from flint import fmpq, fmpq_poly, fmpz_mat
from fractions import Fraction as F
def levels(n):
    """returns list of (k, r_k, type, E_k, c_k) for k=K..0"""
    N=n-1; K=N.bit_length()-1; b=[(N>>i)&1 for i in range(K+1)]
    out=[]; r=0; nk=n
    for k in range(K,-1,-1):
        r = r+1 if (k<K and b[k]==b[k+1]) else 1
        if k==0 or b[k-1]==b[k]:
            E=2**k; c=F(2)**(2*nk-3*2**k-1)*(-1 if nk in (2,4) else 1); out.append((k,r,'b',E,c)); nk-=2**k
        else:
            E=2*nk-2**(k+1)-1; c=F((-1)**nk); out.append((k,r,'a',E,c)); nk=2**(k+1)-nk+1
    assert nk==1
    return out
def H_closed(n,t):
    """t a Fraction (not 0, not 2*root of unity)"""
    lv=levels(n); G=F(1); R=F(0)
    for k,r,typ,E,c in lv:
        u=t**k*(t**r-2**r)/2**(r-1)
        G*=c*u**E; R+=F(2)**(r-1)*t**k/(t**r-2**r)
    return (-1)**n*G*R
def s(n,t):
    v=F(0); j=0
    while n:
        if n&1: v+=t**j
        n>>=1; j+=1
    return v
if __name__=="__main__":
    ok=True
    for n in range(2,301):
        d=int(fmpz_mat(n,n,[bin(i+j).count('1') for i in range(n) for j in range(n)]).det())
        if H_closed(n,F(1))!=d: ok=False; print('FAIL t=1',n); break
    print('closed form = det for t=1, 2<=n<=300:',ok)
    from sympy import Matrix, Rational
    ok=True
    for t in (F(3),F(-1,2),F(5,3)):
        for n in range(2,41):
            M=Matrix(n,n,lambda i,j: Rational(s(i+j,t).numerator,s(i+j,t).denominator))
            d=M.det(method='bareiss')
            if F(int(d.p),int(d.q))!=H_closed(n,t): ok=False; print('FAIL',t,n); break
    print('closed form = det for t=3,-1/2,5/3, n<=40:',ok)
    print([int(H_closed(n,F(1))) for n in range(2,17)])
