# exact check of the 2-adic valuation of S(n) = sum_k (2 zeta)^k/(zeta^{r_k}-1) in Q(zeta_d), all runs of n-1 shorter than d
from sympy import Poly, symbols, cyclotomic_poly, invert, resultant, totient, Rational, ZZ, QQ
from fractions import Fraction as F
import sys
x=symbols('x')
def runs_r(N):
    K=N.bit_length()-1; b=[(N>>i)&1 for i in range(K+1)]; r=[0]*(K+1); c=0
    for k in range(K,-1,-1):
        c = c+1 if (k<K and b[k]==b[k+1]) else 1
        r[k]=c
    return r
def v2(q):
    q=F(q); n,dn=q.numerator,q.denominator; v=0
    while n%2==0: n//=2; v+=1
    while dn%2==0: dn//=2; v-=1
    return v
def theta(d,r):
    from math import gcd
    o=d//gcd(d,r)
    if o&(o-1)==0: return F(2,o)   # order 2^b: 1/2^(b-1)
    return F(0)
for d in [int(a) for a in sys.argv[1:]]:
    Phi=Poly(cyclotomic_poly(d,x),x,domain=QQ); phi=int(totient(d))
    a=0; dd=d
    while dd%2==0: dd//=2; a+=1
    inv={r:Poly(invert(Poly(x**r-1,x,domain=QQ).rem(Phi),Phi),x,domain=QQ) for r in range(1,d)}
    cnt=0; ties=0; bad=0
    for n in range(2,2049):
        r=runs_r(n-1)
        if max(r)>=d: continue
        S=Poly(0,x,domain=QQ)
        for k,rk in enumerate(r):
            S=(S+Poly((2*x)**k,x,domain=QQ)*inv[rk]).rem(Phi)
        nrm=resultant(Phi.as_expr(),S.as_expr(),x)
        assert nrm!=0
        val=F(v2(F(int(nrm.p),int(nrm.q))),phi)
        t0=theta(d,r[0])
        if t0>0: pred=-t0
        elif len(r)>1 and theta(d,r[1])==1:
            ties+=1
            pred = F(0) if dd!=3 else F(2,2**a)
        else: pred=F(0)
        cnt+=1
        if pred!=val: bad+=1; print('MISMATCH d',d,'n',n,'val',val,'pred',pred)
    print('d',d,'checked',cnt,'tie cases',ties,'mismatches',bad,flush=True)
