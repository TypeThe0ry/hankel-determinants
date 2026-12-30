"""Checks for Section 4: factorisations of H(5,t), H(7,t), H(13,t) (exact, SymPy) and vanishing of
det[s_t(i+j)] modulo primes p at roots of the factors for the families
(110)^j, (100)^j, (1100)^j, (1100)^j 11 (n-1 in binary), up to n = 820, with nonzero controls at n+1.
Direct determinants only (no run formula)."""
import sympy as sp
from flint import nmod_mat
t=sp.symbols('t')
def s_poly(m):
    e=0; j=0
    while m:
        if m&1: e+=t**j
        m>>=1; j+=1
    return e
def H(n): return sp.factor(sp.Matrix(n,n,lambda i,j: s_poly(i+j)).det())
print('H(5,t) =',H(5)); print('H(7,t) =',H(7)); h13=H(13); print('H(13,t) =',h13)
assert sp.rem(sp.expand(h13), sp.expand((t**2+1)*(t**2+2*t+2)), t)==0
def roots_mod(f,p):
    P=sp.Poly(f,t,modulus=p)
    return [r for r in range(p) if P.eval(r)%p==0]
def s_mod(m,r,p):
    e=0;pw=1
    while m:
        if m&1: e=(e+pw)%p
        m>>=1; pw=pw*r%p
    return e
def detmod(n,r,p):
    return nmod_mat(n,n,[s_mod(i+j,r,p) for i in range(n) for j in range(n)],p).det()
fams=[('110',None,t**2+t+2),('100',None,t**3+3*t**2+2*t+2),('1100',None,t**2+2*t+2),('1100','11',t**2+2*t+2)]
for p in (30011,30013,1000003):
    for u,tail,f in fams:
        rs=roots_mod(f,p)
        if not rs: continue
        r=rs[0]; out=[]
        for j in range(0 if tail else 1,6):
            w=u*j+(tail or '')
            if not w: continue
            n=int(w,2)+1
            if n>820: break
            d=detmod(n,r,p); dc=detmod(n+1,r,p)
            assert d==0 and dc!=0,(u,tail,n,p)
            out.append(n)
        print('p=%d u=%s%s f=%s root=%d zeros at n=%s (controls n+1 nonzero)'%(p,u,'+'+tail if tail else '',f,r,out))
print('all checks passed')
