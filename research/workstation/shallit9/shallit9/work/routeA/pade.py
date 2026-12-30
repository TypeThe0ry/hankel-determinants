# CF of G(z)=sum a_i z^{-i-1} mod p; denominators q_n (deg n if all H_n(0)!=0); test relations with Mahler structure
import sympy as sp, sys
p=2**31-1
s={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
u=[1]
while len(u)<1<<10: u=[b for c in u for b in s[c]]
Nmax=300
z=sp.symbols('z')
# Euclid on polynomials: G = A/B with A=sum a_i z^{L-1-i}, B=z^L, truncated; partial quotient degrees give normality
L=2*Nmax
A=sp.Poly(sum(u[i]*z**(L-1-i) for i in range(L)),z,modulus=p); B=sp.Poly(z**L,z,modulus=p)
qs=[sp.Poly(1,z,modulus=p)]; qprev=sp.Poly(0,z,modulus=p); qcur=qs[0]
degs=[]
r0,r1=B,A
while r1.degree()>=L-Nmax*2+4 and len(degs)<Nmax:
    q,r=sp.div(r0,r1)
    degs.append(q.degree())
    qprev,qcur=qcur,q*qcur+qprev
    qs.append(qcur); r0,r1=r1,r
print("partial quotient degrees (first 120, all 1 => H_n(0)!=0):",set(degs[:Nmax-5]),len(degs))
def sub2(P): return sp.Poly(P.as_expr().subs(z,z**2),z,modulus=p)
for n in (3,5,8,12,20,33):
    if 2*n<len(qs):
        g=sp.gcd(qs[2*n],sub2(qs[n]))
        print("n",n,"deg gcd(q_2n(z),q_n(z^2))=",g.degree())
# also gcd(q_m, q_n) pairs and mod relation: does q_{2n}(z) divide/relate q_n(z)q_n(-z)?
for n in (3,5,8,12,20):
    g=sp.gcd(qs[2*n],qs[n]*sp.Poly(qs[n].as_expr().subs(z,-z),z,modulus=p))
    print("n",n,"deg gcd(q_2n, q_n(z)q_n(-z))=",g.degree())
