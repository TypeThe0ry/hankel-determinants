# Checks for the upper-bound argument: (1) the exchange identity U((r,1))-U((1,r)) = -t^q a_r numerically;
# (2) for small primes r, the primitive part of N(2^r - zeta^r) divides the denominator of N(a_r) and exceeds ((2^r-1)/(3r))^phi.
import cmath, random
from sympy import cyclotomic_poly, symbols, Poly, resultant, factorint, Rational, totient, isprime, rem, invert
x=symbols('x')
def U_of_comp(comp,t):  # comp bottom-first run lengths
    u=0; q=0
    for r in comp:
        V=sum(t**(r-l)*2**(l-1)/(t**l-2**l) for l in range(1,r+1))
        u+=t**q*V; q+=r
    return u
def V(r,t): return sum(t**(r-l)*2**(l-1)/(t**l-2**l) for l in range(1,r+1))
def a(r,t): return (1-t**r)*V(1,t)-(1-t)*V(r,t)
random.seed(1); mx=0
for d in (2,3,4,5,6):
  z=cmath.exp(2j*cmath.pi/d)
  for trial in range(200):
    r=random.randint(2,9); pre=[random.randint(1,5) for _ in range(random.randint(0,4))]; post=[random.randint(1,5) for _ in range(random.randint(0,4))]
    q=sum(pre)
    diff=U_of_comp(pre+[r,1]+post,z)-U_of_comp(pre+[1,r]+post,z)
    mx=max(mx,abs(diff+z**q*a(r,z)))
print('swap identity max err',mx)
# exact: norm of a_r in Q(zeta_d); denominators
for d in (2,3,4):
  Phi=Poly(cyclotomic_poly(d,x),x); ph=int(totient(d))
  def red(p): return Poly(p,x).rem(Phi)
  for r in [p for p in range(3,30) if isprime(p) and p> d**ph]:
    # a_r = num/den as polys; compute norm via resultant of numerator and denominator separately
    from sympy import together, fraction
    expr=(1-x**r)*Rational(1)/(x-2) - (1-x)*sum(x**(r-l)*2**(l-1)/(x**l-2**l) for l in range(1,r+1))
    num,den=fraction(together(expr))
    Nn=resultant(Phi.as_expr(),num,x); Nd=resultant(Phi.as_expr(),den,x)
    Nr=Rational(Nn,Nd)
    # primitive part of N(Phi_r(2/zeta)) ~ N(2^r - zeta^r)/N(2-zeta) / r-part
    A=abs(resultant(Phi.as_expr(), x**r-2**r, x)); B=abs(resultant(Phi.as_expr(), x-2, x))
    prim=1
    for p,e in factorint(A).items():
        if p in (2,) : continue
        # p has a prime ideal with ord r iff some root z mod p ... approximate: p not dividing N(z^l-2^l) for l<r
        if all(resultant(Phi.as_expr(), x**l-2**l, x)%p for l in range(1,r)): prim*=p**e
    denom=Nr.q
    print(d,r,'prim part divides den(N a_r):', denom%prim==0, ' prim>=bound:', prim**(1/ph) >= (2**r-1)/(3*r), round(prim**(1/ph)), round((2**r-1)/(3*r),1))
