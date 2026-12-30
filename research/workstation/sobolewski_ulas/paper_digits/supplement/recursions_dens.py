# Section 10 (digit b-3, b=6,8): factored recursion polynomials and the interval facts used in Lemma intb3.
import sys, sympy as sp
from dens_tables import tables
x=sp.symbols('x'); d0,t0,d1,t1=sp.symbols('d0 t0 d1 t1')
def P(c,dx,dy): return sp.expand(sum(sp.Rational(c[i][j].numerator,c[i][j].denominator)*d0**i*t0**(dx-i)*d1**j*t1**(dy-j) for i in range(dx+1) for j in range(dy+1) if c[i][j]))
def rng(f,a,b):
    den=sp.denom(sp.together(f)); assert not [r for r in sp.real_roots(sp.Poly(den,x)) if a<=r<=b], 'pole in I'
    cr=[r for r in sp.real_roots(sp.Poly(sp.numer(sp.together(sp.diff(f,x))),x)) if a<=r<=b]
    vals=[f.subs(x,a),f.subs(x,b)]+[f.subs(x,r) for r in cr]
    return min(vals,key=float),max(vals,key=float),len(cr)
for b in (6,8):
    a=b-3; tabs=tables(b,a); print('==== b=%d a=%d'%(b,a))
    maps=set()
    for rho in range(b):
        A,A1,C,C1=tabs[rho]; a0=P(*A); a1=P(*A1); c0=P(*C); c1=P(*C1)
        tau=sp.factor(a1-a0); Cf=sp.factor(c0); E=sp.factor(c1-c0)
        sub={d0:x,t0:1,d1:x,t1:1}
        xn=sp.factor(sp.cancel((a0/(a1-a0)).subs({d0:x,t0:1,d1:sp.Symbol('y'),t1:1})))
        inc=sp.factor(sp.cancel((-E/Cf).subs({d0:x,t0:1,d1:sp.Symbol('y'),t1:1})))
        print('rho',rho,'\n  tau =',tau,'\n  C   =',Cf,'\n  x_new =',xn,'\n  increment =',inc)
        maps.add(xn.subs(sp.Symbol('y'),x))
    I={6:(sp.Rational(-1,2),sp.Rational(1,6)),8:(sp.Rational(-1,10),sp.Rational(1,10))}[b]
    for f in maps:
        if f.free_symbols:
            lo,hi,nc=rng(f,*I); print('  map',f,': image of I =[%s,%s] (critical points in I: %d) inside I:'%(sp.N(lo,4),sp.N(hi,4),nc), I[0]<=lo and hi<=I[1])
        else: print('  constant',f,'in I:',I[0]<=f<=I[1])
