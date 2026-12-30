import sympy as sp
from fractions import Fraction as F
x=sp.symbols('x')
f1=(3*x**4+x**2-4*x+1)/(x**6+16*x**3-2*x**2+8*x-20); f2=-(x**2-4*x+1)/(4*x**3+5*x**2-8*x+21); f3=-1/(4*x-15)
seeds=[]
# x_4..x_7 from the recursion with x_0=inf, x_1=0: x_4=x_{8*0+4}=0, x_5=f3(x_1), x_6=f2(x_1), x_7=f1(x_1)
x1=sp.Integer(0)
seeds=[sp.Integer(0), f3.subs(x,x1), f2.subs(x,x1), f1.subs(x,x1)]
print('seeds',seeds)
def rng(f,a,b):
    d=sp.numer(sp.together(sp.diff(f,x)))
    den=sp.denom(sp.together(f))
    assert not [r for r in sp.real_roots(sp.Poly(den,x)) if a<=r<=b], 'pole'
    cr=[r for r in sp.real_roots(sp.Poly(d,x)) if a<=r<=b]
    vals=[f.subs(x,a),f.subs(x,b)]+[f.subs(x,r) for r in cr]
    return min(vals,key=lambda v:float(v)), max(vals,key=lambda v:float(v))
a,b=sp.Rational(-1,10),sp.Rational(1,10)
for f in (x/8,f1,f2,f3):
    lo,hi=rng(f,a,b); print(sp.N(lo),sp.N(hi), a<=lo and hi<=b)
for name,e in [('u/8=f1',x/8-f1),('f1=f2',f1-f2),('f2=f3',f2-f3),('cubicC',x**3+3*x**2-3*x+1),('quartC',x**4+2*x**2-4*x+2),('sextT',x**6+16*x**3-2*x**2+8*x-20),('cubT',4*x**3+5*x**2-8*x+21)]:
    p=sp.Poly(sp.numer(sp.together(e)),x)
    print(name, sp.factor(p.as_expr()), 'real roots in [a,b]:',[sp.N(r) for r in sp.real_roots(p) if a<=r<=b])
