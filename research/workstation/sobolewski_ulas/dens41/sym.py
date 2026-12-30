import sys, sympy as sp
from rec import tables
b,a=int(sys.argv[1]),int(sys.argv[2])
tabs=tables(b,a)
d0,t0,d1,t1,x,y=sp.symbols('d0 t0 d1 t1 x y')
def P(c,dx,dy): return sp.expand(sum(sp.Rational(c[i][j].numerator,c[i][j].denominator)*d0**i*t0**(dx-i)*d1**j*t1**(dy-j) for i in range(dx+1) for j in range(dy+1) if c[i][j]))
for rho in range(b):
    A,A1,C,C1=tabs[rho]
    a0=P(*A); a1=P(*A1); c0=P(*C); c1=P(*C1)
    dl=sp.factor(a0); ta=sp.factor(a1-a0); Cc=sp.factor(c0); E=sp.factor(c1-c0)
    sub={d0:x,t0:1,d1:y,t1:1}
    print('rho',rho,'\n delta=',dl,'\n tau=',ta,'\n C=',Cc,'\n E=',E,'\n x_new=',sp.factor(sp.cancel((dl/ta).subs(sub))),'\n inc=',sp.factor(sp.cancel((-E/Cc).subs(sub))))
