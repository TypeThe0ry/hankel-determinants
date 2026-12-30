from sympy import *
x,mu,th,t,tp,r,W,b=symbols('x mu vartheta t tp r W beta')
D=tp-t; c=2
Pi=1-2*t+th-b+(b-2*D-2*W)/(r+1)
def gen(sq,thq1,bp,Dp,rp,Wp): return x+2*mu-3-mu**2/2*sq+thq1+(bp-mu**2/c*Dp-2*mu/c*Wp)/(rp+1)
M=1+3*t; Mp=1+3*tp
# q=3u
e0=gen(1-1/M, Pi+1+t/2, (b*r+2*D+2*W)/(r+1), 1/M, M*(r+1)/D, W/D+c)
# q=3u+2
e2=gen(1, th-b+2-Rational(3,2)*tp, Pi-1+2*tp-th+b, -1/Mp, -D*r/(Mp*(r+1)), (W-c*D*r)/(Mp*(r+1)))
for e in (e0,e2):
    e=factor(simplify(e)); print(e); print()
    n,d=fraction(together(e-x-th)); print('num',factor(n)); print('den',factor(d)); print('----')
