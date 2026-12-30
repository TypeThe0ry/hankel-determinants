# (b,a)=(4,1): checks for the density-zero argument.
from fractions import Fraction as F
import random, sys
phi=lambda x:(x*x+1)/(x*x+4*x-2)
g0=lambda x:F(0) if x is None else -(2*x+1)/((x-2)*(x*x+2*x+2))
g2=lambda x:F(1,2) if x is None else x/(2*x+1)
def v(x,p):
    n,d=x.numerator,x.denominator;k=0
    if n==0: return 10**9
    while n%p==0:n//=p;k+=1
    while d%p==0:d//=p;k-=1
    return k
# x_q for q<=Q via recursion x_{4q}=x_q/4, x_{4q+1}=phi(x_q), x_{4q+2}=-1/3, x_{4q+3}=phi(x_{q+1}); x_0=inf, x_1=1
Q=int(sys.argv[1]) if len(sys.argv)>1 else 200000
x=[None,F(1)]
for k in range(2,Q+2):
    q,r=divmod(k,4)
    if r==0: x.append(x[q]/4)
    elif r==1: x.append(phi(x[q]))
    elif r==2: x.append(F(-1,3))
    else: x.append(phi(x[q+1]))
bad=0
for k in range(1,Q+2):
    t=x[k]
    ok3 = (v(t,3)==0 and (t.numerator*pow(t.denominator,-1,3))%3==1) or (v(t,3)==-1 and (t.numerator*pow(t.denominator//3,-1,3))%3==2)
    if not ok3 or v(t,2)>1 or t in (F(2),F(-1,2)): bad+=1
print('x_q, 1<=q<=%d: invariant violations'%(Q+1),bad, ' distinct consecutive:', all(x[k]!=x[k+1] for k in range(1,Q+1)))
# theta_n by the recursion along the digits of m=n-1 (theta_1=0)
def theta(n):
    th=F(0); chain=[]
    while n>1:
        q,r=divmod(n,4)
        inc = g0(x[q]) if r in (0,1) else (g2(x[q]) if r==2 else g2(x[q+1]))
        th+=inc; n=(n+3)//4
    return th
# window identity: digits (top->bottom) 1,2,a,1,2 with a in {0,1}: theta differs by Delta
Delta=F(-911,910)-F(-28,9)
random.seed(5); errs=0
for trial in range(300):
    hi=random.randrange(1,4**2); lo=random.randrange(0,4**2)
    def mk(a): 
        m=hi
        for d in (1,2,a,1,2): m=4*m+d
        m=m*4**2+lo; return m
    m0,m1=mk(0),mk(1)
    assert m1+1<=4*Q
    d=theta(m0+1)-theta(m1+1)
    if d!=Delta: errs+=1
print('window identity errors',errs,' Delta=',Delta)
