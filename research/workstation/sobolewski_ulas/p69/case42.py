import sympy as sp, sys
from symred import *
b,a=int(sys.argv[1]),int(sys.argv[2])
h=lambda s: 1 if s%b==a else 0
kz=lambda s: h(s)-2*h(s-1)+h(s-2)
def e(s):
    if s==b-1: return -(1 if a==b-1 else 0)
    t=s%b; return (1 if t==a-1 else 0)-(1 if t==a else 0)
# D-recursion: classes 0..b-1, P[r,r']=[r+r'=b-1], K[r,r']=e(r+r')
PD=sp.Matrix(b,b,lambda r,s:1 if r+s==b-1 else 0); KD=sp.Matrix(b,b,lambda r,s:e(r+s)); J=sp.ones(b,b)
# Z: classes 1..b-1 (index r-1)
m=b-1
PZ=sp.Matrix(m,m,lambda i,j:(1 if i+j+2==b else 0)-(1 if i+j+2==b+1 else 0)); KZ=sp.Matrix(m,m,lambda i,j:kz(i+j+2))
w=sp.Matrix([h(r)-h(r-1) for r in range(1,b)])
X=sp.Symbol('x'); Y=sp.Symbol('y')
def ratio(num,den):  # in x=d0/t0, y=d1/t1
    r=sp.factor(sp.simplify(num/den)); return sp.factor(r.subs({d0:X*t0,d1:Y*t1}))
for rho in range(b):
    T=[r for r in range(b) if r>=rho]   # classes of size q (W = W_{q+1})
    dd=to_inv(R(PD,KD,T),b); tt=to_inv(R(PD,KD+J,T),b)-dd
    TZ=[r-1 for r in range(1,b) if r>=rho]
    dz=to_inv(R(PZ,KZ,TZ),m); wz=to_inv(R(PZ,KZ+w*w.T,TZ),m)-dz
    print('rho',rho,'| delta=',sp.factor(dd),'| tau=',sp.factor(tt))
    print('      x_new =',ratio(dd,tt),'  inc =',ratio(-wz,dz), '  detZ=',sp.factor(dz))
