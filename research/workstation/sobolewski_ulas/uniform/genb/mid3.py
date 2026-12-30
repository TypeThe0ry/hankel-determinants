import sys; from lib import *
b=int(sys.argv[1]); setb(b); c=b-1
from fractions import Fraction as Fr
bad=0;cnt=0
for tau in range(1,b):
  m=b-tau
  for rho in sorted(set([2,m-1])):
    if not (2<=rho<=m-1): continue
    for j in range(4):
      for q in range(0,7):
        k=b*j+tau;n=b*q+rho
        h,T=hT(k,n)
        p=q if rho==2 else q+1
        if rho==2 and rho==m-1: p=None
        g=G(j,q); D1=DS(j+1,q)[0]; Dp=DS(j,q)[0] if rho==2 else DS(j,q+1)[0]
        pred=g**3*D1**tau*Dp**(m-3)
        cnt+=1
        if pred==0:
            if h!=0: bad+=1; print('pred0 h!=0',tau,rho,j,q)
            continue
        r=Fr(abs(h),abs(pred))
        # should be a power of c
        e=0
        while r.denominator==1 and r.numerator%c==0 and r!=0: r/=c; e+=1
        if r!=1: bad+=1; print('bad',tau,rho,j,q,h,pred)
        else: pass
        if T!=0: bad+=1; print('T!=0')
print(b,'cnt',cnt,'bad',bad)
