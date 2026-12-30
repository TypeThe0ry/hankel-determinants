import sys; from lib import *
b=int(sys.argv[1]); setb(b); c=b-1
from fractions import Fraction as Fr
for tau in range(1,b):
  m=b-tau
  for rho in range(2,m):
    res=set(); nz=0;tot=0
    for j in range(4):
      for q in range(1,7):
        k=b*j+tau;n=b*q+rho
        h,T=hT(k,n); tot+=1
        g=G(j,q); D1=DS(j+1,q)[0]; Dq=DS(j,q)[0]; Dq1=DS(j,q+1)[0]
        base=g**3*D1
        if h!=0: nz+=1
        if base==0: res.add(('base0',h==0)); continue
        r=Fr(h,base)
        # factor power of c
        import math
        res.add(('T0',T==0,'ratio', r))
    print(tau,rho,'nz',nz,tot, sorted(set(x[:2] for x in res)), [x[3] for x in res if x[0]=='T0'][:8])
