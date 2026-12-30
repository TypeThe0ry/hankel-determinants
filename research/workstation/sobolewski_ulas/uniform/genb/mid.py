import sys; from lib import *
b=int(sys.argv[1]); setb(b); c=b-1
from sympy import factorint
for tau in range(1,b):
  m=b-tau
  for rho in range(2,m):
    print('tau,rho',tau,rho)
    for j in range(4):
      for q in range(1,8):
        k=b*j+tau;n=b*q+rho
        h,T=hT(k,n)
        if h==0: continue
        vals=dict(Dq=DS(j,q)[0],Dq1=DS(j,q+1)[0],Gq=G(j,q),T1q=hT(j+1,q)[1],T1q1=hT(j+1,q+1)[1],D1q=DS(j+1,q)[0])
        print(j,q,h,T,vals)
