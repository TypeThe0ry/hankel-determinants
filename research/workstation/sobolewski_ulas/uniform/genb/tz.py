import sys; from lib import *
from fractions import Fraction as Fr
b=int(sys.argv[1]); setb(b); c=b-1; J=int(sys.argv[2]); Q=int(sys.argv[3])
def cpow(r):
    if r==0: return False
    r=abs(Fr(r))
    while r.numerator%c==0: r/=c
    while r.denominator%c==0: r*=c
    return r==1
bad=0;cnt=0
for j in range(J):
  for q in range(0,Q):
    D=lambda p:DS(j,p)[0]; D1=lambda p:DS(j+1,p)[0]
    cases=[]
    # tau=0
    for rho,p in ((2,q),(b-1,q+1)):
      cases.append((0,rho, hT(j,q+1)[1]*G(j,q)**2*D(p)**(b-3)))
    for tau in range(3,b):
      m=b-tau
      cases.append((tau,m+2, hT(j+1,q+1)[1]*D(q+1)**m*G(j+1,q)**2*D1(q)**(tau-3)))
      if b-1!=m+2: cases.append((tau,b-1, hT(j+1,q+1)[1]*D(q+1)**m*G(j+1,q)**2*D1(q+1)**(tau-3)))
    for tau,rho,pred in cases:
      k=b*j+tau;n=b*q+rho
      if k==0 and n<=1: continue
      h,T=hT(k,n); cnt+=1
      ok = T==0 and ((pred==0 and h==0) or (pred!=0 and h!=0 and cpow(Fr(h,pred))))
      if not ok: bad+=1; print('bad',tau,rho,j,q,h,T,pred)
print(b,'cnt',cnt,'bad',bad)
