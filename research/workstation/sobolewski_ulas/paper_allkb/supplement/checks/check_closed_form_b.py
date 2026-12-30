# Lemma Fform and Lemma pairall (general b), exact rational arithmetic: for 1<=m<M, 0<=q<Q, 1<=mu<b and a few x.
import sys; from lib import *
from fractions import Fraction as Fr
b=int(sys.argv[1]); setb(b); c=b-1; M=int(sys.argv[2]); Q=int(sys.argv[3])
bad=0; cnt=0
for m in range(1,M):
  for q in range(0,Q):
    d=DS(m-1,q)[0]; e=DS(m-1,q+1)[0]; g=G(m-1,q); Dp,Sp=DS(m,q)
    h0,T0=hT(m,q); h1,T1=hT(m,q+1)
    ph=Phi(m,q)
    ok = ph==c**q*g*Dp
    for mu in range(1,b):
      for x in (Fr(0),Fr(1),Fr(7,3)):
        kap=Fr(mu*(2*b-mu),c)
        ok = ok and P(m,mu,q,x)==d*h1+c*e*h0+c**q*g*((x-b)*Dp+kap*Sp)
        if ph!=0:
          vs=Fr(Sp,Dp)
          for i,(hi,Ti,si) in enumerate(((h0,T0,sig(m-1,q)),(h1,T1,sig(m-1,q+1)))):
            if Ti!=0:
              rhs=x-b+kap*vs+Fr(hi,Ti)+c*(1-Fr(b,c)*vs)**2/(si-vs)
              ok = ok and P(m,mu,q,x)/ph==rhs
    cnt+=1
    if not ok: bad+=1; print('BAD',m,q)
print('b=%d M=%d Q=%d cases=%d bad=%d'%(b,M,Q,cnt,bad))
