import flint, sys
from fractions import Fraction as Fr
from collections import Counter
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
def s3(z):
    r=0
    while z: r+=z%3; z//=3
    return r
w=lambda z:1+nu3(z); c=2
def det(n,f): return 1 if n==0 else int(flint.fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)]).det())
def adj1(n,f):
    if n==0: return 0
    return -int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]).det())
def bord(n,f): return int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
TM,NM=int(sys.argv[1]),int(sys.argv[2]); C=Counter()
for m in range(1,TM):
  Wm=lambda i,j:w(i+j+m); Wp=lambda i,j:w(i+j+m+1); H=lambda i,j:s3(i+j+m)
  for q in range(1,NM):
    d,e=det(q,Wm),det(q+1,Wm); S0,S1=adj1(q,Wm),adj1(q+1,Wm); G=bord(q,Wm)
    h0,h1=det(q,H),det(q+1,H); T0,T1=adj1(q,H),adj1(q+1,H); ga=bord(q,H)
    Dp,Sp=det(q,Wp),adj1(q,Wp)
    Phi=d*T1+c*e*T0
    if 0 in (d,e,T0,T1,Phi): continue
    s0,s1,vs=Fr(S0,d),Fr(S1,e),Fr(Sp,Dp); th0,th1=Fr(h0,T0),Fr(h1,T1)
    X1,X2=Fr(d*T1,Phi),Fr(c*e*T0,Phi)
    for mu,x in ((2,1+s0/2),(2,1+s1/2),(1,2+vs/2)):
      P=d*h1+c*e*h0+((x+2*mu-3)*d-Fr(mu*mu,c)*S0)*T1+c*((x+2*mu-3)*e-Fr(mu*mu,c)*S1)*T0-2*mu*G*ga
      k=3*mu-Fr(mu*mu,2)
      f1=x-3+k*vs+th1+2*(1-Fr(3,2)*vs)**2/(s1-vs)
      f0=x-3+k*vs+th0+2*(1-Fr(3,2)*vs)**2/(s0-vs)
      C[(P/Phi==f1, P/Phi==f0, X1*s0+X2*s1==vs)]+=1
print(C)
