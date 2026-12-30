exec(open('check_closed_form.py').read().split('TM,NM=')[0])
from collections import Counter
C=Counter()
def P(m,q,mu,x):
    Wm=lambda i,j:w(i+j+m); H=lambda i,j:s3(i+j+m)
    d,e=det(q,Wm),det(q+1,Wm); S0,S1=adj1(q,Wm),adj1(q+1,Wm); G=bord(q,Wm)
    h0,h1=det(q,H),det(q+1,H); T0,T1=adj1(q,H),adj1(q+1,H); ga=bord(q,H)
    return d*h1+c*e*h0+((x+2*mu-3)*d-Fr(mu*mu,c)*S0)*T1+c*((x+2*mu-3)*e-Fr(mu*mu,c)*S1)*T0-2*mu*G*ga
def chk(a,b):
    if a==0 or b==0: return a==b
    r=Fr(a)/Fr(b); r=abs(r)
    return r.denominator==1 and (r.numerator&(r.numerator-1))==0
for j in range(0,6):
  W0=lambda i,k:w(i+k+j+1); W1=lambda i,k:w(i+k+j+2); Hk=lambda kk:(lambda i,k:s3(i+k+kk))
  for q in range(0,12):
    d0,d1=det(q,W0),det(q+1,W0); s0,s1=adj1(q,W0),adj1(q+1,W0); D1=det(q,W1); S1q=adj1(q,W1)
    if d0: C[('7,3q+1',chk(det(3*q+1,Hk(3*j+1)),d0*P(j+1,q,2,1+Fr(s0,d0)/2)))]+=1
    if d1: C[('7,3q+2',chk(det(3*q+2,Hk(3*j+1)),d1*P(j+1,q,2,1+Fr(s1,d1)/2)))]+=1
    if D1: C[('8,3q+1',chk(det(3*q+1,Hk(3*j+2)),D1*P(j+1,q,1,2+Fr(S1q,D1)/2)))]+=1
print(C)
