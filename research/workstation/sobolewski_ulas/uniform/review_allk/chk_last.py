import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
JMAX=int(sys.argv[1]); UMAX=int(sys.argv[2])
def sg(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else None
c=Counter(); ex=[]
for j in range(0,JMAX+1):
  for u in range(0,UMAX+1):
    # lastall
    q=3*u+2
    if h(3*j+2,q+1) and D(3*j+1,q+1) and D(j+1,u+1):
        v=fmpq(G(j+1,u),D(j+1,u+1)); Kp=1+2*sg(j,u+1)+sg(j+1,u+1)
        c[('lastall gamma',gam(3*j+2,q)==v/2*T(3*j+2,q+1))]+=1
        c[('lastall G',G(3*j+1,q)==v/Kp*D(3*j+1,q+1))]+=1
    if j>=1:
      # triall gamma claim, cross-multiplied
      lhs=gam(3*j,3*u)*T(j,u+1); rhs=gam(j,u)*T(3*j,3*u+1)
      hyp = D(j,u)!=0 and h(3*j,3*u+1)!=0
      c[('triall gamma cross', hyp, T(j,u+1)!=0, h(j,u+1)!=0, lhs==rhs)]+=1
      if hyp and T(j,u+1)==0 and len(ex)<5: ex.append(('triall hyp ok but T^{(j)}_{u+1}=0',j,u,gam(3*j,3*u),T(3*j,3*u+1),gam(j,u)))
      # triall G claim
      if D(3*j-1,3*u+1) and D(j-1,u+1) and D(j,u):
        L1=1+sg(j-1,u+1)+2*sg(j,u)
        c[('triall G',fmpq(G(3*j-1,3*u),D(3*j-1,3*u+1))==fmpq(G(j-1,u),D(j-1,u+1))/L1)]+=1
      # last3(c) analog
      if h(3*j,3*u+3) and D(3*j-1,3*u+3) and D(j,u+1):
        v=fmpq(G(j,u),D(j,u+1)); K2=1+sg(j-1,u+1)+2*sg(j,u+1)
        c[('last3c gamma',gam(3*j,3*u+2)==v/2*T(3*j,3*u+3))]+=1
        c[('last3c G',G(3*j-1,3*u+2)==v/K2*D(3*j-1,3*u+3))]+=1
      # last3(b) analog
      if h(3*j,3*u+2) and D(3*j-1,3*u+2) and G(j,u) and D(j,u):
        r=fmpq(D(j,u),G(j,u))
        c[('last3b gamma',fmpq(gam(3*j,3*u+1),h(3*j,3*u+2))==r)]+=1
        c[('last3b G',fmpq(G(3*j-1,3*u+1),D(3*j-1,3*u+2))==r)]+=1
for k in sorted(c,key=str): print(k,c[k])
print(ex)
