"""Record the exact sign in Lemma Gall's table (G^{(t)}_n = sign * entry)."""
from common import Wq
D={};G={}
TM,NM=24,60
for t in range(TM+2):
    for n in range(NM+2):
        D[t,n],_,G[t,n]=Wq(t,n)
sg={}
for t in range(TM+1):
    s,tau=divmod(t,3)
    for n in range(1,NM+1):
        q,rho=divmod(n,3); a0=(s,q);a1=(s,q+1);b0=(s+1,q)
        if tau==0: g=[G[a0]*D[a0]**2,0,G[a0]*D[a1]**2][rho]
        elif tau==1: g=[G[a0]*D[a0]*D[b0],G[a0]*D[a1]*D[b0],G[b0]*D[a1]**2][rho]
        else: g=[G[a0]*D[b0]**2,G[b0]*D[b0]*D[a1],G[b0]*D[(s+1,q+1)]*D[a1]][rho]
        if g: sg.setdefault((tau,rho),set()).add((G[t,n]//g, q%2))
for k in sorted(sg): print(k, sorted(sg[k]))
