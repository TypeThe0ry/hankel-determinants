import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
from chk_need import pred_zero
MM=int(sys.argv[1]); QM=int(sys.argv[2])
c=Counter(); ex=[]
for m in range(2,MM+1):
  for q in range(0,QM+1):
    p=pair(m,q)
    pat=tuple(int(p[k]==0) for k in ('d','e','T0','T1','Phi','G'))
    for (k,n,mu,x,fac) in ((3*m-2,3*q+1,2,1,p['d']),(3*m-2,3*q+2,2,1,p['e']),(3*m-1,3*q+1,1,2,D(m,q))):
        if pred_zero(n,k): continue
        Pv=P(m,q,mu,x)
        key=(pat,'outer!=0' if fac else 'OUTER=0','P!=0' if Pv else 'P=0')
        c[key]+=1
        if (fac==0 or Pv==0) and len(ex)<10: ex.append((m,q,k,n,key))
for k in sorted(c): print(k,c[k])
print(ex)
