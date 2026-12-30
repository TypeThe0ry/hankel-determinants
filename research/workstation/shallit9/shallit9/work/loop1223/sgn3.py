import sys; sys.path.insert(0,'../loop1219')
from h import seq, hank
from collections import Counter
import numpy as np
a=seq(1<<15)
def v2(x):
    x=abs(int(x)); return (x&-x).bit_length()-1
for n in [24,32,48]:
    L=2*n-1; seen={}
    for k in range(0,20000):
        f=bytes(a[k:k+L])
        if (f,k%2) not in seen: seen[(f,k%2)]=k
    byv=Counter(); byneg=Counter()
    for (f,par),k in seen.items():
        if par: continue
        d=int(hank(a,n,k).det()); s=(1 if d>0 else -1)*(-1)**(n//2)
        byv[(min(v2(d),6),s)]+=1
        ev=np.linalg.eigvalsh(np.array([[a[k+i+j] for j in range(n)] for i in range(n)],float))
        byneg[((ev<0).sum()-n//2)]+=1
    print(n,'v2->(+,-):',{v:(byv[(v,1)],byv[(v,-1)]) for v in range(7)},' neg-n/2:',dict(sorted(byneg.items())),flush=True)
