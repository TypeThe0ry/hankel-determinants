import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
import itertools
a=seq(6000)
N=24
wins=[]
for n in range(1,N+1):
    seen=set()
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w not in seen: seen.add(w); wins.append((n,w))
for p in (2,3,5,7,11,13):
    best=(0,None);sv=[]
    for x in itertools.product(range(p),repeat=4):
        d=0
        for n,w in wins:
            if nmod_mat(n,n,[x[w[i+j]-1] for i in range(n) for j in range(n)],p).det()==0: d=n;break
        if d==0: sv.append(x)
        elif d>best[0]: best=(d,x)
    print(p,'survivors',sv[:10],len(sv),'best first-zero n',best,flush=True)
