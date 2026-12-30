import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from collections import Counter, defaultdict
a=seq(4000); seen=set(); c=defaultdict(Counter)
for n in range(2,16):
    for k in range(0,1500):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w)
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S and H%S==0: c[n][-H//S]+=1
for n in sorted(c): print(n,dict(c[n]))
