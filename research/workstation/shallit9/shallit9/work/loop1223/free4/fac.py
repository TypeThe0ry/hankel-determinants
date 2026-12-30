import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
import sympy as sp
v=sp.symbols('v1:5')
a=seq(3000)
from collections import Counter
for n in range(2,10):
    seen={}; stats=Counter()
    for k in range(0,1500):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        M=sp.Matrix(n,n,lambda i,j: v[w[i+j]-1])
        P=sp.factor_list(sp.expand(M.det()))
        degs=tuple(sorted((sp.Poly(f,*v).total_degree(),e) for f,e in P[1]))
        seen[w]=(k,degs,P)
        stats[degs]+=1
    print('n',n,'distinct windows',len(seen),'factor-degree patterns',dict(stats),flush=True)
    if n==9 or n==8:
        pass
