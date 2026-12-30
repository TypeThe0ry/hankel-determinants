import sys
from defs import *
from kernel import kernel
p=int(sys.argv[1]); W=np.load("wall_p%d.npy"%p); R,Kc=W.shape
h,w=int(sys.argv[2]),int(sys.argv[3])
for c in [1,-1,2]:
  for d in [-2,-1,0,1,2]:
    V=Kc//2
    G=np.full((R,V),255,dtype=np.uint8)
    for u in range(R):
        ks=np.arange(V)-c*u-d
        ok=(ks>=0)&(ks<Kc)
        G[u,ok]=W[u,ks[ok]]
    tr,order,dc=kernel(G,h,w,maxstates=30000)
    print("v=k+%d*n+%d"%(c,d),"closed" if tr else "not closed","states",len(order),dict(sorted(dc.items())),flush=True)
