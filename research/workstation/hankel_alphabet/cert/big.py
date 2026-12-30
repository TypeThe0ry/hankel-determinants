import sys,time
from defs import *
from kernel import build,kernel
p=int(sys.argv[1]); R=int(sys.argv[2]); Kc=int(sys.argv[3]); h=int(sys.argv[4]); w=int(sys.argv[5])
t=time.time(); W=build(p,R,Kc); print("wall",W.shape,"zero-free:",bool((W!=0).all()),"%.0fs"%(time.time()-t),flush=True)
np.save("/data/scratch/hk_wall_p%d_big.npy"%p,W)
tr,order,dc=kernel(W,h,w,maxstates=2*10**6)
print("closed" if tr else "NOT closed","states",len(order),dict(sorted(dc.items())),"%.0fs"%(time.time()-t),flush=True)
