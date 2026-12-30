import sys
from defs import *
from kernel import kernel
p=int(sys.argv[1]); W=np.load("wall_p%d.npy"%p).astype(np.int64); R,Kc=W.shape; F=GF(p)
h,w=32,64
pw=lambda X,e: X if e==1 else F.mul[pw(X,e-1),X]
tests={}
tests['norm W^(p+1)']=pw(W,p+1)
tests['W^2']=pw(W,2)
tests['W^4']=pw(W,4)
tests['ratio k']=F.mul[W[:,1:],F.inv[W[:,:-1]]]
tests['ratio n']=F.mul[W[1:,:],F.inv[W[:-1,:]]]
tests['cross X=W(n,k)W(n,k+2)/W(n,k+1)^2']=F.mul[F.mul[W[:,:-2],W[:,2:]],F.inv[F.mul[W[:,1:-1],W[:,1:-1]]]]
tests['col0 only (1D)']=None
for name,X in tests.items():
    if X is None:
        col=W[:,0]; 
        # 1D kernel
        seen={}; order=[(0,0)]; seen[col[:32].tobytes()]=0; i=0; ok=True
        while i<len(order):
            e,a=order[i]
            for d in (0,1):
                ne,na=e+1,a+(d<<e); s=col[na::1<<ne][:32]
                if len(s)<32: ok=False; break
                s=s.tobytes()
                if s not in seen: seen[s]=len(order); order.append((ne,na))
            if not ok: break
            i+=1
        print(name,"closed" if ok else "not closed",len(order),flush=True); continue
    tr,order,dc=kernel(np.ascontiguousarray(X.astype(np.uint8)),h,w,maxstates=30000)
    print(name,"closed" if tr else "not closed",len(order),dict(sorted(dc.items())),flush=True)
