import sys,time,hashlib
from defs import *
def build(p,R,Kc):
    F=GF(p); L=Kc+2*R+4; A=A_arr(2*L+16); l=np.arange(L)
    if p==3: seq=((-1)**l*A[2*l+2])%3
    else: seq=(3*(-1)**l*A[2*l+1])%11
    rows=F.wall((seq+p).tolist(),R)
    W=np.zeros((R,Kc),dtype=np.uint8)
    for n in range(R): W[n]=rows[n][:Kc]
    return W
def kernel(W,h,w,maxstates=10**6,offn=0,offk=0):
    R,Kc=W.shape
    def sig(e,a,b):
        sub=W[a::1<<e, b::1<<e][:h,:w]
        if sub.shape!=(h,w): return None
        return sub.tobytes()
    seen={}; order=[]; q=[(0,0,0)]; s=sig(0,0,0); seen[s]=0; order.append((0,0,0)); trans={}
    i=0; depthcount={}
    while i<len(order):
        e,a,b=order[i]
        for da in (0,1):
            for db in (0,1):
                ne,na,nb=e+1,a+(da<<e),b+(db<<e)
                s=sig(ne,na,nb)
                if s is None: return None,order,depthcount
                if s not in seen:
                    seen[s]=len(order); order.append((ne,na,nb)); depthcount[ne]=depthcount.get(ne,0)+1
                    if len(order)>maxstates: return None,order,depthcount
                trans[(i,da,db)]=seen[s]
        i+=1
    return trans,order,depthcount
if __name__=="__main__":
    p=int(sys.argv[1]); R=int(sys.argv[2]); Kc=int(sys.argv[3]); h=int(sys.argv[4]); w=int(sys.argv[5])
    t=time.time(); W=build(p,R,Kc); print("wall",W.shape,"zero-free:",bool((W!=0).all()),"%.1fs"%(time.time()-t),flush=True)
    np.save("wall_p%d.npy"%p,W)
    tr,order,dc=kernel(W,h,w)
    print("closed" if tr else "NOT closed (window exhausted)","states",len(order),"new per depth",dict(sorted(dc.items())))
