import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np
from sup2 import bm2
a=np.array(seq(1<<23),dtype=np.uint8)&1
def ordat1(u):
    c=u.copy(); n=len(c); b=1
    while b<n:
        c=c.reshape(-1,2*b); c[:,:b]^=c[:,b:]; c=c.reshape(-1); b*=2
    nz=np.nonzero(c)[0]; return int(nz[0]) if len(nz) else None
for j in range(3,22):
    p=1<<j; v=ordat1(a[p:2*p])
    s=''
    if j<=12:
        o=bm2(bytes(a[p:4*p+64]))
        big=max(o,key=lambda t:t[1]-t[0]); s='biggest jump at k=p: %s  (p-v=%d, p+v=%d)'%(big,p-v,p+v)
    print(j,p,v,round(v/p,5),s)
