import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np
r={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
def sig(c,j):
    w=[c]
    for _ in range(j): w=[y for x in w for y in r[x]]
    return w
print('min |U_L(zeta)| over all 2^L-th roots, u=sigma^L(2):')
for L in range(3,15):
    U=np.fft.fft(np.array(sig(2,L),float)); m=np.abs(U); i=int(np.argmin(m))
    print(L,round(m.min(),4),'at index',i,'/',2**L,' median',round(float(np.median(m)),2))
a=np.array(seq(40000),float)
print('sigma_min over all factors:')
for n in (8,16,24,32,48,64,96,128,160,200):
    seen=set(); best=(9e9,None); meds=[]
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w)
        M=a[k+np.add.outer(np.arange(n),np.arange(n))]
        s=np.linalg.svd(M,compute_uv=False)[-1]; meds.append(s)
        if s<best[0]: best=(s,k)
    print(n,len(seen),'min sigma_min',best,'median',round(float(np.median(meds)),4),flush=True)
