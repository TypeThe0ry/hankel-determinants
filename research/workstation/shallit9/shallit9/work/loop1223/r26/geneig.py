import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
import numpy as np, scipy.linalg as sl
a=np.array(seq(6000),float)
for n in (8,12,16,24,32):
    mn=1e9;mx=0
    for k in range(0,2000,3):
        A=np.array([[a[k+1+i+j] for j in range(n)] for i in range(n)])
        B=np.array([[a[k+i+j] for j in range(n)] for i in range(n)])
        ev=sl.eigvals(A,B)
        m=np.min(np.abs(ev)); M=np.max(np.abs(ev))
        mn=min(mn,m); mx=max(mx,M)
    print(n,'min|lambda|',mn,'max|lambda|',mx,flush=True)
