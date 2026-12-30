import os
os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np
a=np.array(seq(40000),float)
for n in (32,64,128):
    seen=set(); S=[]; lowf=[]
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w)
        M=a[k+np.add.outer(np.arange(n),np.arange(n))]
        u,s,vt=np.linalg.svd(M)
        S.append(s[::-1][:8])
        v=vt[-1]; F=np.abs(np.fft.fft(v))**2; F/=F.sum()
        lowf.append(F[:3].sum()+F[-2:].sum())
    S=np.array(S)
    print(n,'min over windows of j-th smallest sv:',np.round(S.min(0),5),flush=True)
    print('   median:',np.round(np.median(S,0),4),' low-freq mass of bottom vector: median',round(float(np.median(lowf)),3),' worst window',round(lowf[int(np.argmin(S[:,0]))],3),flush=True)
