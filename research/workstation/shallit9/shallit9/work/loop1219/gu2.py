import sys
ARGS=sys.argv[1:]; sys.argv=['x']
import numpy as np
from lin import facs
from multiprocessing import Pool
PAR=(0,1,0,1,0)   # parity of letter value
def first_bad(f,r):
    W=4*r+1; B=np.zeros((0,W),dtype=np.uint8); piv=[]
    for i in range(r,len(f)):
        x=np.zeros(W,dtype=np.uint8)
        x[[4*s+c-1 for s,c in enumerate(f[i-r:i])]]=1; x[-1]=PAR[f[i]]
        if piv:
            co=x[piv].astype(bool)
            if co.any(): x^=np.bitwise_xor.reduce(B[co],axis=0)
        nz=np.nonzero(x[:-1])[0]
        if len(nz)==0:
            if x[-1]: return i
            continue
        pc=int(nz[0])
        if len(piv):
            m=B[:,pc].astype(bool); B[m]^=x
        B=np.vstack([B,x]); piv.append(pc)
    return None
def job(a): return first_bad(*a)
if __name__=='__main__':
    with Pool(44) as P:
        for r in [int(x) for x in ARGS]:
            F=facs(8*r+16); res=P.map(job,[(f,r) for f in F],chunksize=16)
            if None in res: print('r',r,'NONE',res.count(None)); continue
            g=max(res)-r+1; print('r',r,'G2',g,'ratio %.3f'%(g/(r+1)),flush=True)
