import sys; sys.path.insert(0,'.')
from h import *
import numpy as np
from multiprocessing import Pool
NM=256; K=6600
a=seq(1<<14)
def row(n):
    out=np.zeros(K,dtype=np.int16)
    for k in range(K):
        x=abs(int(hank(a,n,k).det())); c=0
        if x==0: out[k]=-1; continue
        out[k]=(x&-x).bit_length()-1
    return n,out
if __name__=='__main__':
    V=np.zeros((NM+1,K),dtype=np.int16)
    with Pool(40) as P:
        for n,o in P.imap_unordered(row,range(1,NM+1)):
            V[n]=o
            if n%16==0: print('done',n,flush=True)
    np.save('v2wall.npy',V); print('saved; zeros:',int((V[1:]==-1).sum()),'max',int(V.max()))
