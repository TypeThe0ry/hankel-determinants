import sys; sys.path.insert(0,'.')
from h import *
import numpy as np
from multiprocessing import Pool
a=np.array(seq(1<<12),dtype=np.float64)
def f(k):
    r=[]
    for n in range(100,701,3):
        idx=k+np.add.outer(np.arange(n),np.arange(n)); M=a[idx]
        K=np.linalg.solve(M,np.ones(n)).sum(); r.append((abs(-1/K+2.25),n))
    r1=[v for v,n in r if n<250]; r2=[v for v,n in r if 250<=n<450]; r3=[v for v,n in r if n>=450]
    return k,max(r1),max(r2),max(r3),float(np.median(r3))
if __name__=='__main__':
    out=Pool(44).map(f,list(range(0,44))+[64,128,189,256,512,1000,1024,2048],chunksize=1)
    for o in out: print('k=%4d  max|x| n<250: %.4f   250-450: %.5f   450-700: %.6f  median: %.1e'%o)
