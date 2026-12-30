import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np
from multiprocessing import Pool
a=seq(1<<16); A=np.array(a,dtype=np.float64); AB=bytes(a)
def row(n):
    L=2*n-1; seen={}
    for k in range(len(a)-L):
        f=AB[k:k+L]
        if f not in seen: seen[f]=k
    ks=sorted(seen.values())
    ld=[];mr=[];argmin=[]
    for k in ks:
        M=np.array([A[k+i:k+i+n] for i in range(n)])
        R=np.linalg.qr(M,mode='r')
        d=np.abs(np.diag(R))
        ld.append(np.log(d).sum()); mr.append(d.min()); argmin.append(int(d.argmin()))
    ld=np.array(ld); mr=np.array(mr)
    i0=int(ld.argmin()); j0=int(mr.argmin())
    return n,len(ks),ld.min(),np.median(ld),ks[i0],mr.min(),np.median(mr),ks[j0],argmin[j0],np.percentile(ld,1)
if __name__=='__main__':
    NS=[16,24,32,48,64,96,128,192,256,384,512]
    with Pool(11) as P:
        for r in P.imap(row,NS):
            n,c,lmin,lmed,kmin,dmin,dmed,kd,pos,l1=r
            print('n %3d windows %4d  ln|H| min %8.1f (k=%d) median %8.1f  (min-med)/n %.3f  1%%-quantile/n gap %.3f | /(n ln n): min %.3f med %.3f | GS min_i|R_ii|: min over windows %.3g (k=%d, at column %d) median %.3g'%(n,c,lmin,kmin,lmed,(lmin-lmed)/n,(l1-lmed)/n,lmin/(n*np.log(n)),lmed/(n*np.log(n)),dmin,kd,pos,dmed),flush=True)
