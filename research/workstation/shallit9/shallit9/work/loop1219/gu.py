# G_u(r): one-hot-history linear witness with successor functional u=(1,2,1,1) (i.e. indicator of letter 2).
# Upper bound certified exactly (fmpz rank) at the reported index.
import sys, numpy as np
ARGS=sys.argv[1:]
from flint import fmpz_mat
from multiprocessing import Pool
from lin import facs
PR=1000003
U=(0,0,1,0,0)  # indicator of letter 2 (affine-equivalent to (1,2,1,1))
def first_bad(f,r):
    W=4*r+1; B=np.zeros((0,W),dtype=np.int64); piv=[]
    for i in range(r,len(f)):
        x=np.zeros(W,dtype=np.int64)
        h=f[i-r:i]
        x[[4*s+c-1 for s,c in enumerate(h)]]=1; x[-1]=U[f[i]]
        if piv:
            co=x[piv]
            x=(x-co@B)%PR
        nz=np.nonzero(x[:-1])[0]
        if len(nz)==0:
            if x[-1]!=0: return i
            continue
        pc=int(nz[0]); x=(x*pow(int(x[pc]),PR-2,PR))%PR
        if len(piv):
            B=(B-np.outer(B[:,pc],x))%PR
        B=np.vstack([B,x]); piv.append(pc)
    return None
def exact_bad(f,r,i):
    rows=[]
    for ip in range(r,i+1):
        row=[0]*(4*r+1)
        for s,c in enumerate(f[ip-r:ip]): row[4*s+c-1]=1
        row[-1]=U[f[ip]]; rows.append(row)
    n=len(rows)
    A=fmpz_mat(n,4*r,[x for rw in rows for x in rw[:-1]]); Bm=fmpz_mat(n,4*r+1,[x for rw in rows for x in rw])
    return Bm.rank()>A.rank()
def job(args):
    f,r=args; i=first_bad(f,r)
    if i is None: return None
    assert exact_bad(f,r,i)
    return i
if __name__=='__main__':
    r1,r2=int(ARGS[0]),int(ARGS[1])
    with Pool(44) as P:
        for r in range(r1,r2+1):
            L=8*r+16
            F=facs(L)
            res=P.map(job,[(f,r) for f in F],chunksize=16)
            if None in res: print('r',r,'NONE',res.count(None),flush=True); continue
            g=max(res)-r+1
            print('r',r,'windows',len(F),'G_u',g,'ratio %.4f'%(g/(r+1)),'(G+1)/(r-1) %.4f'%((g+1)/(r-1)) if r>1 else '',flush=True)
