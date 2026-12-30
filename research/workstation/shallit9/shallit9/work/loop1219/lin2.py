import sys
from flint import nmod_mat
from multiprocessing import Pool
from lin import facs, P
CODS={'v':(1,2,3,4),'v0':(1,2,1,3),'u':(1,2,1,1)}
def ranks(f,r,i):
    n=i-r+1; rowsA=[]; rowsB=[]
    for ip in range(r,i+1):
        row=[0]*(4*r)
        for s,c in enumerate(f[ip-r:ip]): row[4*s+c-1]=1
        oh=[0,0,0,0]; oh[f[ip]-1]=1
        rowsA+=row; rowsB.append(oh)
    A=nmod_mat(n,4*r,rowsA,P); ra=A.rank()
    out={}
    full=nmod_mat(n,4*r+4,[x for t in range(n) for x in rowsA[t*4*r:(t+1)*4*r]+rowsB[t]],P).rank()-ra
    out['full']=full
    for name,v in CODS.items():
        out[name]=nmod_mat(n,4*r+1,[x for t in range(n) for x in rowsA[t*4*r:(t+1)*4*r]+[sum(v[c]*rowsB[t][c] for c in range(4))]],P).rank()-ra
    return out
def first(f,r,L,key,thr):
    lo,hi=r,L-1
    if ranks(f,r,hi)[key]<thr: return None
    while lo<hi:
        mid=(lo+hi)//2
        if ranks(f,r,mid)[key]>=thr: hi=mid
        else: lo=mid+1
    return lo
def job(args):
    f,r,L=args
    return tuple(first(f,r,L,key,thr) for key,thr in (('v',1),('v0',1),('u',1),('full',3)))
if __name__=='__main__':
    rs=[int(x) for x in sys.argv[1:]]
    for r in rs:
        L=10*r+10
        res=Pool(40).map(job,[(f,r,L) for f in facs(L)],chunksize=8)
        out=[]
        for t,name in enumerate(('v','v0','u','full')):
            col=[x[t] for x in res]
            if None in col: out.append('%s: NONE(%d)'%(name,col.count(None)))
            else:
                g=max(col)-r+1; out.append('%s: G=%d ratio %.3f'%(name,g,g/(r+1)))
        print('r',r,'windows',len(res),' | '.join(out),flush=True)
