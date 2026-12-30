# linear (one-hot) witness: first relative index i >= r at which the system
#   "q . onehot(x[k+i'-r..k+i'-1]) = v(x[k+i'])  for all r <= i' <= i"  becomes inconsistent.
import sys
from flint import nmod_mat
from multiprocessing import Pool
sys.argv=sys.argv[:2] if len(sys.argv)>1 else ['x']
import importlib; 
R={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
def sig(w): return [y for c in w for y in R[c]]
F2=[(1,2),(1,4),(2,1),(2,2),(2,3),(3,1),(3,2),(4,1),(4,2)]
def facs(L):
    m=0
    while (1<<m)<L-1: m+=1
    F=set()
    for xy in F2:
        w=list(xy)
        for _ in range(m): w=sig(w)
        b=bytes(w)
        for r in range(1<<m): F.add(b[r:r+L])
    return sorted(F)
P=2305843009213693951
VAL=(0,1,2,3,4)
def consistent(f,r,i,onehot=True):
    rows=[]
    for ip in range(r,i+1):
        h=f[ip-r:ip]
        if onehot:
            row=[0]*(4*r+1)
            for s,c in enumerate(h): row[4*s+c-1]=1
        else:
            row=[1]+[VAL[c] for c in h]+[0]   # value-level affine history
            row=row[:-1]
        rows.append((row,VAL[f[ip]]))
    A=nmod_mat(len(rows),len(rows[0][0]),[x for rw,_ in rows for x in rw],P)
    B=nmod_mat(len(rows),len(rows[0][0])+1,[x for rw,s in rows for x in rw+[s]],P)
    return A.rank()==B.rank()
def job(args):
    f,r,L=args
    # two-history witness e2
    seen={}; e2=None
    for i in range(r,L):
        h=f[i-r:i]
        if h in seen and seen[h]!=f[i]: e2=i; break
        seen.setdefault(h,f[i])
    lo,hi=r,(e2 if e2 is not None else L-1)
    if consistent(f,r,hi): return (None,e2)
    while lo<hi:
        mid=(lo+hi)//2
        if consistent(f,r,mid): lo=mid+1
        else: hi=mid
    return (lo,e2)
if __name__=='__main__':
    for r in (5,9,17,33,65):
        L=9*r+8
        res=Pool(40).map(job,[(f,r,L) for f in facs(L)],chunksize=8)
        g1=max((e-r+1) for e,_ in res if e is not None); g2=max((e-r+1) for _,e in res if e is not None)
        print('r',r,'windows',len(res),'none:',sum(1 for e,_ in res if e is None),' G_twohistory=',g2,'ratio %.3f'%(g2/(r+1)),' G_onehot_linear=',g1,'ratio %.3f'%(g1/(r+1)),flush=True)
