import sys; sys.path.insert(0,'.')
from h import *
import random, collections
from flint import nmod_mat
from multiprocessing import Pool
def comps(x,N=34,K=700):
    Z={}
    for n in range(1,N+1):
        for k in range(K):
            M=nmod_mat(n,n,[x[k+i+j] for i in range(n) for j in range(n)],2)
            if M.rank()<n: Z[(n,k+n-1)]=1
    seen=set(); res=collections.Counter()
    for c in Z:
        if c in seen: continue
        st=[c]; comp=[]; seen.add(c)
        while st:
            n,m=st.pop(); comp.append((n,m))
            for d in ((1,0),(-1,0),(0,1),(0,-1)):
                e=(n+d[0],m+d[1])
                if e in Z and e not in seen: seen.add(e); st.append(e)
        ns=[n for n,m in comp]; ms=[m for n,m in comp]
        if max(ns)>=N or min(ms)<N+2 or max(ms)>=K-2: continue   # truncated
        g=max(ns)-min(ns)+1
        sq=(len(comp)==g*g and max(ms)-min(ms)+1==g)
        if g==1:
            n,m=comp[0]; k=m-n+1
            # S parity = parity of det(M+J)-det(M) = det(M+J) since det M even
            MJ=nmod_mat(n,n,[x[k+i+j]^1 for i in range(n) for j in range(n)],2)
            res[('g=1','S odd' if MJ.rank()==n else 'S even')]+=1
        res[('g',g if sq else 'nonsquare')]+=1
    return res
def run(seed):
    r=random.Random(seed)
    if seed==0:
        a=seq(1<<11); x=[c&1 for c in a]
    elif seed<=3:
        y=[r.randint(0,1) for _ in range(600)]; x=[]
        for v in y: x+=[v,1-v]
    else:
        x=[r.randint(0,1) for _ in range(1200)]
    return seed,comps(x)
if __name__=='__main__':
    for seed,res in Pool(8).map(run,range(6)):
        print(['a mod 2','paired random','paired random','paired random','iid random','iid random'][seed],sorted(res.items(),key=str))
