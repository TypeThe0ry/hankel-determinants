import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
N=1<<16; a=seq(N)
PR=[2,3,5,7]
def T(p,r,k,hi):
    def full(T): return nmod_mat(T,r+1,[a[k+i+j]%p for i in range(T) for j in range(r+1)],p).rank()==r+1
    lo=r+1
    if full(lo): return lo
    if not full(hi): return 10**9
    while hi-lo>1:
        m=(lo+hi)//2
        if full(m): hi=m
        else: lo=m
    return hi
for r in list(range(1,33))+[40,48,56,63,64,65]:
    L=9*(r+1)+r; seen={}
    for k in range(0,N-L-5):
        f=bytes(a[k:k+L])
        if f not in seen: seen[f]=k
        if k>40*L and k>4000 and len(seen)<k/8: break
    mx={p:0 for p in PR}; mmin=0; arg=None
    for f,k in seen.items():
        ts=[T(p,r,k,8*(r+1)) for p in PR]
        for p,t in zip(PR,ts): mx[p]=max(mx[p],t)
        m=min(ts)
        if m>mmin: mmin=m; arg=k
    print(r,len(seen),{p:round(mx[p]/(r+1),2) for p in PR},'min_p',mmin,round(mmin/(r+1),3),arg,flush=True)
