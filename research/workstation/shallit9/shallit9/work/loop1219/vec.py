import sys; sys.path.insert(0,'.')
from h import seq
from multiprocessing import Pool
N=1<<15; a=seq(N)
def bits(pred):
    v=0
    for i,c in enumerate(a):
        if pred(c): v|=1<<i
    return v
E={b:bits(lambda c,b=b:c==b) for b in (2,3,4)}
X=bits(lambda c:c&1)
def rank_rows(rows,need):
    basis={}; rk=0
    for v in rows:
        while v:
            h=v.bit_length()
            w=basis.get(h)
            if w is None: basis[h]=v; rk+=1; break
            v^=w
        if rk==need: return rk
    return rk
def T_vec(r,k,comps,cap):
    # least T with stacked full column rank r+1; incremental
    mask=(1<<(r+1))-1; basis={}; rk=0
    for i in range(cap):
        for b in comps:
            v=(E[b]>>(k+i))&mask
            while v:
                h=v.bit_length(); w=basis.get(h)
                if w is None: basis[h]=v; rk+=1; break
                v^=w
        if rk==r+1: return i+1
    return 10**9
def job(args):
    r,comps=args; m=len(comps)
    L=12*(r+1); seen=set(); best=(0,None)
    for k in range(0,30*max(16,1<<(L-1).bit_length()//1) if False else min(N-L-2, 40*L)):
        f=bytes(a[k:k+L])
        if f in seen: continue
        seen.add(f)
        T=T_vec(r,k,comps,L-r-1)
        if T>best[0]: best=(T,k)
    return r,comps,best,len(seen)
if __name__=='__main__':
    rs=[5,8,11,14,17,23,29,32,35,47,59,62,65,95,119,125,128,131]
    jobs=[(r,c) for r in rs for c in [(2,3,4),(2,3),(2,)]]
    for r,comps,best,ns in Pool(44).map(job,jobs,chunksize=1):
        m=len(comps); perf=-(-(r+1)//m)
        print(r,comps,'maxT',best[0],'at k',best[1],'perfect',perf,'ratio',round(best[0]/perf,3),'T/(r+1)',round(best[0]/(r+1),3),'nfac',ns,flush=True)
