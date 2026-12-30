import sys; sys.path.insert(0,'.')
from h import seq
from multiprocessing import Pool
N=1<<19
a=bytes(seq(N))
def G(r):
    last={}; P=[-1]*N
    for i in range(r,N):
        hkey=a[i-r:i]; d=last.get(hkey)
        if d is None: d={}; last[hkey]=d
        c=a[i]; best=-1
        for l,pos in d.items():
            if l!=c and pos>best: best=pos
        P[i]=best-r if best>=0 else -1
        d[c]=i
    i=r; best=0
    for k in range(0,N//2):
        if i<k+r: i=k+r
        while i<N and P[i]<k: i+=1
        if i>=N: return None
        best=max(best,i-k-r+1)
    return r,best
if __name__=='__main__':
    pairs=sorted(set(a[i:i+2] for i in range(N-1)))
    print('pairs',[tuple(p) for p in pairs],'first occ max',max(a.find(p) for p in pairs))
    R=Pool(40).map(G,range(257,514),chunksize=1)
    assert None not in R
    w=max(R,key=lambda t:(t[1]+2)/(t[0]-1)); print('worst (G+2)/(r-1)',w,(w[1]+2)/(w[0]-1))
    print('max G+r',max(g+r for r,g in R)); print(R)
