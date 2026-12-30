import sys; sys.path.insert(0,'.')
from h import seq
N=1<<19
a=bytes(seq(N))
def G(r):
    last={}  # hist -> {letter:pos}
    P=[-1]*N
    for i in range(r,N):
        hkey=a[i-r:i]
        d=last.get(hkey)
        if d is None: d={}; last[hkey]=d
        c=a[i]; best=-1
        for l,pos in d.items():
            if l!=c and pos>best: best=pos
        P[i]=best-r if best>=0 else -1
        d[c]=i
    i=r; best=0; arg=0
    for k in range(0,N//2):
        if i<k+r: i=k+r
        while i<N and P[i]<k: i+=1
        if i>=N: break
        g=i-k-r+1   # next normal order bound R<= e-r+1 with e relative
        if g>best: best=g; arg=k
    return best,arg
for r in list(range(0,40))+[47,48,63,64,65,95,96,127,128,129,191,192,255,256,257,383,384,511,512,513]:
    g,k=G(r); print(r,g,k,round(g/(r+1),3),flush=True)
