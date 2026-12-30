import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from math import gcd
a=seq(6000)
cache={}
def den(n,k):
    if (n,k) not in cache:
        H,S=HS(a,n,k); H,S=int(H),int(S)
        cache[(n,k)]= None if S==0 else abs(S)//gcd(H,S)
    return cache[(n,k)]
for n in (16,17,24,25,32,33):
    tot=share=share_nb=0; ex=None
    for k in range(0,40*n):
        d=den(n,k)
        if d is None or d==1: continue
        tot+=1
        par=[den(n//2+dn,k//2+dk) for dn in (0,1) for dk in (-1,0,1) if k//2+dk>=0]
        par=[p for p in par if p]
        if den(n//2,k//2) and gcd(d,den(n//2,k//2))>1: share+=1
        if any(gcd(d,p)>1 for p in par): share_nb+=1
        elif ex is None: ex=(k,d,par)
    print(n,tot,'share with parent',share,'with any of 6 parents',share_nb,'ex',ex,flush=True)
