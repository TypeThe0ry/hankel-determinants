import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from math import gcd
a=seq(6000); cache={}
def den(n,k):
    if (n,k) not in cache:
        H,S=HS(a,n,k); H,S=int(H),int(S)
        cache[(n,k)]=None if S==0 else abs(S)//gcd(H,S)
    return cache[(n,k)]
def odd(d):
    while d%2==0: d//=2
    while d%3==0: d//=3
    return d
for n in (16,24,32):
    tot=sh=0; ex=None
    for k in range(1,30*n):
        d=den(n,k)
        if not d or d==1: continue
        tot+=1
        nb=[den(n+dn,k+dk) for dn,dk in ((-1,0),(-1,1),(1,-1),(1,0),(0,-1),(0,1),(-2,1),(2,-1))]
        if any(x and gcd(odd(d),x)>1 for x in nb): sh+=1
        elif ex is None: ex=(k,d,nb)
    print(n,tot,'odd part (no 2,3) shares a prime with one of 8 wall neighbours:',sh,'ex',ex,flush=True)
