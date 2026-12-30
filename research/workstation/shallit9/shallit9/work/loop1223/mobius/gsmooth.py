import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from math import gcd
a=seq(6000)
def rough(x,B=7):
    x=abs(x)
    for p in (2,3,5,7):
        while x%p==0: x//=p
    return x
for n in (16,20,24,32,40):
    tot=sm=0; ex=None
    for k in range(0,30*n):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: continue
        g=gcd(H,S); tot+=1
        if rough(g)==1: sm+=1
        elif ex is None: ex=(k,g,rough(g))
    print(n,tot,'gcd(H,S) is {2,3,5,7}-smooth:',sm,'ex',ex,flush=True)
