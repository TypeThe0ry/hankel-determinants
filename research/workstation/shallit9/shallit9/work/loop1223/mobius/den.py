import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from math import gcd
a=seq(6000)
from collections import Counter
for n in (16,20,24,32,40):
    c=Counter(); tot=0; ex=None
    for k in range(0,96*n):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: continue
        den=abs(S)//gcd(H,S); tot+=1
        sm=[p for p in (2,3,5,7) if den%p==0]
        c[tuple(sm) if sm else 'none']+=1
        if not sm and ex is None: ex=(k,den)
    print(n,tot,'den coprime to 2,3,5,7:',c['none'],'example',ex,'den even:',sum(v for kk,v in c.items() if kk!='none' and 2 in kk))
