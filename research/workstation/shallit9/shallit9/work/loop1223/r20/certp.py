import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from collections import Counter
a=seq(8000)
PR=[p for p in range(2,1000) if all(p%q for q in range(2,int(p**.5)+1))]
def v(x,p):
    c=0
    while x%p==0: x//=p; c+=1
    return c
for n in (16,24,32,48,64,96):
    tot=none=0; first=Counter(); ex=None
    for k in range(0,20*n):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: continue
        tot+=1
        cp=[p for p in PR if S%p==0 and v(S,p)>v(H,p)]
        if not cp:
            none+=1
            if ex is None: ex=k
        else: first[cp[0] if cp[0]<20 else '>=20']+=1
    print(n,tot,'no certifying prime <1000:',none,'ex k',ex,'smallest certifying prime:',dict(first.most_common(8)),flush=True)
