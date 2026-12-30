import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from collections import Counter
def v2(x):
    if x==0: return 99
    v=0
    while x%2==0: x//=2; v+=1
    return v
a=seq(4000)
for n in list(range(2,17))+[20,24,32]:
    c=Counter(); ex={}
    for k in range(0,min(1200,48*n)):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: c['S0']+=1; continue
        d=v2(H)-v2(S); key=max(min(d,3),-3)
        c[key]+=1
        if d>=1 and d not in ex: ex[d]=k
    print(n,dict(sorted(c.items(),key=lambda x:str(x[0]))),'pos ex',ex,flush=True)
