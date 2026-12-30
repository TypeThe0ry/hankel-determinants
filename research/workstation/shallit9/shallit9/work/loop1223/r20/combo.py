import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from fractions import Fraction as F
a=seq(8000)
PR=[p for p in range(2,1000) if all(p%q for q in range(2,int(p**.5)+1))]
def v(x,p):
    c=0
    while x%p==0: x//=p; c+=1
    return c
for n in (16,24,32,48,64,96):
    tot=spike=bad=0; ex=[]
    for k in range(0,20*n):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: continue
        tot+=1
        t=F(-H,S)
        # size alone excludes integers if t lies strictly between two consecutive integers with margin: here test t in (-3,-2)
        if -3<t<-2: continue
        spike+=1
        cp=[p for p in PR if S%p==0 and v(S,p)>v(H,p)]
        if not cp:
            bad+=1; ex.append((k,float(t)))
    print(n,tot,'t outside (-3,-2):',spike,'of which no certifying prime <1000:',bad,ex[:4],flush=True)
