import json,glob
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
def cz(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
from collections import defaultdict
worst=defaultdict(lambda:(9e9,None))
for r in R:
    m,q=r['m'],r['q']; j=m-1
    for mu,x in ((2,1),(1,2)):
        if not r['n%d'%mu]: continue
        # needed and predicted nonzero?
        if mu==2 and cz(3*q+1,3*j+1) and cz(3*q+2,3*j+1): continue
        if mu==1 and cz(3*q+1,3*j+2): continue
        v=r['P%d'%mu]
        if isinstance(v,list): continue
        V=v-x
        ths=[r[k] for k in ('thA','thB') if k in r]
        if not ths: continue
        lhs=V-(2*mu-3-mu*mu/2)-min(ths)
        key=(m%3,q%3,mu)
        if lhs<worst[key][0]: worst[key]=(lhs,(m,q))
for k in sorted(worst): print(k,round(worst[k][0],4),worst[k][1])
