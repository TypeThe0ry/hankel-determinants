import json,glob
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
exec(open('an2.py').read().split('from collections')[0].split('R=[]')[0])
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
def cz(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
from collections import defaultdict
S=defaultdict(lambda: dict(th=9e9,P2=9e9,P1=9e9,lhs=9e9))
for r in R:
    m,q=r['m'],r['q']; j=m-1; s=S[m]
    for k in ('thA','thB'):
        if k in r: s['th']=min(s['th'],r[k])
    for mu,x in ((2,1),(1,2)):
        if not r['n%d'%mu]: continue
        if mu==2 and cz(3*q+1,3*j+1) and cz(3*q+2,3*j+1): continue
        if mu==1 and cz(3*q+1,3*j+2): continue
        v=r['P%d'%mu]
        if isinstance(v,list): continue
        s['P%d'%mu]=min(s['P%d'%mu],v)
        ths=[r[k] for k in ('thA','thB') if k in r]
        if ths: s['lhs']=min(s['lhs'],v-x-(2*mu-3-mu*mu/2)-min(ths))
for m in sorted(S): print(m, {k:round(v,3) for k,v in S[m].items()})
