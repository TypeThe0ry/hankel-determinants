import json,glob
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
def inD(x):
    if x<0: return False
    while x:
        if x%3==1: return False
        x//=3
    return True
sg=lambda v:(v>1e-12)-(v<-1e-12)
from collections import defaultdict
st=defaultdict(lambda: dict(n=0,cs=0,minP2=9e9,minP1=9e9,minbr2=9e9,minbr1=9e9,minr1=9e9,maxr1=-9e9,minabsr1=9e9,phi0=0,phi0bad=0,minth=9e9))
neg=[]
for r in R:
    key=(r['m']%3,r['q']%3)
    s=st[key]; s['n']+=1
    for k in ('thA','thB'):
        if k in r: s['minth']=min(s['minth'],r[k])
    for mu in (2,1):
        if not r['n%d'%mu]: continue
        v=r['P%d'%mu]
        if isinstance(v,list): s['phi0']+=1; s['phi0bad']+= (not v[1]); continue
        s['minP%d'%mu]=min(s['minP%d'%mu],v)
        if v<=0: neg.append((r['m'],r['q'],mu,v))
    if 'r1' in r:
        s['minbr2']=min(s['minbr2'],r['br2']); s['minbr1']=min(s['minbr1'],r['br1'])
        s['minr1']=min(s['minr1'],r['r1']); s['maxr1']=max(s['maxr1'],r['r1']); s['minabsr1']=min(s['minabsr1'],abs(r['r1']))
        if sg(r['bp']) in (0,sg(r['r1'])) and sg(r['Dp']) in (0,-sg(r['r1'])) and sg(r['Wp']) in (0,-sg(r['r1'])): s['cs']+=1
print('records',len(R),'nonpositive P:',neg[:10],len(neg))
for k in sorted(st): print(k,{a:(round(b,3) if isinstance(b,float) else b) for a,b in st[k].items()})
