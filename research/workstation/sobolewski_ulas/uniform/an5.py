import json,glob
from collections import Counter,defaultdict
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
R.sort(key=lambda r:(r['m'],r['q']))
cnt=Counter(); ex=defaultdict(list); Yv=Counter()
for r in R:
    if 'r1' not in r: continue
    rp=r['r1']-1; A=r['bp']; B=r['Dp']; b=1/r['r1']; Y=b*r['Wp']/2
    if rp>=0: ok=True; cls='i'
    elif rp>-1: ok= A>=-1e-12; cls='ii'
    else: ok= A<=1e-12; cls='iii'
    key=(r['m']%3,r['q']%3,cls,ok); cnt[key]+=1
    if not ok:
        Yv[(r['m']%3,r['q']%3,round(Y,6))]+=1
        if len(ex[key])<4: ex[key].append((r['m'],r['q'],round(rp,3),round(A,3),round(B,3),round(Y,3)))
for k in sorted(cnt): print(k,cnt[k])
for k,v in ex.items(): print('FAIL',k,v)
print(Yv.most_common(12))
