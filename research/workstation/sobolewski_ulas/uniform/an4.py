import json,glob
from collections import Counter,defaultdict
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
R.sort(key=lambda r:(r['m'],r['q']))
cnt=Counter(); first={}; ex=defaultdict(list)
for r in R:
    if 'r1' not in r: continue
    rp=r['r1']-1; b=1/r['r1']; A=r['bp']; B=r['Dp']; Y=b*r['Wp']/2
    if rp>=0: cls='convex'
    elif b*A>=-1e-12 and b*B<=1e-12 and Y<=1e-12: cls='noncvx-CS'
    else: cls='noncvx-other'
    key=(cls,r['m']%3,r['q']%3); cnt[key]+=1
    if cls not in first: first[cls]=(r['m'],r['q'])
    if cls=='noncvx-other' and len(ex[key])<3: ex[key].append((r['m'],r['q'],round(rp,3),round(b*A,3),round(b*B,3),round(Y,3)))
for k in sorted(cnt): print(k,cnt[k])
print(first)
for k,v in ex.items(): print(k,v)
