import sys, itertools
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from fractions import Fraction as Fr
a=seq(3000)
def tW(n,k):
    H,S=HS(a,n,k); H,S=int(H),int(S)
    return None if S==0 else Fr(-H,S)
def cr(p,q,r,s): 
    try: return (p-r)*(q-s)/((p-s)*(q-r))
    except ZeroDivisionError: return None
res={}
for np_ in range(3,13):
  for kp in range(0,700):
    for (dn,dk) in ((0,0),(1,0),(0,1),(1,1)):
      n,k=2*np_+dn,2*kp+dk
      t1,t0=tW(np_,kp),tW(n,k)
      if t1 is None or t0 is None: continue
      key=(np_,dn,dk,tuple(a[kp-1:kp+1]) if kp>0 else (0,a[0]),tuple(a[kp+2*np_-2:kp+2*np_]))
      res.setdefault(key,{})
      res[key].setdefault(t1,set()).add(t0)
bad=0;good=0;multi=0;first=None
for key,d in res.items():
    if any(len(v)>1 for v in d.values()):
        multi+=1
        if first is None: first=(key,[(k,v) for k,v in d.items() if len(v)>1][:1])
        continue
    pts=[(k,next(iter(v))) for k,v in d.items()]
    if len(pts)<4: continue
    ok=True
    for qd in itertools.islice(itertools.combinations(pts,4),50):
        c1=cr(*[p[0] for p in qd]); c2=cr(*[p[1] for p in qd])
        if c1!=c2: ok=False;break
    if ok: good+=1
    else:
        bad+=1
        if bad==1: print('first cross-ratio failure',key,qd)
print('groups',len(res),'not-a-function',multi,'mobius-consistent',good,'cross-ratio fails',bad)
print('first non-function',first)
