import pickle, sys
from fractions import Fraction as F
m=pickle.load(open(sys.argv[1],'rb'))
def v2(x):
    if x==0: return None
    k=0
    while x%2==0: x//=2;k+=1
    return k
def slopes(c):  # c ascending coeffs; roots valuations = -slopes of lower hull of (i, v(c_i))
    pts=[(i,v2(x)) for i,x in enumerate(c) if x!=0]
    hull=[]
    for p in pts:
        while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-2][0]) >= (p[1]-hull[-2][1])*(hull[-1][0]-hull[-2][0]): hull.pop()
        hull.append(p)
    out=set()
    for (x0,y0),(x1,y1) in zip(hull,hull[1:]): out.add(F(y0-y1,x1-x0))  # root valuation
    return out
from collections import Counter
bad=0; cnt=Counter()
for k in m:
    s=slopes(k)
    for x in s: cnt[x]+=1
    if any(not (x==0 or F(1,2)<=x<=1) for x in s):
        bad+=1
        if bad<10: print('BAD',k[:10],s,m[k])
cbad=sum(1 for k in m if k[0]==0 or abs(k[0])&(abs(k[0])-1) or abs(k[0])>2**(len(k)-1) or abs(k[-1])!=1)
print('factors',len(m),'slope violations',bad,'constant term/monic violations',cbad)
from collections import Counter as C2
print('factors occurring for more than one primitive composition:',sum(1 for v in m.values() if len(v)>1))
print(sorted(cnt.items())[:30])
