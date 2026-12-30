import pickle,sys
from collections import Counter
b=int(sys.argv[1]); HS,INFO,DS=pickle.load(open(f'ex{b}.pkl','rb'))
def v(x,p):
    n,d=x.numerator,x.denominator;k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
small={2,b-1}
res=Counter(); ex=[]
for n,L in INFO.items():
    if not L: continue
    vals=[x for r,x in L if x!=0]
    if not vals: continue
    if any(r not in small for r,x in L if x!=0): continue
    for p in (2,3,5,7,11,13):
        vs=[v(x,p) for x in vals]; mn=min(vs)
        if vs.count(mn)==1: res[p]+=1
    res['tot']+=1
    if len(ex)<6 and len(vals)>2: ex.append((n,[(r,x) for r,x in L]))
print(res)
for e in ex: print(e)
