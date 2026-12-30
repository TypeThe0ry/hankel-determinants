# sup of 2n/rank-1 over n in (BASE, HI): rank(n)=max(BASE, max_opt rs*(n//B-over)) with parent constraint q+Hx<=BASE.
# rank is a step function; on each constancy interval 2n/rank is maximal at the right end n, where n+1 is a multiple of some B.
import sys
import numpy as np
from fractions import Fraction
BASE=int(sys.argv[1]); HI=int(sys.argv[2]); mode=sys.argv[3]
src=open('gapfix.py').read().split("mode=sys.argv[1]")[0]
src=src.replace('BASE=int(os.environ.get("BASE","131072"))','BASE=%d'%BASE)
exec(src)
O=[o for o in opts if (mode=='any' or o[4]) and o[0]<HI]
cand=set([HI-1])
for o in O:
    B=o[0]; cand.update(range(((BASE+1)//B+1)*B-1, HI, B))
cand=np.array(sorted(c for c in cand if c>BASE),dtype=np.int64)
best=np.full(len(cand),BASE,dtype=np.int64)
for B,rs,over,Hx,sh,b,e,s in O:
    q=cand//B-over
    ok=(q>0)&(q+Hx<=BASE)
    best=np.where(ok,np.maximum(best,rs*q),best)
ratio=2*cand/best
i=int(np.argmax(ratio)); n=int(cand[i]); rk=int(best[i])
print('BASE',BASE,mode,'sup on (BASE,%d):'%HI,Fraction(2*n,rk)-1,'=%.6f'%float(Fraction(2*n,rk)-1),'n',n,'rank',rk,'cands',len(cand),flush=True)
