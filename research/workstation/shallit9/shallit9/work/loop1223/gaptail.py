# rigorous tail: for each dyadic block [2^m,2^(m+1)), m>=19, min over single options of max over the block (exact at step right-ends)
import sys
from fractions import Fraction
exec(open('gapfix.py').read().split("mode=sys.argv[1]")[0])
mode=sys.argv[1]
O=[o for o in opts if mode=='any' or o[4]]
worst=Fraction(0); wm=None
for m in range(19,91):
    lo,hi=1<<m,(1<<(m+1))-1
    best=None
    for B,rs,over,Hx,sh,b,e,s in O:
        Qlo,Qhi=lo//B,hi//B
        if Qlo-over<=0 or Qhi-over+Hx>BASE or Qhi-Qlo>5000: continue
        mx=Fraction(0)
        for Q in range(Qlo,Qhi+1):
            n=min((Q+1)*B-1,hi)   # right end of step within block
            mx=max(mx,Fraction(2*n,rs*(Q-over))-1)
        if best is None or mx<best[0]: best=(mx,(b,e,s,sh))
    if best[0]>worst: worst,wm=best[0],(m,best[1])
print(mode,'tail m=19..90 worst block bound',float(worst),wm)
