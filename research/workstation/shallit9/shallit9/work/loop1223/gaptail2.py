import sys,math
from fractions import Fraction
BASE=int(sys.argv[1]); m0=int(sys.argv[2])
src=open('gapfix.py').read().split("mode=sys.argv[1]")[0].replace('BASE=int(os.environ.get("BASE","131072"))','BASE=%d'%BASE)
exec(src)
worst=Fraction(0); wm=None; last=None
for m in range(m0,100):
    lo,hi=1<<m,(1<<(m+1))-1
    best=None
    for B,rs,over,Hx,sh,b,e,s in opts:
        Qlo,Qhi=lo//B,hi//B
        if Qlo-over<=0 or Qhi-over+Hx>BASE or Qhi-Qlo>3000: continue
        mx=max(Fraction(2*min((Q+1)*B-1,hi),rs*(Q-over))-1 for Q in range(Qlo,Qhi+1))
        if best is None or mx<best[0]: best=(mx,(b,e,s,sh))
    if best is None: print('no option at m',m); break
    last=(m,float(best[0]),best[1])
    if best[0]>worst: worst,wm=best[0],(m,best[1])
print('BASE',BASE,'tail m=%d..99 worst block bound %.5f'%(m0,float(worst)),wm,' last block',last)
