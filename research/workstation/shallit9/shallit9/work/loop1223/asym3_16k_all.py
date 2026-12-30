import sys
BASE=int(sys.argv[1])
src=open('gapfix16k.py').read().split("mode=sys.argv[1]")[0].replace('BASE=int(os.environ.get("BASE","131072"))','BASE=%d'%BASE)
exec(src)
for m in range(48,161):
    lo,hi=1<<m,(1<<(m+1))-1; best=None
    for B,rs,over,Hx,sh,b,e,s in opts:
        Qlo,Qhi=lo//B,hi//B
        if Qlo-over<=0 or Qhi-over+Hx>BASE: continue
        # worst over steps: right ends; ratio rank/n minimal at n=(Q+1)B-1; monotone-ish, sample all Q if few else endpoints of each Q is too many: use exact min over Q of rs*(Q-over)/((Q+1)B-1)
        import math
        f=lambda Q: rs*(Q-over)/min((Q+1)*B-1,hi)
        mn=min(f(Qlo),f(Qhi))  # f increasing in Q (since over>=1): min at Qlo
        if best is None or mn>best[0]: best=(mn,(b,e,s))
    print('BASE',BASE,'n in [2^%d,2^%d): rank >= %.5f n, gap %.5f'%(m,m+1,best[0],2/best[0]-1),best[1])
