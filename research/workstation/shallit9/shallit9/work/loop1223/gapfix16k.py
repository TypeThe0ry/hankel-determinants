# exact sup of 2n/rank-1 with: templates certified, s>=e (shift trick, H') or any s (no shift, H), rank>=max(rho,BASE)
import sys
from fractions import Fraction
import os
BASE=int(os.environ.get("BASE","131072"))
T=[(16,4),(32,6),(64,9),(128,14),(256,21),(512,30),(1024,43),(2048,62),(4096,88),(8192,126),(16384,179)]
def cd(x,y): return -(-x//y)
opts=[]  # (B, r*s, over, parentslack) ; rank = rs*(Q-over) if Q-over>0 and q+Hx<=BASE
for b,e in T:
    L=(e+1)*(e+2)//2; r=e*(e+1)//2
    for ls in range(0,80):
        s=1<<ls
        A=(L-1)*(e-1)+2*e*(s-1); G=L*(e-1)+2*e*(s-1)
        U=cd(A,s); H=1+cd(G,s)
        for shift in ([True,False] if s>=e else [False]):
            Hx=H-(e-1) if shift else H
            over=max(Hx+U+1,e)
            opts.append((b*s,r*s,over,Hx,shift,b,e,s))
mode=sys.argv[1]  # 'shift' | 'any'
useBase=sys.argv[2]=='1'
O=[o for o in opts if (o[4] or mode=='any') and not (mode=='shift' and not o[4])]
def rank(n):
    best=BASE if useBase else 0; arg=None
    for B,rs,over,Hx,sh,b,e,s in O:
        Q=n//B; q=Q-over
        if q>0 and q+Hx<=BASE and rs*q>best: best=rs*q; arg=(b,e,s,sh)
    return best,arg
hi=int(sys.argv[3]) if len(sys.argv)>3 else 1<<19
w=None
for n in range(BASE+1,hi):
    rk,arg=rank(n); k=Fraction(2*n,rk)-1
    if w is None or k>w[0]: w=(k,n,rk,arg)
print(mode,'useBase',useBase,'sup on (BASE,%d):'%hi,w[0],float(w[0]),'n',w[1],'rank',w[2],w[3])
