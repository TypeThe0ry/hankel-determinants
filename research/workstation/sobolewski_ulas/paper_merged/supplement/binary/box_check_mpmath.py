# Second, independent implementation of the Q6.3 box verification, using mpmath interval arithmetic (no flint).
# Claims on x in [XA,XB] (subset of [x0,2]), theta in [0,pi], z=x e^{i theta}, with
#   F_L = sum_{i=1}^L (2z)^(1-i) (z-1)/(z^i-1):
#   (i)  L>=3: |F_L| < 2x (1-(2x)^-L)        (ii) L>=2: |F_L| (2x)^L > 2x
# L>LM handled by the tail bound T >= sum_{i>LM} (2x)^(1-i) (x+1)/(x^i-1).
import sys
from mpmath import iv, mp
iv.dps=30
LM=26
def absbounds(c):
    m=abs(c)          # interval
    return m.a, m.b
def ok(xa,xb,ta,tb):
    x=iv.mpf([xa,xb]); th=iv.mpf([ta,tb])
    z=iv.mpc(x*iv.cos(th), x*iv.sin(th))
    tx=2*x
    F=iv.mpc(0,0)
    for L in range(1,LM+1):
        zp=iv.mpc(x**L*iv.cos(L*th), x**L*iv.sin(L*th))                    # z^L in polar form
        w=iv.mpc(tx**(1-L)*iv.cos((1-L)*th), tx**(1-L)*iv.sin((1-L)*th))   # (2z)^(1-L)
        F=F+w*(z-1)/(zp-1)
        lo,hi=absbounds(F)
        if L>=3 and not (hi < (tx*(1-tx**(-L))).a): return False
        if L>=2 and not ((lo*tx**L).a > tx.b): return False
    T=((x+1)/(x**(LM+1)-1)*tx**(-LM)/(1-1/tx)).b
    lo,hi=absbounds(F)
    if not (hi+T < (tx*(1-tx**(-LM))).a): return False
    if not (((lo-T)*tx**(LM+1)).a > tx.b): return False
    return True
XA=mp.mpf(sys.argv[1]); XB=mp.mpf(sys.argv[2])
from mpmath import pi as PI
stack=[(XA,XB,mp.mpf(0),mp.mpf('3.1416'),0)]   # 3.1416 > pi (exactly representable bound not needed: any double near 3.1416 exceeds pi)
n=0
while stack:
    xa,xb,ta,tb,d=stack.pop(); n+=1
    if ok(xa,xb,ta,tb): continue
    if d>40: print('FAIL',xa,xb,ta,tb); sys.exit(1)
    xm=(xa+xb)/2; tm=(ta+tb)/2
    stack+=[(xa,xm,ta,tm,d+1),(xm,xb,ta,tm,d+1),(xa,xm,tm,tb,d+1),(xm,xb,tm,tb,d+1)]
print('VERIFIED',sys.argv[1],sys.argv[2],'boxes',n)
