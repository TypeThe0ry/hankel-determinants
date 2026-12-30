# Rigorous (ball arithmetic) check for Q6.3 optimal bound.
# Region: x in [x0, 2], theta in [0, pi], z = x e^{i theta}, x0=(3+sqrt5)/4.
# Claims: (i) for L'>=3: |F_L'| / (1-(2x)^-L') < 2x ;  (iii) for L>=2: |F_L| (2x)^L > 2x.
# F_L = sum_{i=1}^L (2z)^(1-i) (z-1)/(z^i-1).  Tail for L>LM: |F_L-F_LM| <= sum_{i>LM} (2x)^(1-i)(x+1)/(x^i-1) <= T.
from flint import arb, acb, ctx
ctx.prec=80
LM=30
x0=(3+arb(5).sqrt())/4
def check(xb,tb):
    z=acb(xb)*acb(0,tb).exp() if False else acb(xb*tb.cos(), xb*tb.sin())
    tx=2*xb
    # tail bound: sum_{i>LM} (2x)^(1-i)(x+1)/(x^i-1) <= (x+1)/(x^(LM+1)-1) * (2x)^(-LM)/(1-1/(2x))
    T=(xb+1)/(xb**(LM+1)-1)*tx**(-LM)/(1-1/tx)
    F=acb(0); 
    for L in range(1,LM+1):
        F=F+(2*z)**(1-L)*(z-1)/(z**L-1)
        a=abs(F)   # arb ball
        if not a.is_finite(): return False
        if L>=3:
            if not (a/(1-tx**(-L)) < tx): return False
        if L>=2:
            if not (a*tx**L > tx): return False
    # L>LM
    aU=abs(F)+T; aL=abs(F)-T
    if not (aU/(1-tx**(-LM)) < tx): return False
    if not (aL*tx**(LM+1) > tx): return False
    return True
import sys
pi=arb.pi()
lo=float(x0.lower()) ; 
stack=[(arb("1.30901699437494"), arb(2.0), arb(0), pi)]   # 1.30901699437494742... = x0 rounded DOWN
# ensure left endpoint <= x0
assert arb("1.30901699437494") < x0
n=0; maxdepth=0
stack=[(s[0],s[1],s[2],s[3],0) for s in stack]
while stack:
    xa,xb_,ta,tb_,d=stack.pop()
    xb=xa.union(xb_); tb=ta.union(tb_)
    n+=1; maxdepth=max(maxdepth,d)
    if check(xb,tb): continue
    if d>60: print('FAIL at',xa,xb_,ta,tb_); sys.exit(1)
    xm=(xa+xb_)/2; tm=(ta+tb_)/2
    xm=arb(xm.mid()); tm=arb(tm.mid())
    if d%2==0: stack+= [(xa,xm,ta,tb_,d+1),(xm,xb_,ta,tb_,d+1)]
    else: stack+= [(xa,xb_,ta,tm,d+1),(xa,xb_,tm,tb_,d+1)]
print('VERIFIED on [x0-,2]x[0,pi]; boxes',n,'max depth',maxdepth)
