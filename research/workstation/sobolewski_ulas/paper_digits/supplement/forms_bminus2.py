# closed formulas of Proposition 8.3 (digit a=b-2); U_n, F, R2=F/x, P1=-(P1'), Q2, S, E0=1+xU_{b-1}
# names in the paper: R2 = F_1, P1 = -Y_3, Q2 = Y_2, S = Y_1, E0 = Lambda
from fractions import Fraction as Fr
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def pscale(a,c): return [c*v for v in a]
def pmulx(a,k=1): return [0]*k+a
def Up(n):
    a,b=[0],[1]
    for _ in range(n): a,b=b,padd(b,pscale(pmulx(a),-1))
    return a
def trim(a):
    while len(a)>1 and a[-1]==0: a=a[:-1]
    return a
def divx(a,k):
    assert all(v==0 for v in a[:k]),a[:k]; return a[k:] or [0]
_cache={}
def polys(b):
    if b in _cache: return _cache[b]
    Ub,Ub1,Ub2,Ubm1,Ubp1=Up(b),Up(b+1),Up(b+2),Up(b-1),Up(b-1)
    V=padd(Up(b+1),pscale(pmulx(Up(b-1)),-1))
    F=padd(padd([1],pscale(V,-1)),pmulx([1],b))
    R2=divx(F,1); P1=divx(padd(pscale(pmulx(Ub),b),pscale(F,-1)),2)
    Q2=divx(padd(padd(pmulx([b]),Ub2),[-1]),2); S=divx(padd([1],pscale(Ub1,-1)),1)
    E0=padd([1],pmulx(Ubm1))
    _cache[b]=dict(U=trim(Ub),R2=trim(R2),P1=trim(P1),Q2=trim(Q2),S=trim(S),E0=trim(E0)); return _cache[b]
def hom(p,deg,d,t):
    p=trim(p); assert len(p)-1<=deg,(len(p),deg)
    return sum(Fr(c)*Fr(d)**i*Fr(t)**(deg-i) for i,c in enumerate(p))
def table(b,d,t,dp,tp):
    P=polys(b); g=Fr(dp)*t-Fr(d)*tp; r={}
    R2=hom(P['R2'],b-1,d,t)
    r[0]=((d*R2,b*t*R2),(R2,-hom(P['E0'],b-1,d,t)))
    r[1]=((g*hom(P['U'],b-2,d,t),g*hom(P['P1'],b-2,d,t)),r[0][1])
    r[2]=((g*g*Fr(t)**(b-4),g*g*hom(P['Q2'],b-4,d,t)),(g*hom(P['S'],b-3,d,t),-g*Fr(t)**(b-3)))
    for rho in range(3,b-2): r[rho]=((0,0),(0,0))
    if b>=6:
        r[3]=((0,g**3*Fr(t)**(b-6)),(g*g*Fr(t)**(b-5),0))
        if b>=7: r[b-3]=((0,g**3*Fr(tp)**(b-6)),(0,0))
    r[b-2]=((g*g*Fr(tp)**(b-4),g*g*hom(P['Q2'],b-4,dp,tp)),(g*g*Fr(tp)**(b-5),0))
    r[b-1]=((g*hom(P['U'],b-2,dp,tp),g*hom(P['P1'],b-2,dp,tp)),(g*hom(P['S'],b-3,dp,tp),-g*Fr(tp)**(b-3)))
    return r
