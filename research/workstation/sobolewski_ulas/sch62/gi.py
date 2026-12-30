from fractions import Fraction as F
class G:
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a-o.a,s.b-o.b)
    def __mul__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a*o.a-s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def __truediv__(s,o):
        o=o if isinstance(o,G) else G(o); n=o.a*o.a+o.b*o.b
        return s*G(o.a/n,-o.b/n)
    def __pow__(s,k):
        r=G(1)
        for _ in range(k): r=r*s
        return r
    def norm(s): return s.a*s.a+s.b*s.b
    def iszero(s): return s.a==0 and s.b==0
def v2(q):
    q=F(q); 
    if q==0: return None
    n,d=q.numerator,q.denominator;k=0
    while n%2==0:n//=2;k+=1
    while d%2==0:d//=2;k-=1
    return k
t=G(-1,1)
def V(s):
    r=G(0)
    for lam in range(1,s+1): r=r+ t**(s-lam)*G(2**(lam-1))/(t**lam-G(2**lam))
    return r
for s in range(1,25):
    x=V(s); print(s, 'zero' if x.iszero() else v2(x.norm()), (v2(x.norm())-s) if not x.iszero() else '')
