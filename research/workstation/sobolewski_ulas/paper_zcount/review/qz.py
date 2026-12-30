# exact arithmetic in Q(zeta_d) for d in {2,3,4,6} (degree <= 2): elements (a,b) = a + b*zeta
from fractions import Fraction as Fr
MIN={2:None,3:(Fr(-1),Fr(-1)),4:(Fr(0),Fr(-1)),6:(Fr(1),Fr(-1))}  # zeta^2 = c1*zeta + c0
class K:
    def __init__(s,d,a,b=0): s.d=d; s.a=Fr(a); s.b=Fr(b) if d!=2 else Fr(0)
    def __add__(s,o): o=s.c(o); return K(s.d,s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return K(s.d,-s.a,-s.b)
    def __sub__(s,o): return s+(-s.c(o))
    def __rsub__(s,o): return s.c(o)-s
    def c(s,o): return o if isinstance(o,K) else K(s.d,o)
    def __mul__(s,o):
        o=s.c(o)
        if s.d==2: return K(2,s.a*o.a)
        c1,c0=MIN[s.d]; bb=s.b*o.b
        return K(s.d,s.a*o.a+bb*c0, s.a*o.b+s.b*o.a+bb*c1)
    __rmul__=__mul__
    def inv(s):
        if s.d==2: return K(2,1/s.a)
        # solve (a+b z)(x+y z)=1 : [a + b c0 ... ] linear system
        c1,c0=MIN[s.d]; a,b=s.a,s.b
        # product = (a x + b y c0) + (a y + b x + b y c1) z
        m11,m12,m21,m22=a,b*c0,b,a+b*c1
        det=m11*m22-m12*m21
        return K(s.d,m22/det,-m21/det)
    def __truediv__(s,o): return s*s.c(o).inv()
    def __pow__(s,e):
        r=K(s.d,1); x=s
        if e<0: x=x.inv(); e=-e
        while e:
            if e&1: r=r*x
            x=x*x; e>>=1
        return r
    def iszero(s): return s.a==0 and s.b==0
    def __repr__(s): return f"({s.a}+{s.b}z)"
def zeta(d): return K(d,-1) if d==2 else K(d,0,1)
def gamma(z,lam): return K(z.d,2**(lam-1))/(z**lam-2**lam)
def U_depth(m,z):
    M=m.bit_length(); b=[(m>>i)&1 for i in range(M)]
    lam=[0]*M; lam[M-1]=1
    for i in range(M-2,-1,-1): lam[i]=1 if b[i]!=b[i+1] else lam[i+1]+1
    s=K(z.d,0)
    for i in range(M): s=s+z**i*gamma(z,lam[i])
    return s
def V(r,z): return sum((z**(r-l)*gamma(z,l) for l in range(1,r+1)),K(z.d,0))
def U_comp(comp,z):
    s=K(z.d,0); q=0
    for r in comp: s=s+z**q*V(r,z); q+=r
    return s
def a_r(r,z): return (1-z**r)*V(1,z)-(1-z)*V(r,z)
