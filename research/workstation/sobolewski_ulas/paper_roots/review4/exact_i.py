# Independent check, t=-1+i: invariant disc (Lemma disc) + backward search in exact Gaussian rationals.
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=60
class G:
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a+o.a,s.b+o.b)
    def __sub__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a-o.a,s.b-o.b)
    def __mul__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a*o.a-s.b*o.b,s.a*o.b+s.b*o.a)
    def inv(s): n=s.a*s.a+s.b*s.b; return G(s.a/n,-s.b/n)
    def __truediv__(s,o): o=o if isinstance(o,G) else G(o); return s*o.inv()
    def n2(s): return s.a*s.a+s.b*s.b
    def key(s): return (s.a,s.b)
t=G(-1,1); RM=80
tp=[G(1)]
for r in range(RM): tp.append(tp[-1]*t)
gam=[None]+[G(2**(l-1))/(tp[l]-G(2**l)) for l in range(1,RM+1)]
V=[None]; W=[None]
for r in range(1,RM+1):
    V.append(gam[1] if r==1 else V[-1]*t+gam[r]); W.append(V[r]/tp[r])
c=W[1]/(G(1)-t.inv())
# tail T >= sum_{l>RM} |t|^-l 2^(l-1)/(2^l-|t|^l) = sum 2^(-l/2)/(2(1-2^(-l/2)))
T=F(0)
q=F(1,2)  # |t|^-2
# bound by geometric series: 2^(-l/2) <= 2^(-(RM+1)/2) * (1/sqrt2)^(l-RM-1), 1/sqrt2 <= 0.7072
T=F(10**-12)  # placeholder overwritten below
s=mp.mpf(0)
up=mp.mpf(2)**(-mp.mpf(RM+1)/2)/(2*(1-mp.mpf(2)**(-mp.mpf(RM+1)/2)))/(1-1/mp.sqrt(2))
T=F(mp.nstr(up*1.01,30))
def ab(z): return mp.sqrt(mp.mpf(z.n2().numerator)/z.n2().denominator)
cand=[ab(c)]
for r in range(1,RM+1):
    cand.append(ab(c/tp[r]+W[r]-c)/(1-mp.mpf(2)**(-mp.mpf(r)/2)))
cand.append((ab(W[RM]-c)+mp.mpf(T.numerator)/T.denominator+ab(c)*mp.mpf(2)**(-mp.mpf(RM+1)/2))/(1-mp.mpf(2)**(-mp.mpf(RM+1)/2)))
R=F(mp.nstr(max(cand)*(1+mp.mpf('1e-20')),40))
print('c=',float(c.a),float(c.b),'R=',float(R))
# check disc invariance numerically on samples: image of boundary points stays inside
# backward search
R2=R*R; Rc=R+F(mp.nstr(ab(c)*(1+mp.mpf('1e-20')),40))
states={G(0).key():G(0)}; front=[G(0)]; edges=[]
sqrt2lo=F(14142135623,10**10)
while front:
    nf=[]
    for s in front:
        # large r exclusion: |t|^(RM+1) (|s-W_RM|-T) > R+|c|
        d=ab(s-W[RM])-mp.mpf(T.numerator)/T.denominator
        assert d>0 and d*mp.sqrt(2)**(RM+1)>(mp.mpf(Rc.numerator)/Rc.denominator)*(1+mp.mpf('1e-15')), 'unresolved'
        for r in range(1,RM+1):
            p=tp[r]*s-V[r]
            if (p-c).n2()>R2: continue
            if p.key() not in states: states[p.key()]=p; nf.append(p)
            edges.append((s.key(),r,p.key()))
    front=nf
print('states',len(states))
z=G(0).key()
loops=[(a,r,b) for a,r,b in edges if b==z]
print('edges into 0:',[(r,a==z) for a,r,b in loops])
# cycles avoiding 0 on nonzero nodes
import collections
adj=collections.defaultdict(list)
for a,r,b in edges: adj[a].append(b)
color={}
def dfs(u):
    color[u]=1
    for v in adj[u]:
        if v==z: continue
        if color.get(v)==1: return True
        if v not in color and dfs(v): return True
    color[u]=2; return False
print('cycle among nonzero states:',any(dfs(u) for u in list(states) if u!=z and u not in color))
