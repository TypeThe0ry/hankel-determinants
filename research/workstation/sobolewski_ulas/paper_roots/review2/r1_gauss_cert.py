# Referee 2: independent, fully exact re-check of Theorem thm:cert (i) for t = -1+i.
# Arithmetic in Q(i) with Fractions; every comparison with the bound C is an exact rational comparison.
# Does NOT use python-flint or cert.py.
from fractions import Fraction as F
from math import isqrt
import sys

class G:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = o if isinstance(o, G) else G(o); return G(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, G) else G(o); return G(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return G(o) - s
    def __neg__(s): return G(-s.a, -s.b)
    def __mul__(s, o): o = o if isinstance(o, G) else G(o); return G(s.a*o.a - s.b*o.b, s.a*o.b + s.b*o.a)
    __rmul__ = __mul__
    def n2(s): return s.a*s.a + s.b*s.b          # |z|^2, exact (same for both embeddings i -> +-i)
    def inv(s): n = s.n2(); return G(s.a/n, -s.b/n)
    def __truediv__(s, o): o = o if isinstance(o, G) else G(o); return s*o.inv()
    def key(s): return (s.a, s.b)
    def iszero(s): return s.a == 0 and s.b == 0

def sqrt_up(q, prec=10**30):   # rational upper bound for sqrt(q), q >= 0 rational
    q = F(q); x = isqrt(int(q * prec * prec)) + 1
    return F(x, prec)
def sqrt_lo(q, prec=10**30):
    q = F(q); x = isqrt(int(q * prec * prec))
    return F(x, prec)

t = G(-1, 1)
R = int(sys.argv[1]) if len(sys.argv) > 1 else 80
tpow = [G(1)]
for _ in range(R + 1): tpow.append(tpow[-1]*t)
gam = [None] + [G(2**(l-1)) / (tpow[l] - 2**l) for l in range(1, R + 1)]
W = [None]; V = [None]; acc = G(0)
for r in range(1, R + 1):
    acc = acc + gam[r] / tpow[r]
    W.append(acc); V.append(acc * tpow[r])
# sanity: V_2 = 0
assert V[2].iszero(), V[2].key()
# tail: for l > R, |t^-l gamma(l)| = 2^(l-1) / (2^(l/2) |t^l - 2^l|) <= 2^(l-1)/(2^(l/2)(2^l-2^(l/2))) = 1/(2(2^(l/2)-1))
# sum_{l>R} <= sum_{l>R} 2^(-l/2) / (2 (1 - 2^(-(R+1)/2)))  = 2^(-(R+1)/2) / (2 (1-2^(-(R+1)/2)) (1-2^(-1/2)))
s2lo = sqrt_lo(2); s2hi = sqrt_up(2)
x = F(1, 2**((R+1)//2)) * (1/s2lo if (R+1) % 2 else 1)  # upper bound for 2^(-(R+1)/2)
inv_s2_hi = 1/s2lo                                         # upper bound for 2^(-1/2)
tail = x / (2*(1 - x)*(1 - inv_s2_hi))
M = sqrt_up(max(W[r].n2() for r in range(1, R + 1))) + tail   # >= sup_r |W_r|
C = M / (1 - inv_s2_hi)                                          # >= M/(1-|t|^-1)
C2 = C*C
print('R', R, 'tail<=', float(tail), 'M<=', float(M), 'C<=', float(C))

def large_r_excluded(s):
    # predecessor via r > R: |t^r s - V_r| = 2^(r/2) |s - W_r| >= 2^((R+1)/2) (|s - W_R| - tail)
    d = sqrt_lo((s - W[R]).n2()) - tail
    if d <= 0: return False
    lo = F(2**((R+1)//2)) * (s2lo if (R+1) % 2 else 1)
    return d * lo > C

zero = G(0)
idx = {zero.key(): 0}; states = [zero]; frontier = [0]; edges = []; unres = 0
while frontier:
    nf = []
    for i in frontier:
        s = states[i]
        if not large_r_excluded(s): unres += 1
        for r in range(1, R + 1):
            p = tpow[r]*s - V[r]
            if p.n2() > C2: continue
            k = p.key()
            if k not in idx: idx[k] = len(states); states.append(p); nf.append(idx[k])
            edges.append((idx[k], r, i))     # forward edge p --r--> s
    frontier = nf
print('states', len(states), 'unresolved', unres)
# forward graph: u --r--> v ; nodes on 0->0 paths = reachable from 0 forward (all reach 0 by construction)
fw = {}
for u, r, v in edges: fw.setdefault(u, []).append((r, v))
reach = {0}; st = [0]
while st:
    u = st.pop()
    for r, v in fw.get(u, []):
        if v not in reach: reach.add(v); st.append(v)
# cycle among nonzero reachable nodes (Kahn topological sort)
nz = [u for u in reach if u != 0]
indeg = {u: 0 for u in nz}
for u in nz:
    for r, v in fw.get(u, []):
        if v != 0 and v in indeg: indeg[v] += 1
q = [u for u in nz if indeg[u] == 0]; seen = 0
while q:
    u = q.pop(); seen += 1
    for r, v in fw.get(u, []):
        if v != 0 and v in indeg:
            indeg[v] -= 1
            if indeg[v] == 0: q.append(v)
acyclic = (seen == len(nz))
# elementary 0->0 paths (forward labels = composition read from the bottom)
paths = []
def dfs(u, lab):
    for r, v in fw.get(u, []):
        if v == 0: paths.append(tuple(lab + [r]))
        elif v in reach: dfs(v, lab + [r])
if acyclic: dfs(0, [])
print('acyclic', acyclic, 'elementary paths (bottom-first)', paths)
print('CERTIFIED' if unres == 0 and acyclic and paths == [(2,)] else 'NOT CERTIFIED')
