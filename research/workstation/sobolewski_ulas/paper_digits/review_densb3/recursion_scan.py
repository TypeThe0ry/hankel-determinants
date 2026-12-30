# Independent recursion scan with the paper's printed maps/increments (pure Fractions, no supplement code).
# For m with leading digit >= l: x along prefixes, x in I, C_rho != 0 (log C polys at (x,1) normalisation),
# theta_{m+1}; zero set vs Conjecture conj:bminus3; window identity on random long orders.
import sys, random
from fractions import Fraction as F
b = int(sys.argv[1]); NMAX = int(sys.argv[2]); a = b - 3
l = {6: 2, 8: 4}[b]
lo, hi = {6: (F(-1, 2), F(1, 6)), 8: (F(-1, 10), F(1, 10))}[b]
if b == 6:
    phi1 = lambda x: (2*x**3-2*x+1)/(x**4+9*x**2-2*x-9)
    phi2 = lambda x: (2*x-1)/(x**2+4*x+10)
    gA = lambda x: -(x**4-2*x**2+2*x+1)/((x-2)*(x**2-x+1)*(x**2+3*x+3))
    gB = lambda x: x/(3*x**2+1)
    gC = lambda x: 1/(4-x)
    XM = {0: (lambda u: u/6, 0), 1: (phi1, 0), 2: (phi2, 0), 3: (lambda u: F(1, 6), 0), 4: (phi2, 1), 5: (phi1, 1)}
    IN = {0: (gA, 0), 1: (gA, 0), 2: (gB, 0), 3: (gC, 0), 4: (gC, 1), 5: (gB, 1)}
    # C_rho/(t-normalisation) as functions of (u,v) with Om=v-u (d=x, t=1) -- from recursions_dens.log
    CC = {0: lambda u, v: -(2-u)*(u*u-u+1)*(u*u+3*u+3), 1: lambda u, v: -(2-u)*(u*u-u+1)*(u*u+3*u+3),
          2: lambda u, v: (3*u*u+1)*(v-u), 3: lambda u, v: (4-u)*(v-u)**2, 4: lambda u, v: (4-v)*(v-u)**2,
          5: lambda u, v: -(3*v*v+1)*(v-u)}
else:
    phi1 = lambda x: (3*x**4+x**2-4*x+1)/(x**6+16*x**3-2*x**2+8*x-20)
    phi2 = lambda x: -(x**2-4*x+1)/(4*x**3+5*x**2-8*x+21)
    phi3 = lambda x: -1/(4*x-15)
    gA = lambda x: -(2*x**5-6*x**2+2*x+1)/((x-2)*(x**2+2*x+2)*(x**4+2*x**2-4*x+2))
    gB = lambda x: -x*(2*x-1)/((x+1)*(x**3+3*x**2-3*x+1))
    gC = lambda x: -1/(6*(x-1))
    z = lambda x: F(0)
    XM = {0: (lambda u: u/8, 0), 1: (phi1, 0), 2: (phi2, 0), 3: (phi3, 0), 4: (z, 0), 5: (phi3, 1), 6: (phi2, 1), 7: (phi1, 1)}
    IN = {0: (gA, 0), 1: (gA, 0), 2: (gB, 0), 3: (gC, 0), 4: (z, 0), 5: (z, 0), 6: (gC, 1), 7: (gB, 1)}
    CC = {0: lambda u, v: (2-u)*(u*u+2*u+2)*(u**4+2*u*u-4*u+2), 1: lambda u, v: (2-u)*(u*u+2*u+2)*(u**4+2*u*u-4*u+2),
          2: lambda u, v: -(u+1)*(v-u)*(u**3+3*u*u-3*u+1), 3: lambda u, v: -6*(1-u)*(v-u)**2, 4: lambda u, v: (v-u)**3,
          5: lambda u, v: (v-u)**3, 6: lambda u, v: 6*(1-v)*(v-u)**2, 7: lambda u, v: -(v+1)*(v-u)*(v**3+3*v*v-3*v+1)}
# one-digit values from actual determinants (independently verified in actual_dets.py, mod p)
X = {1: F(0)}
def digs(m):
    d = []
    while m: d.append(m % b); m //= b
    return d[::-1]
def xval(k):
    """x_k for k in R (leading digit >= l or power of b), by the paper maps"""
    if k in X: return X[k]
    q, rho = divmod(k, b)
    if q == 0:
        raise ValueError
    f, w = XM[rho]
    src = q if w == 0 else q + 1
    X[k] = f(xval(src)); return X[k]
# one-digit k in R: paper values
one = {6: {2: F(0), 3: F(1, 6), 4: F(-1, 10), 5: F(-1, 9), 6: F(0)}, 8: {4: F(0), 5: F(1, 15), 6: F(-1, 21), 7: F(-1, 20), 8: F(0)}}[b]
X.update(one)
TH = {1: F(0)}
CZ = [0]; IBAD = [0]; NEQ = [0]
def theta(n):
    if n in TH: return TH[n]
    m = n - 1; mp, e = divmod(m, b)
    q, rho = divmod(n, b)
    n0 = -(-n // b)
    if q == 0:  # leading digit, q=0: Pi_0
        # increments at Pi_0: x_0=inf, x_1=0 -> evaluate -E/C directly from known values
        raise ValueError
    u = xval(q); v = xval(q + 1) if rho != 0 else None
    for w in (u, v):
        if w is not None and not (lo <= w <= hi): IBAD[0] += 1
    if v is not None and u == v: NEQ[0] += 1
    cval = CC[rho](u, v if v is not None else F(0))
    if cval == 0: CZ[0] += 1
    g, w = IN[rho]
    TH[n] = theta(n0) + g(u if w == 0 else v)
    return TH[n]
# leading digits: theta for one-digit m=d>=l computed from actual determinants: use the recursion at Pi_0 via limits
# x_0=inf: increments at q=0 for rho=l+1..b-1, and rho=0 with q=1 (m=b-1)
import sympy as sp
xs = sp.symbols('x')
def lim_inf(gexpr):
    return F(sp.Rational(sp.limit(gexpr, xs, sp.oo)))
# For q=0 and rho<=b/2 the increment uses x_0=inf; for rho>b/2 it uses x_1=0.
for d in range(l, b):
    n = d + 1
    q, rho = divmod(n, b)
    g, w = IN[rho]
    if q == 1:  # d=b-1, rho=0, q=1, uses x_1=0
        TH[n] = g(F(0))
    elif w == 1:
        TH[n] = g(F(0))
    else:  # q=0, rho<=b/2: x_0=inf; b=6 rho=3: g_C(inf)=0 ; b=8 rho=5 is w=1 (not here)
        assert (b, rho) in ((6, 3), (8, 5))
        TH[n] = F(0)
def conj(m):
    d = digs(m)
    if b == 6: return m in (2, 4, 13)
    if d[0] not in (b-4, b-2) or any(e not in (1, 3, b-4, b-2) for e in d): return False
    for i in range(1, len(d)):
        if d[i] == 1 and d[i-1] != b-4: return False
        if d[i] == b-2 and d[i-1] != 3: return False
    return True
zs = []; dis = 0
for n in range(2, NMAX + 1):
    m = n - 1
    if digs(m)[0] < l: continue
    t = theta(n)
    if (t == 0) != conj(m): dis += 1
    if t == 0: zs.append(m)
print('b=%d n<=%d leading>=%d: zeros %d (first %s), disagreements with conjecture %d, x outside I %d, x_q==x_{q+1} %d, C==0 %d'
      % (b, NMAX, l, len(zs), zs[:12], dis, IBAD[0], NEQ[0], CZ[0]))
# window identity on random long orders
R, (e1, e2) = {6: ((2, 3), (0, 2)), 8: ((3, 4), (1, 2))}[b]
Dclaim = {6: F(-22642271, 880517924), 8: F(-1, 6)}[b]
random.seed(7); errs = 0
for trial in range(40):
    top = [random.randrange(l, b)] + [random.randrange(b) for _ in range(random.randrange(0, 2))]
    low = [random.randrange(b) for _ in range(random.randrange(0, 2))]
    def mk(e):
        m = 0
        for dd in top + list(R) + [e] + list(R) + low: m = b*m + dd
        return m
    TH.clear(); TH[1] = F(0)
    for d in range(l, b):
        n = d + 1; q, rho = divmod(n, b); g, w = IN[rho]; TH[n] = g(F(0)) if (q == 1 or w == 1) else F(0)
    diff = theta(mk(e1) + 1) - theta(mk(e2) + 1)
    errs += diff != Dclaim
print('window identity, 40 random orders up to %d digits: errors %d' % (2 + 5 + 1, errs))
