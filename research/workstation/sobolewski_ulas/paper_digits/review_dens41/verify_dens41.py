# Independent referee checks for Section 10 (b,a)=(4,1) of main.tex.
# Uses only the definitions (c, H_n, S_n, D_q, delta_q, tau_q) and compares with
# the recursion / table stated in the paper.  Single-threaded, modest sizes.
import sys, time, random
from fractions import Fraction as F
import flint

def c(m):
    k = 0
    while m:
        k += (m % 4 == 1); m //= 4
    return k
def d(m): return c(m+1) - c(m)

def fz(n, f, shift=0):
    return flint.fmpz_mat(n, n, [f(i+j)+shift for i in range(n) for j in range(n)])

def det_S(n, f):
    """exact (det M, 1^T adj(M) 1) with S = det(M+U) - det(M) (matrix determinant lemma)."""
    if n == 0: return 1, 0
    a = int(fz(n, f).det()); b = int(fz(n, f, 1).det())
    return a, b - a

phi = lambda x: None if x is None else (x*x+1)/(x*x+4*x-2)
def phiN(x): return F(1) if x is None else phi(x)
def g0(x): return F(0) if x is None else -(2*x+1)/((x-2)*(x*x+2*x+2))
def g2(x): return F(1, 2) if x is None else x/(2*x+1)

out = []
def log(*a):
    s = ' '.join(str(t) for t in a); print(s, flush=True); out.append(s)

# ---------- recursion for x_q (paper eq. after Lemma) ----------
QMAX = 3000
x = [None, F(1)]
for k in range(2, QMAX+2):
    q, r = divmod(k, 4)
    x.append(x[q]/4 if r == 0 else phiN(x[q]) if r == 1 else F(-1, 3) if r == 2 else phiN(x[q+1]))

def theta_rec(n):
    th = F(0)
    while n > 1:
        q, r = divmod(n, 4)
        th += g0(x[q]) if r in (0, 1) else (g2(x[q]) if r == 2 else g2(x[q+1]))
        n = (n+3)//4
    return th

# digit/state formulation (eq state41), independent re-implementation
def theta_state(m):
    digs = []
    mm = m
    while mm: digs.append(mm % 4); mm //= 4
    digs.reverse()
    lead = digs[0]
    th = theta_rec(lead+1)          # theta at leading digit
    s = (x[lead], x[lead+1])
    for e in digs[1:]:
        u, v = s
        th += [g0(u), g2(u), g2(v), g0(v)][e]
        s = [(None if u is None else u/4, phiN(u)), (phiN(u), F(-1, 3)),
             (F(-1, 3), phiN(v)), (phiN(v), None if v is None else v/4)][e]
    return th, s

# ---------- 1. delta_q, tau_q directly vs table ----------
QD = int(sys.argv[1]) if len(sys.argv) > 1 else 60
dt = [det_S(q, d) for q in range(QD*4+4)] if False else None
DT = {}
def getDT(q):
    if q not in DT: DT[q] = det_S(q, d)
    return DT[q]
bad = 0
for k in range(1, 4*QD):
    q, rho = divmod(k, 4)
    d0, t0 = getDT(q); d1, t1 = getDT(q+1)
    Om = d1*t0 - d0*t1
    Qf = d0*d0+2*d0*t0+2*t0*t0
    tab = {0: (-d0*(2*t0-d0)*Qf, -4*t0*(2*t0-d0)*Qf),
           1: (-(d0*d0+t0*t0)*Om, -(d0*d0+4*d0*t0-2*t0*t0)*Om),
           2: (-Om*Om, 3*Om*Om),
           3: ((d1*d1+t1*t1)*Om, (d1*d1+4*d1*t1-2*t1*t1)*Om)}[rho]
    dk, tk = getDT(k)
    if (dk, tk) != tab: bad += 1; log('table mismatch delta/tau at k', k, (dk, tk), tab)
    if tk == 0 or (k <= QMAX and F(dk, tk) != x[k]): bad += 1; log('x mismatch', k)
log('delta/tau table (eps=+1) vs direct determinants, 1<=k<%d:' % (4*QD), 'mismatches', bad)
log('Omega(Pi_0) =', getDT(1)[0]*getDT(0)[1] - getDT(0)[0]*getDT(1)[1], '(paper says 1)')

# ---------- 2. det H_n, S_n exact vs recursion; C,E with eps'=(-1)^(q+1) ----------
NH = int(sys.argv[2]) if len(sys.argv) > 2 else 300
t = time.time()
HS = {}
for n in range(1, NH+1):
    HS[n] = det_S(n, c)
bad = 0; badCE = 0; zeros = []
for n in range(1, NH+1):
    h, S = HS[n]
    if h == 0: zeros.append(n)
    if S == 0: bad += 1; log('S_n=0 at', n); continue
    if F(h, S) != theta_rec(n): bad += 1; log('theta mismatch', n, F(h, S), theta_rec(n))
    m = n-1
    if m >= 1 and theta_state(m)[0] != F(h, S): bad += 1; log('state-recursion mismatch', n)
    if n >= 2:
        q, rho = divmod(n, 4); n0 = -(-n//4)
        d0, t0 = getDT(q); d1, t1 = getDT(q+1)
        Om = d1*t0 - d0*t1; Qf = d0*d0+2*d0*t0+2*t0*t0
        C, E = {0: ((2*t0-d0)*Qf, -t0*t0*(2*d0+t0)), 1: ((2*t0-d0)*Qf, -t0*t0*(2*d0+t0)),
                2: (-(2*d0+t0)*Om, d0*Om), 3: (-(2*d1+t1)*Om, d1*Om)}[rho]
        ep = (-1)**(q+1)
        h0, S0 = HS[n0]
        if (h, S) != (ep*(C*h0 - E*S0), ep*C*S0): badCE += 1; log('C/E relation mismatch', n)
        if C == 0: log('C=0 at', n)
        if n <= 4: log('n=%d q=%d rho=%d C=%d E=%d' % (n, q, rho, C, E))
log('exact det H_n, S_n for n<=%d (%.0fs): theta mismatches %d, C/E-relation mismatches (eps\'=(-1)^(q+1)) %d, zeros %s'
    % (NH, time.time()-t, bad, badCE, zeros))

# ---------- 3. window lemma with actual determinants mod two primes ----------
P = [(1 << 61) - 1, 1000000007]
def detS_mod(n, p):
    A = flint.nmod_mat(n, n, [c(i+j) for i in range(n) for j in range(n)], p)
    B = flint.nmod_mat(n, n, [c(i+j)+1 for i in range(n) for j in range(n)], p)
    a = int(A.det()); b = int(B.det()); return a, (b-a) % p
Delta = F(17281, 8190)
def mk(hi, e, lo, lolen):
    m = hi
    for dd in (1, 2, e, 1, 2): m = 4*m + dd
    return m*4**lolen + lo
pairs = [(1, 0, 0), (2, 0, 0), (3, 0, 0)]
for hi, lo, lolen in pairs:
    t = time.time()
    m0, m1 = mk(hi, 0, lo, lolen), mk(hi, 1, lo, lolen)
    th0, s0 = theta_state(m0); th1, s1 = theta_state(m1)
    assert s0 == s1 and th0 - th1 == Delta
    ok = True
    for p in P:
        (h0, S0), (h1, S1) = detS_mod(m0+1, p), detS_mod(m1+1, p)
        # theta0 - theta1 = Delta  <=>  8190 (h0 S1 - h1 S0) = 17281 S0 S1
        lhs = 8190*(h0*S1 - h1*S0) % p; rhs = 17281*S0*S1 % p
        # also: det H_n == theta_rec * S_n
        r0 = (h0*th0.denominator - th0.numerator*S0) % p
        r1 = (h1*th1.denominator - th1.numerator*S1) % p
        ok = ok and bool(lhs == rhs and r0 == 0 and r1 == 0 and S0 != 0 and S1 != 0)
    log('window pair n=%d,%d (m1=%d, m2=%s): Delta identity and theta_rec agree mod both primes: %s  (%.0fs)'
        % (m0+1, m1+1, hi, (lo, lolen), ok, time.time()-t))

# ---------- 4. misc ----------
log('max/min x_q, q<=1250:', float(max(x[1:1251])), float(min(x[1:1251])))
open('/data/projects/math/sobolewski_ulas/paper_digits/review_dens41/verify_dens41.log', 'w').write('\n'.join(out)+'\n')
