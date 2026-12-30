"""Check Lemma W3, Lemma red8, the closed forms for P^{(3,mu)}, cases (i)-(iii), and the
j=3 version of Lemma tri (k=9), from the definitions."""
import sys
from flint import fmpz_mat, fmpq
from common import *

c = 2
NQ = int(sys.argv[1]) if len(sys.argv) > 1 else 60   # range of q / p checks
UMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 26

W0 = Fam(Wt(0)); W1 = Fam(Wt(1)); W2 = Fam(Wt(2)); W3 = Fam(Wt(3))
H1 = Fam(H(1)); H3 = Fam(H(3))
fails = []
def chk(cond, *info):
    if not cond:
        fails.append(info); print('FAIL', info)

# ---------- Lemma W3 ----------
for q in range(0, NQ // 3 + 2):
    D1, S1, G1, D1n = W1.det(q), W1.T(q), W1.bord(q), W1.det(q + 1)
    # n = 3q
    n = 3 * q
    D3, S3 = W3.det(n), W3.T(n)
    # D3(c) = (D3-S3) + c S3  must be eps*(D1^3 + 3 c D1^2 S1)
    a0, a1 = D1**3, 3 * D1**2 * S1
    ok = (D3 - S3 == a0 and S3 == a1) or (D3 - S3 == -a0 and S3 == -a1)
    chk(ok, 'W3 D 3q', q)
    chk(abs(W3.bord(n)) == abs(G1) * D1**2, 'W3 G 3q', q)
    for rho, Dn in ((1, D1), (2, D1n)):
        n = 3 * q + rho
        D3, S3 = W3.det(n), W3.T(n)
        chk(D3 == S3 and abs(S3) == G1**2 * abs(Dn), 'W3 D', n)
    chk(W3.bord(3 * q + 1) == 0, 'W3 G 3q+1', q)
    chk(abs(W3.bord(3 * q + 2)) == abs(G1) * D1n**2, 'W3 G 3q+2', q)
for n in range(0, NQ + 1):
    win = any(inD(e) for e in range(n - 1, n + 4))
    chk((W3.det(n) != 0) == win, 'W3 zero set', n)
    if W3.det(n) == 0: chk(W3.T(n) == 0, 'S3=0', n)
    else:
        s = W3.ratio(n)
        if n % 3 == 0:
            s1 = W1.ratio(n // 3)
            chk(s == 3 * s1 / (1 + 3 * s1), 'sigma3 3q', n)
        else:
            chk(s == 1, 'sigma3=1', n)
    q, rho = divmod(n, 3)
    g3nz = (rho in (0, 2)) and (inD(q) or inD(q + 1))
    chk((W3.bord(n) != 0) == g3nz, 'G3 zero set', n)
print('Lemma W3 checked, n <=', NQ)

# ---------- Lemma red8 ----------
def sizes(n):
    q, rho = divmod(n, 3)
    return [q + (r < rho) for r in range(3)]

def Mdet(n0, n1, x):
    N = n0 + n1
    def ent(a, b):
        ca, ia = (0, a) if a < n0 else (1, a - n0)
        cb, ib = (0, b) if b < n0 else (1, b - n0)
        y = ia + ib
        if ca == 0 and cb == 0: return s3(y + 2) + x
        if ca != cb: return 1 - c * w(y + 3)
        return c * w(y + 3)
    if N == 0: return 1
    return int(fmpz_mat(N, N, [ent(a, b) for a in range(N) for b in range(N)]).det())

H8 = Fam(H(8))
def P3(mu, p, x):
    return (W2.det(p) * H3.det(p + 1) + c * W2.det(p + 1) * H3.det(p)
            + ((x + 2 * mu - 3) * W2.det(p) - fmpq(mu * mu, c) * W2.T(p)) * H3.T(p + 1)
            + c * ((x + 2 * mu - 3) * W2.det(p + 1) - fmpq(mu * mu, c) * W2.T(p + 1)) * H3.T(p)
            - 2 * mu * W2.bord(p) * H3.bord(p))
def Phi3(p):
    return W2.det(p) * H3.T(p + 1) + c * W2.det(p + 1) * H3.T(p)

for n in range(1, NQ + 1):
    n0, n1, n2 = sizes(n)
    m2, m1, m0 = Mdet(n0, n1, 2), Mdet(n0, n1, 1), Mdet(n0, n1, 0)
    E = m1 - m0
    chk(m2 - m1 == E, 'M linear', n)
    rhs = (-c)**n2 * (W3.det(n2) * m2 + fmpq(W3.T(n2), c) * E)
    chk(rhs == H8.det(n), 'red8 main', n)
    p = n1
    for x in (0, 1, 2, fmpq(7, 3)):
        mx = m0 + x * E
        if n0 == n1:
            f = c**p * (W2.det(p) * H3.det(p) + ((x - 1) * W2.det(p) - fmpq(W2.T(p), c)) * H3.T(p))
            chk(mx == f, 'red8 M(p,p)', n, x)
        else:
            chk(mx == c**p * P3(1, p, x), 'red8 M(p+1,p)', n, x)
    if n0 == n1: chk(E == c**p * W2.det(p) * H3.T(p), 'red8 E pp', n)
    else: chk(E == c**p * Phi3(p), 'red8 E p+1,p', n)
print('Lemma red8 checked, n <=', NQ)

# x-values in det H8 at 3q+1
for q in range(0, NQ // 3):
    if W3.det(q) != 0:
        x = 2 + W3.ratio(q) / 2
        chk(abs(H8.det(3 * q + 1)) == abs(c**(2 * q) * W3.det(q) * P3(1, q, x)), 'H8 3q+1 formula', q)
print('H8 3q+1 formula checked')

# ---------- closed forms ----------
def theta3(n): return fmpq(H3.det(n), H3.T(n))
Dlist = [u for u in range(UMAX + 1) if inD(u)]
Dm1 = [u for u in range(UMAX + 1) if inD(u + 1)]
for mu in (1, 2):
    for u in sorted(set(Dlist + Dm1)):
        Kp = 1 + W0.ratio(u + 1) + 2 * W1.ratio(u)
        Kpp = 1 + W0.ratio(u + 1) + 2 * W1.ratio(u + 1)
        for x in (0, 2, fmpq(5, 2)):
            q = 3 * u + 1
            ph = Phi3(q); chk(ph != 0, 'Phi 3u+1', u)
            val = P3(mu, q, x) / ph
            chk(val == theta3(q) + x + 3 * mu - 3 - fmpq(mu * mu, 2) - Kp / 2, 'cf 3u+1', mu, u, x)
            q = 3 * u + 2
            ph = Phi3(q); chk(ph != 0, 'Phi 3u+2', u)
            val2 = P3(mu, q, x) / ph
            chk(val2 == theta3(q + 1) + x + 3 * mu - 3 - fmpq(mu * mu, 2) - Kpp / 2, 'cf 3u+2', mu, u, x)
            if mu == 1:
                th = fmpq(H1.det(u + 1), H1.T(u + 1)); s = W0.ratio(u + 1)
                chk(val == th + x - 1 + (W1.ratio(u) - s) / 2, 'mu1 form 3u+1', u)
                chk(val2 == th + x - 1 + (W1.ratio(u + 1) - s) / 2, 'mu1 form 3u+2', u)
                if x >= 2: chk(val > 0 and val2 > 0, 'pos', u)
    for u in Dlist:
        if u == 0: continue
        Du, Du1 = W0.det(u), W0.det(u + 1)
        g = fmpq(W0.bord(u), Du); dl = fmpq(Du1, Du)
        Dl = W0.ratio(u + 1) - W0.ratio(u)
        r = fmpq(Du * H1.T(u + 1), c * Du1 * H1.T(u))
        wv = g * H1.bord(u) / H1.T(u)
        chk(wv >= 0, 'w>=0', u)
        L = 1 + W0.ratio(u) + 2 * W1.ratio(u)
        E = Dl + (r + 1) * L
        F = fmpq(mu * mu, 2) * (r + 1) - mu * wv / dl - L * wv**2 / (2 * Dl * dl**2)
        chk(F / E > 0, 'F/E>0', mu, u)
        q = 3 * u
        for x in (0, 2, 3):
            val = P3(mu, q, x) / Phi3(q)
            chk(val == theta3(q) + x + 2 * mu - 3 - fmpq(mu * mu, 2) + F / E, 'cf 3u', mu, u, x)
print('closed forms checked, u <=', UMAX)

# ---------- cases (i)-(iii), mu = 1 ----------
for u in range(1, UMAX + 1):
    if inD(u): continue
    if not (inD(u - 1) or inD(u + 1)): continue
    q = 3 * u
    chk(Phi3(q) == 0, 'cases Phi=0', u)
    chk(P3(1, q, 0) != 0, 'cases P!=0', u)
print('cases (i)-(iii) checked')

# ---------- Lemma tri, j = 3 (k = 9) ----------
H9 = Fam(H(9))
for p in range(0, NQ // 3 + 1):
    for rho in (0, 1):
        n = 3 * p + rho
        if n == 0: continue
        m = p + rho
        f = (-1)**p * c**(2 * p) * (W3.det(p)**2 * H3.det(m) + fmpq(3, c) * W3.det(p) * W3.T(p) * H3.T(m))
        chk(H9.det(n) == f or H9.det(n) == -f, 'tri j=3', n)
    n = 3 * p + 2
    chk(abs(H9.det(n)) == abs(c**(2 * p) * H3.T(p + 1) * W3.bord(p)**2), 'tri j=3 b', n)
print('k=9 formulas checked')
print('TOTAL FAILS:', len(fails))
