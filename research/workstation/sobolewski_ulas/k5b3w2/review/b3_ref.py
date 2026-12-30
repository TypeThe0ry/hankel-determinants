"""Referee's independent checks of Section 11 (b=3, k=5)."""
import sys, pickle, os
from common import *

b = 3; c = 2
N = int(sys.argv[1]) if len(sys.argv) > 1 else 120
cache = 'seq_b3_%d.pkl' % N
if os.path.exists(cache):
    Z = pickle.load(open(cache, 'rb'))
else:
    s = Seq(3, N)
    Z = dict(D=s.D, S=s.S, G=s.G)
    Z['H5'] = [det(mat(lambda i, j: sdig(i + j + 5, 3), n, n)) for n in range(N + 1)]
    pickle.dump(Z, open(cache, 'wb'))
D, S, G = Z['D']['W0'], Z['S']['W0'], Z['G']['W0']
D1, S1, G1 = Z['D']['W1'], Z['S']['W1'], Z['G']['W1']
D2, S2 = Z['D']['W2'], Z['S']['W2']
h, T, gam = Z['D']['H1'], Z['S']['H1'], Z['G']['H1']
hh, TT, gg = Z['D']['H2'], Z['S']['H2'], Z['G']['H2']
H5 = Z['H5']
iD = lambda m: inD(m, 3)
fails = []
def chk(cond, *msg):
    if not cond:
        fails.append(msg); print('FAIL', *msg)

def ispow2(x):
    x = abs(Fr(x))
    if x == 0: return False
    n, d = x.numerator, x.denominator
    return (n & (n - 1)) == 0 and (d & (d - 1)) == 0

sig = lambda n: Fr(S[n], D[n])
sig1 = lambda n: Fr(S1[n], D1[n])
sig2 = lambda n: Fr(S2[n], D2[n])
th = lambda n: Fr(h[n], T[n])
thh = lambda n: Fr(hh[n], TT[n])

# ---------- 1. Theorem fivethree, exact ----------
for n in range(1, N + 1):
    win = any(iD(m) for m in range(n - 2, n + 6))
    chk(win == (H5[n] != 0), 'thm', n, H5[n])
print('nonsingular orders <= N:', [n for n in range(N + 1) if H5[n] != 0 or n == 0][:60])
print('det H5_1 =', H5[1])

# ---------- 2. Lemma red53 with explicit M(x) ----------
def Mx(n0, n1, x):
    f = lambda i, j: 0
    n = n0 + n1
    def e(i, j):
        if i < n0 and j < n0: return sdig(i + j + 1, 3) + x
        if i < n0 and j >= n0: return 1 - c * (1 + nu(i + (j - n0) + 2, 3))
        if i >= n0 and j < n0: return 1 - c * (1 + nu((i - n0) + j + 2, 3))
        return c * (1 + nu((i - n0) + (j - n0) + 2, 3))
    return det(mat(e, n, n))
for n in range(1, min(N, 75) + 1):
    q, rho = divmod(n, 3)
    n0, n1, n2 = (q + (rho > 0), q + (rho > 1), q)
    m2, m1, m0 = Mx(n0, n1, 2), Mx(n0, n1, 1), Mx(n0, n1, 0)
    E = m1 - m0
    chk(m2 - m1 == E, 'deg', n)
    chk(Fr(H5[n]) == (-c) ** n2 * (D2[n2] * m2 + Fr(S2[n2], c) * E), 'red53', n)
    if n0 == n1:
        p = n0
        for x, mv in ((0, m0), (1, m1), (2, m2)):
            chk(Fr(mv) == c ** p * (D1[p] * hh[p] + ((x - 1) * D1[p] - Fr(S1[p], c)) * TT[p]), 'Mpp', n, x)
        chk(E == c ** p * D1[p] * TT[p], 'Epp', n)
    else:
        p = n1
        P0 = D1[p] * hh[p + 1] + c * D1[p + 1] * hh[p] + (-D1[p] - Fr(S1[p], c)) * TT[p + 1] \
             + c * (-D1[p + 1] - Fr(S1[p + 1], c)) * TT[p] - 2 * G1[p] * gg[p]
        Ph = D1[p] * TT[p + 1] + c * D1[p + 1] * TT[p]
        for x, mv in ((0, m0), (1, m1), (2, m2)):
            chk(Fr(mv) == c ** p * (P0 + x * Ph), 'Mp1', n, x)
        chk(E == c ** p * Ph, 'Ep1', n)
print('red53 explicit done')

def Phat(q, x):
    P0 = D1[q] * hh[q + 1] + c * D1[q + 1] * hh[q] + (-D1[q] - Fr(S1[q], c)) * TT[q + 1] \
         + c * (-D1[q + 1] - Fr(S1[q + 1], c)) * TT[q] - 2 * G1[q] * gg[q]
    return P0 + x * Phihat(q)
def Phihat(q): return D1[q] * TT[q + 1] + c * D1[q + 1] * TT[q]
def P1(p, x):
    return D[p] * h[p + 1] + c * D[p + 1] * h[p] + ((x - 1) * D[p] - Fr(S[p], c)) * T[p + 1] \
        + c * ((x - 1) * D[p + 1] - Fr(S[p + 1], c)) * T[p] - 2 * G[p] * gam[p]
def Phi(p): return D[p] * T[p + 1] + c * D[p + 1] * T[p]

# ---------- 3. (r530)-(r532) against sequences ----------
for n in range(1, N):
    q, rho = divmod(n, 3)
    if rho == 0:
        p = q
        F = c * D2[p] * D1[p] * hh[p] + TT[p] * (c * D2[p] * D1[p] + S2[p] * D1[p] - S1[p] * D2[p])
    elif rho == 2:
        F = c * D2[q] * D1[q + 1] * hh[q + 1] + TT[q + 1] * (c * D2[q] * D1[q + 1] + S2[q] * D1[q + 1] - S1[q + 1] * D2[q])
    else:
        F = c * D2[q] * Phat(q, 2) + S2[q] * Phihat(q)
    if F == 0: chk(H5[n] == 0, 'r53x zero', n)
    else: chk(H5[n] == 0 and False or ispow2(Fr(H5[n]) / F), 'r53x', n, Fr(H5[n]) / F if F else None)
print('r530-r532 done')

# ---------- 4. Lemma hat2 ----------
for p in range(0, (N - 2) // 3):
    for n, rhs in ((3 * p, D1[p] * D[p] * T[p]), (3 * p + 1, D1[p] * Phi(p)), (3 * p + 2, D1[p] * D[p + 1] * T[p + 1])):
        if n == 0: continue
        if rhs == 0: chk(TT[n] == 0, 'hat2a0', n)
        else: chk(ispow2(Fr(TT[n], rhs)), 'hat2a', n)
    if 3 * p + 2 <= N:
        pass
for n in range(1, N):
    chk((TT[n] != 0) == (iD(n) or iD(n + 1) or iD(n - 1)), 'hat2b set', n)
    if TT[n] != 0: chk(thh(n) > 0, 'hat2b pos', n)
for p in range(0, (N - 2) // 3):
    lam = lambda p: 1 + Fr(1, 2) * (sig1(p) - sig(p))
    if p >= 1 and (iD(p) or iD(p - 1)):
        chk(thh(3 * p) == th(p) + lam(p), 'theta3p', p)
    if iD(p) or iD(p + 1):
        chk(thh(3 * p + 2) == th(p + 1) + 1 + Fr(1, 2) * (sig1(p) - sig(p + 1)), 'theta3p2', p)
    if iD(p):
        xp = 2 + Fr(1, 2) * sig1(p)
        chk(thh(3 * p + 1) == P1(p, xp) / Phi(p), 'theta3p1', p)
        if p >= 1: chk(thh(3 * p + 1) > th(p + 1) + lam(p), 'theta3p1 ineq', p)
print('hat2 done')
# twothm recall
for n in range(1, N):
    chk((hh[n] != 0) == any(iD(m) for m in range(n - 2, n + 3)), 'twothm', n)

# ---------- 5. orders 3q+1 ----------
Qmax = (N - 2) // 3
need = [q for q in range(0, Qmax) if iD(q) or iD(q + 1) or iD(q - 1) or iD(q + 2)]
for q in need:
    chk(D2[q] != 0, 'D2 nonzero', q)
    tq = 2 + Fr(1, 2) * sig2(q)
    chk(Phat(q, tq) != 0, 'Phat(tq) nonzero', q)
    # classify as in the paper
    cls = None
    if q == 0: cls = 'q0'
    elif q == 1: cls = 'q1'
    elif iD(q - 1) and not (iD(q) or iD(q + 1) or iD(q + 2)): cls = 'deg1'
    elif iD(q + 2) and not (iD(q) or iD(q + 1) or iD(q - 1)): cls = 'deg2'
    elif q % 3 == 2 and (iD(q // 3) or iD(q // 3 + 1)): cls = '532'
    elif q % 3 in (0, 1) and q // 3 >= 1 and iD(q // 3): cls = '530'
    chk(cls is not None, 'uncovered q', q)
    if cls == 'deg1':
        chk(D1[q + 1] == 0 and S1[q + 1] == 0 and TT[q + 1] == 0 and G1[q] == 0, 'deg1 parts', q)
        chk(Phat(q, tq) == D1[q] * hh[q + 1] and Phat(q, tq) != 0, 'deg1', q)
    if cls == 'deg2':
        chk(D1[q] == 0 and S1[q] == 0 and TT[q] == 0 and G1[q] == 0, 'deg2 parts', q)
        chk(Phat(q, tq) == c * D1[q + 1] * hh[q] and Phat(q, tq) != 0, 'deg2', q)
    if cls == 'q1':
        print('q=1: Phat_1(t_1)/Phihat_1 =', Phat(1, tq) / Phihat(1), ' t_1 =', tq, ' det H5_4 =', H5[4])
    if cls in ('532', '530'):
        for X in (D1[q], D1[q + 1], TT[q], TT[q + 1]): chk(X != 0, 'nonzero quartet', q)
        # (Phatpos) identity, exact
        dl = Fr(D1[q + 1], D1[q]); gh = Fr(G1[q], D1[q])
        rh = Fr(TT[q + 1]) / (c * dl * TT[q]); Dh = gh ** 2 / dl
        chk(Dh == sig1(q + 1) - sig1(q), 'Delta hat', q)
        om = gh * gg[q] * TT[q]; be = thh(q) - thh(q + 1)
        for x in (0, 1, Fr(7, 3)):
            lh = x - 1 - Fr(1, 2) * sig1(q)
            if rh != -1:
                chk(Phat(q, x) / Phihat(q) == lh + thh(q + 1) + (be - Dh / c - om / (dl * TT[q] ** 2)) / (rh + 1), 'Phatpos', q)
            chk(Phat(q, x) / D1[q] == hh[q + 1] + lh * TT[q + 1] + c * dl * (hh[q] + lh * TT[q]) - 2 * gh * gg[q] - gh ** 2 * TT[q], 'Phat eq', q)
        # intr53 (b),(c)
        chk(gg[q] ** 2 == TT[q] * TT[q + 1] * be, 'jac hat', q)
        chk(om == Fr(G1[q], D1[q + 1]) * Fr(gg[q], hh[q + 1]) * dl * thh(q + 1) * TT[q] * TT[q + 1], 'intr c', q)
    print('q=%d class=%s' % (q, cls))
print('need-q list covered')

# solve helper for last entries of inverses
def inv_last(f, n):
    A = flint.fmpq_mat(mat(f, n, n))
    one = flint.fmpq_mat(n, 1, [1] * n)
    el = flint.fmpq_mat(n, 1, [0] * (n - 1) + [1])
    x = A.solve(one); y = A.solve(el)
    return Fr(int(x[n - 1, 0].p), int(x[n - 1, 0].q)), Fr(int(y[n - 1, 0].p), int(y[n - 1, 0].q))
fW1 = lambda i, j: 1 + nu(i + j + 2, 3)
fH2 = lambda i, j: sdig(i + j + 2, 3)

# ---------- 6. Proposition q532 ----------
for u in range(0, Qmax):
    if not (iD(u) or iD(u + 1)): continue
    q = 3 * u + 2; p = u + 1
    if q + 2 > N: break
    rho_ = Fr(D1[u], D1[p]); nu_ = Fr(G1[u], D1[p]); a = sig1(p) - sig1(u)
    tau = 2 * sig(p) + sig1(u); taup = 2 * sig(p) + sig1(p)
    chk(nu_ ** 2 == rho_ * a and a != 0 and (a > 0) == (rho_ > 0), '532 nu', u)
    chk(abs(D1[q]) == D[p] ** 2 * abs(D1[u]) * (1 + tau), '532 D1q', u)
    chk(abs(D1[q + 1]) == D[p] ** 2 * abs(D1[p]) * (1 + taup), '532 D1q1', u)
    chk(sig1(q) == tau / (1 + tau), '532 sig1q', u)
    chk(abs(G1[q]) == D[p] ** 2 * abs(G1[u]), '532 G1q', u)
    l1, ll = inv_last(fW1, 3 * p)
    chk(ll == rho_ * (1 + tau) / (1 + taup) and l1 == nu_ / (1 + taup), '532 W1 inv entries', u)
    dl = Fr(D1[q + 1], D1[q]); gh = Fr(G1[q], D1[q])
    chk(dl == (1 + taup) / (rho_ * (1 + tau)), '532 delta', u)
    chk(gh ** 2 == rho_ * a / (rho_ ** 2 * (1 + tau) ** 2), '532 g2', u)
    chk(thh(q) - thh(q + 1) == -a / 2, '532 beta', u)
    chk(Fr(TT[q], TT[q + 1]) == -rho_ / 2, '532 Tratio', u)
    hl, _ = inv_last(fH2, q + 1)
    chk(hl == Fr(gg[q], hh[q + 1]) and hl == nu_ / (c * thh(q + 1)), '532 H2 inv entry', u)
    om = gh * gg[q] * TT[q]
    chk(om < 0, '532 omega sign', u)
    chk(gh * gg[q] / TT[q + 1] == a / (2 * (1 + tau)), '532 g gamma', u)
    chk(sig2(q) == 1, '532 sig2', u)
    for x in (0, 1):
        chk(Phat(q, x) / Phihat(q) == th(p) + x - Fr(3, 2) * sig(p), '532 main', u)
    chk(Fr(Phihat(q)) / (D1[q] * TT[q + 1]) == (sig1(u) - sig1(p)) / (1 + 2 * sig(p) + sig1(u)), '532 Phi', u)
    print('532 ok u=%d' % u)

# ---------- 7. Proposition q530 ----------
for u in range(1, Qmax):
    if not iD(u): continue
    if 3 * u + 3 > N: break
    g = Fr(G[u], D[u]); dl0 = Fr(D[u + 1], D[u]); Dl = sig(u + 1) - sig(u)
    r = Fr(D[u] * T[u + 1], c * D[u + 1] * T[u]); om0 = g * gam[u] * T[u]
    K = 1 + 2 * sig(u) + sig1(u); Kp = 1 + 2 * sig(u + 1) + sig1(u)
    Bu = (th(u) - th(u + 1)) - Dl / c - (2 * om0 / c) / (dl0 * T[u] ** 2)
    chk((Bu > 0) == (r + 1 > 0) and Bu != 0, '530 Bu sign', u)
    chk(thh(3 * u + 1) == 1 + Fr(1, 2) * (sig1(u) - sig(u)) + th(u + 1) + Bu / (r + 1), '530 th31', u)
    chk(thh(3 * u + 2) == th(u + 1) + 1 + Fr(1, 2) * (sig1(u) - sig(u)) - Dl / 2, '530 th32', u)
    # (i)
    q = 3 * u
    dl = Fr(D1[q + 1], D1[q]); gh = Fr(G1[q], D1[q])
    rh = Fr(TT[q + 1]) / (c * dl * TT[q]); be = thh(q) - thh(q + 1); om = gh * gg[q] * TT[q]
    chk(dl == g ** 2 / K and dl > 0, '530i delta', u)
    chk(rh == (r + 1) * K / Dl and rh < -1, '530i r', u)
    chk(be < 0 and om > 0, '530i beta/omega', u)
    chk(abs(D1[q]) == D[u] ** 2 * abs(D1[u]) * K and abs(D1[q + 1]) == abs(D1[u]) * G[u] ** 2, '530i D1', u)
    l1, ll = inv_last(fW1, 3 * u + 1)
    chk(ll == D[u] ** 2 * K / G[u] ** 2 and l1 == Fr(D[u], G[u]), '530i W1 inv', u)
    ratio = abs(Fr(TT[3 * u + 1], TT[3 * u]))
    print('  (i) u=%d |T31/T3|=%s  2|delta||r+1|=%s  paper c|D_{u+1}||r+1|=%s' % (u, ratio, 2 * abs(dl0) * abs(r + 1), 2 * abs(D[u + 1]) * abs(r + 1)))
    chk(ratio == 2 * abs(dl0) * abs(r + 1), '530i Tratio', u)
    xu = 2 + Fr(1, 2) * sig1(u)
    hl, _ = inv_last(fH2, 3 * u + 1)
    chk(hl == (gam[u] + g * T[u]) * D[u] / P1(u, xu), '530i H2 inv', u)
    # (ii)
    q = 3 * u + 1
    dl = Fr(D1[q + 1], D1[q]); gh = Fr(G1[q], D1[q])
    rh = Fr(TT[q + 1]) / (c * dl * TT[q]); be = thh(q) - thh(q + 1); om = gh * gg[q] * TT[q]
    chk(dl == -Fr(D[u + 1] ** 2) * Kp / G[u] ** 2, '530ii delta', u)
    chk(rh == -Dl * r / ((r + 1) * Kp) and -1 < rh < 0, '530ii r', u)
    chk(be > 0 and om > 0, '530ii beta/omega', u)
    v = Fr(G[u], D[u + 1])
    l1, ll = inv_last(fW1, 3 * u + 2)
    chk(ll == -v ** 2 / Kp and l1 == v / Kp, '530ii W1 inv', u)
    ratio = abs(Fr(TT[3 * u + 2], TT[3 * u + 1]))
    print('  (ii) u=%d |T32/T31|=%s  2|delta r|/|r+1|=%s  paper |delta r|/|r+1|=%s' % (u, ratio, 2 * abs(dl0 * r) / abs(r + 1), abs(dl0 * r) / abs(r + 1)))
    chk(ratio == 2 * abs(dl0 * r / (r + 1)), '530ii Tratio', u)
    hl, _ = inv_last(fH2, 3 * u + 2)
    lamp = xu - 1 - Fr(1, 2) * sig(u + 1)
    chk(hl == (gam[u] - v * T[u + 1] / c) / (T[u + 1] * (th(u + 1) + lamp)), '530ii H2 inv', u)
    chk(th(u + 1) + lamp == thh(3 * u + 2), '530ii detS', u)
    for qq in (3 * u, 3 * u + 1):
        tq = 2 + Fr(1, 2) * sig2(qq)
        lh = tq - 1 - Fr(1, 2) * sig1(qq)
        chk(Phat(qq, tq) / Phihat(qq) > lh + thh(qq + 1) and lh >= Fr(1, 2), '530 conseq', qq)
    print('530 ok u=%d' % u)

print('TOTAL FAILS', len(fails))
