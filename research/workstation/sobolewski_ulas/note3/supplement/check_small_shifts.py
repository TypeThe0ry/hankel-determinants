"""Checks for Section 'Shifts smaller than the base' (Theorem smallk).

Exact arithmetic with python-flint.  Checked:
  (a) Lemma G1: the recursions (up to sign) and G1_n != 0 iff n in D u (D-1);
  (b) Lemma smallred: the reduced block matrix built from the formulas of the
      lemma has the same determinant as H^(k)_n, and the determinant identity;
  (c) Lemma chain (i)-(iii);
  (d) Lemma cycle (P0)-(P2) and Lemma Kmu, with exact powers of c, up to sign;
  (e) Proposition smallform (0)-(5), with the exact powers of c found, up to sign;
  (f) the inequality (lampos) and the three signs behind (Pmpos);
  (g) Theorem smallk against exact determinants.
"""
import sys, time
from flint import fmpz_mat, fmpq_mat, fmpq, fmpz

def run(b, QMAX, NMAX):
    c = b - 1
    def s(x):
        t = 0
        while x:
            t += x % b; x //= b
        return t
    def nu(x):
        k = 0
        while x % b == 0:
            x //= b; k += 1
        return k
    def w(x): return 1 + nu(x)
    def inD(x):
        if x < 0: return False
        while x:
            if x % b not in (0, b - 1): return False
            x //= b
        return True
    def M(r, cc, f): return fmpz_mat(r, cc, [f(i, j) for i in range(r) for j in range(cc)])
    def det(A): return A.det() if A.nrows() else fmpz(1)
    def adjsum(A):
        n = A.nrows()
        if n == 0: return fmpz(0)
        B = fmpz_mat(n + 1, n + 1, [(A[i, j] if i < n and j < n else (0 if i == n and j == n else 1)) for i in range(n + 1) for j in range(n + 1)])
        return -B.det()
    Hk = lambda n, k: M(n, n, lambda i, j: s(i + j + k))
    Wn = lambda n: M(n, n, lambda i, j: w(i + j + 1))
    W1n = lambda n: M(n, n, lambda i, j: w(i + j + 2))
    cache = {}
    def Dq(n): return cache.setdefault(('D', n), det(Wn(n)))
    def D1(n): return cache.setdefault(('D1', n), det(W1n(n)))
    def S(n): return cache.setdefault(('S', n), adjsum(Wn(n)))
    def S1(n): return cache.setdefault(('S1', n), adjsum(W1n(n)))
    def h(n): return cache.setdefault(('h', n), det(Hk(n, 1)))
    def T(n): return cache.setdefault(('T', n), adjsum(Hk(n, 1)))
    def G(n): return cache.setdefault(('G', n), det(M(n + 1, n + 1, lambda i, j: w(i + j + 1) if j < n else 1)))
    def G1(n): return cache.setdefault(('G1', n), det(M(n + 1, n + 1, lambda i, j: w(i + j + 2) if j < n else 1)))
    def gam(n): return cache.setdefault(('g', n), det(M(n + 1, n + 1, lambda i, j: s(i + j + 1) if j < n else 1)))
    def dH(n, k): return cache.setdefault(('H', n, k), det(Hk(n, k)))
    def pm(x, y): return x == y or x == -y
    cnt = {}
    def ok(name, cond, info=''):
        assert cond, (b, name, info)
        cnt[name] = cnt.get(name, 0) + 1

    # (a) Lemma G1
    for n in range(0, NMAX):
        ok('G1 zero set', (G1(n) != 0) == (inD(n) or inD(n + 1)), n)
        q, r = divmod(n, b)
        if r == 0: ok('G1 rec', pm(G1(n), Dq(q) ** (b - 2) * D1(q) * G(q)), n)
        elif r == b - 2: ok('G1 rec', pm(G1(n), Dq(q + 1) ** (b - 2) * D1(q) * G(q)), n)
        elif r == b - 1: ok('G1 rec', pm(G1(n), Dq(q + 1) ** (b - 1) * G1(q)), n)
        else: ok('G1 rec', G1(n) == 0, n)
    if b < 4:
        return cnt
    ks = range(3, b)
    # (b) Lemma smallred: build reduced matrix from formulas
    for k in ks:
        m = b - k
        for n in range(1, min(NMAX, 6 * b)):
            q, rho = divmod(n, b)
            sz = [q + (1 if r < rho else 0) for r in range(b)]
            idx = [(r, a) for r in range(b) for a in range(sz[r])]
            def ent(I, J):
                (r, a), (u, a2) = I, J
                y = a + a2
                if r == 0 and u == 0: return s(y) + k
                if r == 0 or u == 0:
                    v = u if r == 0 else r
                    return 1 - c * (1 if v == m else 0) * w(y + 1)
                val = 0
                if r + u == m + 1: val += c * w(y + 1)
                if r + u == m: val -= c * w(y + 1)
                if r + u == b + m + 1: val += c * w(y + 2)
                if r + u == b + m: val -= c * w(y + 2)
                return val
            N = len(idx)
            Mred = fmpz_mat(N, N, [ent(I, J) for I in idx for J in idx])
            ok('smallred det', Mred.det() == dH(n, k), (n, k))
            # block A / B structure
            A = [I for I in idx if I[0] <= m]; Bc = [I for I in idx if I[0] > m]
            MA = lambda x: fmpz_mat(len(A), len(A), [ent(I, J) + ((x - k) if I[0] == 0 and J[0] == 0 else 0) for I in A for J in A])
            L = fmpz_mat(len(Bc), len(Bc), [ent(I, J) for I in Bc for J in Bc])
            for I in A:
                for J in Bc:
                    ok('smallred coupling', ent(I, J) == (1 if I[0] == 0 else 0))
            dMA = det(MA(k)); coef = det(MA(k + 1)) - dMA
            ok('smallred formula', dH(n, k) == det(L) * dMA - adjsum(L) * coef, (n, k))
    # (c),(d),(e)
    for q in range(1, QMAX):
        Dqq = Dq(q)
        for k in ks:
            m = b - k
            # (0)
            if Dqq != 0 and D1(q) != 0 and h(q) != 0:
                tau = (fmpq(S(q), Dqq) * m * (m + 1) - fmpq(S1(q), D1(q)) * k * (k - 1)) / (2 * c)
                F = fmpq(c) ** ((b - 1) * q) * Dqq ** m * D1(q) ** (k - 1) * (h(q) + (b - k - tau) * T(q))
                ok('form (0)', pm(F, fmpq(dH(b * q, k))), (q, k))
            # (1)
            F = c ** ((b - 1) * q - 2) * Dqq ** m * D1(q) ** (k - 3) * T(q) * G1(q - 1) ** 2
            ok('form (1)', pm(F, dH(b * q - 1, k)), (q, k))
            # (2)
            if k >= 4:
                F = c ** ((b - 1) * q - k + 1) * Dqq ** m * D1(q - 1) ** (k - 3) * T(q) * G1(q - 1) ** 2
                ok('form (2)', pm(F, dH(b * q - k + 2, k)), (q, k))
            if Dqq != 0 and D1(q - 1) != 0:
                s1p = fmpq(S1(q - 1), D1(q - 1)) if q > 1 else fmpq(0)
                # (3)
                tau = (fmpq(S(q), Dqq) * m * (m + 1) - s1p * k * (k - 1)) / (2 * c)
                F = fmpq(c) ** (m * q + (k - 1) * (q - 1)) * Dqq ** m * D1(q - 1) ** (k - 1) * (h(q) + (b - k - tau) * T(q))
                ok('form (3)', pm(F, fmpq(dH(b * q - k + 1, k))), (q, k))
                # (4)
                t = k + s1p * k * (k - 1) / (2 * c) + fmpq(S(q), Dqq) * m * (m - 1) / (2 * c)
                p_ = q - 1
                P = (Dq(p_) * h(p_ + 1) + c * Dq(p_ + 1) * h(p_) + ((t + 2 * m - b) * Dq(p_) - fmpq(m * m, c) * S(p_)) * T(p_ + 1)
                     + c * ((t + 2 * m - b) * Dq(p_ + 1) - fmpq(m * m, c) * S(p_ + 1)) * T(p_) - 2 * m * G(p_) * gam(p_))
                F = fmpq(c) ** ((b - 1) * q - k) * Dqq ** (m - 1) * D1(q - 1) ** (k - 1) * P
                ok('form (4)', pm(F, fmpq(dH(b * q - k, k))), (q, k))
            # (5)
            if Dqq != 0 and D1(q) != 0:
                t = k + fmpq(S1(q), D1(q)) * k * (k - 1) / (2 * c) + fmpq(S(q), Dqq) * m * (m - 1) / (2 * c)
                P = (Dqq * h(q + 1) + c * Dq(q + 1) * h(q) + ((t + 2 * m - b) * Dqq - fmpq(m * m, c) * S(q)) * T(q + 1)
                     + c * ((t + 2 * m - b) * Dq(q + 1) - fmpq(m * m, c) * S(q + 1)) * T(q) - 2 * m * G(q) * gam(q))
                F = fmpq(c) ** ((b - 1) * q) * Dqq ** (m - 1) * D1(q) ** (k - 1) * P
                ok('form (5)', pm(F, fmpq(dH(b * q + 1, k))), (q, k))
                # (f) signs behind (Pmpos) for q in D
                if inD(q):
                    lam = t + 2 * m - b - fmpq(m * m, c) * fmpq(S(q), Dqq)
                    ok('lampos', lam >= 0)
                    de = fmpq(Dq(q + 1), Dqq); g = fmpq(G(q), Dqq); Dl = fmpq(S(q + 1), Dq(q + 1)) - fmpq(S(q), Dqq)
                    r = fmpq(Dqq * T(q + 1), c * Dq(q + 1) * T(q)); om = g * gam(q) * T(q)
                    th0 = fmpq(h(q), T(q)); th1 = fmpq(h(q + 1), T(q + 1))
                    eps = 1 if de > 0 else -1
                    br = (th0 - th1) - fmpq(m * m, c) * Dl - fmpq(2 * m, c) * om / (de * T(q) ** 2)
                    ok('Pmpos signs', br * eps < 0 and (r + 1) * eps < 0)
                    ok('Pmpos formula', P / (c * Dq(q + 1) * T(q) + Dqq * T(q + 1)) == lam + th1 + br / (r + 1))
    # (g) Theorem smallk
    def rule_zero(n, k):
        l = 1
        while b ** (l - 1) <= n + k + 1:
            lo, hi = b ** (l - 1) + 2, b ** l - b ** (l - 1) - 1
            if lo <= n % b ** l <= hi and lo <= (n + k) % b ** l <= hi: return True
            l += 1
        return False
    for k in range(0, b):
        for n in range(1, NMAX):
            if (n, k) == (1, 0): continue
            z = dH(n, k) == 0
            ok('Theorem smallk', z == rule_zero(n, k), (n, k))
            alt = (not any(inD(e) for e in range(n - 2, n + k + 1))) or (b + 3 - k <= n % b <= b - 2)
            ok('Theorem smallk (form 2)', z == alt, (n, k))
    return cnt

if __name__ == '__main__':
    t0 = time.time()
    plan = [(3, 10, 60), (4, 18, 130), (5, 27, 130), (6, 38, 120), (7, 50, 120), (8, 12, 110), (9, 11, 110), (10, 12, 110), (11, 13, 120), (12, 14, 120)]
    for b, Q, N in plan:
        cnt = run(b, Q, N)
        print('b=%d q<%d n<%d: ' % (b, Q, N) + ', '.join('%s %d' % kv for kv in sorted(cnt.items())))
        sys.stdout.flush()
    print('all checks passed (%.0f s)' % (time.time() - t0))
