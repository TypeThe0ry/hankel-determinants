"""Independent referee checks for sec6 (Shifts smaller than the base).

Builds M_A(x) and L directly from their definitions (block formulas), and
  (a) checks det H^(k)_n = detL*detM_A(k) - (1^T adj L 1)*coef_x det M_A for ALL n<NMAX
  (b) Lemma chain (i)-(iii) at every order where its hypothesis holds (exact sign
      of 1^T L^{-1} 1, +- for determinants / adjugate sums), and records det L,
      1^T adj(L) 1 at the other orders (remark: corank>=2)
  (c) Lemma cycle (P0),(P1),(P2) as polynomial identities in x, with one common
      sign for both coefficients, including (P2) when D_{q-1}=0
  (d) Lemma Kmu (A),(B) EXACTLY (with sign) for all mu in 1..c, including D_q=0
"""
import sys, time
from flint import fmpz_mat, fmpq_mat, fmpq, fmpz

def run(b, NMAX, QK):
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
    def det(A): return A.det() if A.nrows() else fmpz(1)
    def adjsum(A):
        n = A.nrows()
        if n == 0: return fmpz(0)
        B = fmpz_mat(n + 1, n + 1, [(A[i, j] if i < n and j < n else (0 if i == n and j == n else 1)) for i in range(n + 1) for j in range(n + 1)])
        return -B.det()
    def M(r, cc, f): return fmpz_mat(r, cc, [f(i, j) for i in range(r) for j in range(cc)])
    C = {}
    def memo(key, f):
        if key not in C: C[key] = f()
        return C[key]
    D = lambda n: memo(('D', n), lambda: det(M(n, n, lambda i, j: w(i + j + 1))))
    S = lambda n: memo(('S', n), lambda: adjsum(M(n, n, lambda i, j: w(i + j + 1))))
    D1 = lambda n: memo(('D1', n), lambda: det(M(n, n, lambda i, j: w(i + j + 2))))
    S1 = lambda n: memo(('S1', n), lambda: adjsum(M(n, n, lambda i, j: w(i + j + 2))))
    h = lambda n: memo(('h', n), lambda: det(M(n, n, lambda i, j: s(i + j + 1))))
    T = lambda n: memo(('T', n), lambda: adjsum(M(n, n, lambda i, j: s(i + j + 1))))
    G = lambda n: memo(('G', n), lambda: det(M(n + 1, n + 1, lambda i, j: w(i + j + 1) if j < n else 1)))
    G1 = lambda n: memo(('G1', n), lambda: det(M(n + 1, n + 1, lambda i, j: w(i + j + 2) if j < n else 1)))
    gam = lambda n: memo(('g', n), lambda: det(M(n + 1, n + 1, lambda i, j: s(i + j + 1) if j < n else 1)))
    Hk = lambda n, k: memo(('H', n, k), lambda: det(M(n, n, lambda i, j: s(i + j + k))))
    def pm(x, y): return x == y or x == -y
    cnt = {}
    def ok(name, cond, info=''):
        if not cond:
            print('FAIL', b, name, info); sys.stdout.flush()
        cnt[name] = cnt.get(name, 0) + (1 if cond else 0)
        cnt[name + ' FAIL'] = cnt.get(name + ' FAIL', 0) + (0 if cond else 1)

    def Pmu(mu, q, t):
        return (D(q) * h(q + 1) + c * D(q + 1) * h(q) + ((t + 2 * mu - b) * D(q) - fmpq(mu * mu, c) * S(q)) * T(q + 1)
                + c * ((t + 2 * mu - b) * D(q + 1) - fmpq(mu * mu, c) * S(q + 1)) * T(q) - 2 * mu * G(q) * gam(q))

    # (d) Kmu exact
    for q in range(0, QK):
        for mu in range(1, b):
            for t in (0, 1, 3):
                n0, n1 = q + 1, q
                idx = [(0, a) for a in range(n0)] + [(1, a) for a in range(n1)]
                def e(I, J):
                    (r, a), (u, a2) = I, J; y = a + a2
                    if r == 0 and u == 0: return s(y) + t
                    if r == 1 and u == 1: return c * w(y + 1)
                    return mu - c * w(y + 1)
                K = fmpz_mat(len(idx), len(idx), [e(I, J) for I in idx for J in idx])
                ok('Kmu(A) exact', fmpq(K.det()) == fmpq(c) ** q * Pmu(mu, q, t), (q, mu, t, D(q)))
                if q >= 1:
                    p = q
                    idx = [(0, a) for a in range(p)] + [(1, a) for a in range(p)]
                    K = fmpz_mat(2 * p, 2 * p, [e(I, J) for I in idx for J in idx])
                    rhs = fmpq(c) ** p * (D(p) * h(p) + ((t + 2 * mu - b) * D(p) - fmpq(mu * mu, c) * S(p)) * T(p))
                    ok('Kmu(B) exact', fmpq(K.det()) == rhs, (p, mu, t))

    for k in range(3, b):
        m = b - k
        for n in range(1, NMAX):
            q, rho = divmod(n, b)
            sz = [q + (1 if r < rho else 0) for r in range(b)]
            Aidx = [(r, a) for r in range(m + 1) for a in range(sz[r])]
            Bidx = [(r, a) for r in range(m + 1, b) for a in range(sz[r])]
            def eA(I, J, x):
                (r, a), (u, a2) = I, J; y = a + a2
                if r == 0 and u == 0: return s(y) + x
                if r == 0: return 1 - c * (u == m) * w(y + 1)
                if u == 0: return 1 - c * (r == m) * w(y + 1)
                return c * ((r + u == m + 1) - (r + u == m)) * w(y + 1)
            def eB(I, J):
                (r, a), (u, a2) = I, J; y = a + a2
                return c * ((r + u == b + m + 1) - (r + u == b + m)) * w(y + 2)
            MA = lambda x: fmpz_mat(len(Aidx), len(Aidx), [eA(I, J, x) for I in Aidx for J in Aidx])
            L = fmpz_mat(len(Bidx), len(Bidx), [eB(I, J) for I in Bidx for J in Bidx])
            d0 = det(MA(0)); d1 = det(MA(1)); coef = d1 - d0
            dL = det(L); aL = adjsum(L)
            # (a)
            ok('smallred', Hk(n, k) == dL * (d0 + k * coef) - aL * coef, (k, n))
            # also: Lemma smallred's claim with ehat adj ehat
            # (b) chain
            Bs = sz[m + 1:]
            if len(set(Bs)) == 1:
                p = Bs[0]
                ok('chain(i) det', pm(dL, fmpz(c) ** ((k - 1) * p) * D1(p) ** (k - 1)), (k, n))
                if D1(p) != 0:
                    val = fmpq(aL, dL)
                    s1 = fmpq(S1(p), D1(p)) if p else fmpq(0)
                    ok('chain(i) 1L^-11 exact', val == -fmpq(k * (k - 1), 2 * c) * s1, (k, n))
            elif Bs[:-1] == [Bs[0]] * (len(Bs) - 1) and Bs[-1] == Bs[0] - 1:
                qq = Bs[0]
                ok('chain(ii) det0', dL == 0, (k, n))
                ok('chain(ii) adj', pm(aL, fmpz(c) ** ((k - 1) * qq - 2) * D1(qq) ** (k - 3) * G1(qq - 1) ** 2), (k, n))
            elif Bs[1:] == [Bs[0] - 1] * (len(Bs) - 1):
                qq = Bs[0]
                ok('chain(iii) det0', dL == 0, (k, n))
                ok('chain(iii) adj', pm(aL, fmpz(c) ** ((k - 1) * (qq - 1)) * D1(qq - 1) ** (k - 3) * G1(qq - 1) ** 2), (k, n))
            else:
                ok('chain other: detL=adjL=0', dL == 0 and aL == 0, (k, n, Bs))
            # (c) cycle
            As = sz[:m + 1]
            sg = lambda p: fmpq(S(p), D(p)) if p else fmpq(0)
            if len(set(As)) == 1 and D(As[0]) != 0 and As[0] >= 1:
                p = As[0]
                lam0 = 2 * m - b - fmpq(m * (m + 1), 2 * c) * sg(p)
                F0 = fmpq(c) ** (m * p) * D(p) ** m * (h(p) + lam0 * T(p))
                F1 = fmpq(c) ** (m * p) * D(p) ** m * T(p)
                ok('cycle(P0)', (fmpq(d0) == F0 and fmpq(coef) == F1) or (fmpq(d0) == -F0 and fmpq(coef) == -F1), (k, n))
            elif As[0] == As[1] + 1 and len(set(As[1:])) == 1 and D(As[1]) != 0:
                qq = As[1]
                vs = fmpq(m * (m - 1), 2 * c) * sg(qq)
                fac = fmpq(c) ** (m * qq) * D(qq) ** (m - 1)
                F0 = fac * Pmu(m, qq, vs); F1 = fac * (Pmu(m, qq, vs + 1) - Pmu(m, qq, vs))
                ok('cycle(P1)', (fmpq(d0) == F0 and fmpq(coef) == F1) or (fmpq(d0) == -F0 and fmpq(coef) == -F1), (k, n))
            elif len(set(As[:-1])) == 1 and As[-1] == As[0] - 1 and D(As[0]) != 0:
                qq = As[0]
                vs = fmpq(m * (m - 1), 2 * c) * sg(qq)
                fac = fmpq(c) ** (m * qq - 1) * D(qq) ** (m - 1)
                F0 = fac * Pmu(m, qq - 1, vs); F1 = fac * (Pmu(m, qq - 1, vs + 1) - Pmu(m, qq - 1, vs))
                good = (fmpq(d0) == F0 and fmpq(coef) == F1) or (fmpq(d0) == -F0 and fmpq(coef) == -F1)
                ok('cycle(P2)' + (' [D_{q-1}=0]' if D(qq - 1) == 0 else ''), good, (k, n))
    return cnt

if __name__ == '__main__':
    t0 = time.time()
    for b, N, QK in [(4, 200, 30), (5, 200, 30), (6, 160, 25), (7, 160, 25), (8, 130, 20), (9, 120, 16), (10, 120, 14), (13, 110, 10)]:
        cnt = run(b, N, QK)
        print('b=%d n<%d: ' % (b, N) + ', '.join('%s %d' % kv for kv in sorted(cnt.items()) if kv[1] or 'FAIL' not in kv[0]), '(%.0fs)' % (time.time() - t0))
        sys.stdout.flush()
