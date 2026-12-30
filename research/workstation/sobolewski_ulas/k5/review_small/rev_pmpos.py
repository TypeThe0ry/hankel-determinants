"""(Pmpos) at larger q in D: the identity for P^m_q(t)/Phi_q, the signs of the
bracket and of r_q+1, and P^m_q(t)/Phi_q > lambda + theta_{q+1} for the t of
Prop smallform (5) (j=-1) and (4) (j=k, applied at q-1 = this q)."""
import sys, time
from flint import fmpz_mat, fmpq, fmpz

def run(b, QMAX):
    c = b - 1
    def s(x):
        t = 0
        while x: t += x % b; x //= b
        return t
    def nu(x):
        k = 0
        while x % b == 0: x //= b; k += 1
        return k
    w = lambda x: 1 + nu(x)
    def inD(x):
        if x < 0: return False
        while x:
            if x % b not in (0, b - 1): return False
            x //= b
        return True
    M = lambda r, cc, f: fmpz_mat(r, cc, [f(i, j) for i in range(r) for j in range(cc)])
    det = lambda A: A.det() if A.nrows() else fmpz(1)
    def adjsum(A):
        n = A.nrows()
        if n == 0: return fmpz(0)
        return -fmpz_mat(n + 1, n + 1, [(A[i, j] if i < n and j < n else (0 if i == n and j == n else 1)) for i in range(n + 1) for j in range(n + 1)]).det()
    C = {}
    def mm(key, f):
        if key not in C: C[key] = f()
        return C[key]
    D = lambda n: mm(('D', n), lambda: det(M(n, n, lambda i, j: w(i + j + 1))))
    S = lambda n: mm(('S', n), lambda: adjsum(M(n, n, lambda i, j: w(i + j + 1))))
    D1 = lambda n: mm(('D1', n), lambda: det(M(n, n, lambda i, j: w(i + j + 2))))
    S1 = lambda n: mm(('S1', n), lambda: adjsum(M(n, n, lambda i, j: w(i + j + 2))))
    h = lambda n: mm(('h', n), lambda: det(M(n, n, lambda i, j: s(i + j + 1))))
    T = lambda n: mm(('T', n), lambda: adjsum(M(n, n, lambda i, j: s(i + j + 1))))
    G = lambda n: mm(('G', n), lambda: det(M(n + 1, n + 1, lambda i, j: w(i + j + 1) if j < n else 1)))
    gam = lambda n: mm(('g', n), lambda: det(M(n + 1, n + 1, lambda i, j: s(i + j + 1) if j < n else 1)))
    nok = 0
    for q in range(1, QMAX):
        if not inD(q): continue
        sq = fmpq(S(q), D(q)); sq1 = fmpq(S(q + 1), D(q + 1))
        de = fmpq(D(q + 1), D(q)); g = fmpq(G(q), D(q)); Dl = sq1 - sq
        r = fmpq(D(q) * T(q + 1), c * D(q + 1) * T(q)); om = g * gam(q) * T(q)
        th0 = fmpq(h(q), T(q)); th1 = fmpq(h(q + 1), T(q + 1))
        eps = 1 if de > 0 else -1
        Phi = D(q) * T(q + 1) + c * D(q + 1) * T(q)
        for k in range(3, b):
            m = b - k
            br = (th0 - th1) - fmpq(m * m, c) * Dl - fmpq(2 * m, c) * om / (de * T(q) ** 2)
            assert (th0 - th1) * eps <= 0 and Dl * eps > 0 and om * eps / de >= 0 and (r + 1) * eps < 0, (b, q, k)
            s1q = fmpq(S1(q), D1(q)); s1qm = fmpq(S1(q - 1), D1(q - 1)) if q > 1 else fmpq(0)
            ts = [k + fmpq(k * (k - 1), 2 * c) * s1q + fmpq(m * (m - 1), 2 * c) * sq,            # j=-1 at q
                  k + fmpq(k * (k - 1), 2 * c) * s1q + fmpq(m * (m - 1), 2 * c) * sq1]           # j=k at q+1
            for t in ts:
                lam = t + 2 * m - b - fmpq(m * m, c) * sq
                P = (D(q) * h(q + 1) + c * D(q + 1) * h(q) + ((t + 2 * m - b) * D(q) - fmpq(m * m, c) * S(q)) * T(q + 1)
                     + c * ((t + 2 * m - b) * D(q + 1) - fmpq(m * m, c) * S(q + 1)) * T(q) - 2 * m * G(q) * gam(q))
                assert P / Phi == lam + th1 + br / (r + 1), (b, q, k)
                assert lam >= 0 and P / Phi > lam + th1 > 0, (b, q, k)
                nok += 1
    return nok

if __name__ == '__main__':
    t0 = time.time()
    for b, Q in [(4, 70), (5, 130), (6, 40), (7, 55), (8, 70)]:
        print('b=%d q<%d: %d (q,k,t) cases ok (%.0fs)' % (b, Q, run(b, Q), time.time() - t0)); sys.stdout.flush()
