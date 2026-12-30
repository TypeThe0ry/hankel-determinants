#!/usr/bin/env python3
"""Section 9 (shift by five, bases b >= 5): exact checks of the statements and of the formulas of the proof.

For b = 5..9 and all orders up to a bound:
 (T)  Theorem 9.1: det H^(5)_n = 0 iff no element of D lies in [n-2, n+5], or b | n+2 and one of n..n+3 lies in D;
      corank = distance to the nearest nonsingular order (n <= NT); the sign statement;
      Conjecture 4.1 for k = 5 (comparison with the sets G_l);
 (J)  det H^(5)_{N-2} = mbar_N * det H^(1)_N  (Jacobi);
 (A)  Lemma 9.3: N = bq, q in D u (D+1): G e0 = x' + kappa G 1, G e1 = x + kappa G 1, Q_N = phi w w^T, mbar_N = 0;
 (B)  Lemma 9.4: at N +- 1 the decomposition (23) with the stated t, the signs of h_{N+1}/h_N, h_N/h_{N-1},
      and mbar = eps * phi_N * kappa^2 * t^2 < 0;
 (C)  Lemma 9.5: phi_N = 0, psi_N = -a_q, psi'_N = a_q; formula (26) for mbar_N; lambda via (25)
      (equivalently L >= c); inequality (27); mbar_N > 0; the value at N = b-2;
 (D)  Proposition 9.6 (signs of mbar_N at all N in E, N >= 3);
 (E)  Lemma 9.7 (b), (c), (d) and Proposition 9.8 at the orders used.
Exact rational arithmetic (python-flint).  Usage: python3 check_shift5.py
"""
import sys
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpz_mat
F = lambda x: Fr(int(x.p), int(x.q))

def run(b, NM, NT):
    c = b - 1
    def s(m):
        t = 0
        while m > 0: t += m % b; m //= b
        return t
    def inD(n):
        if n < 0: return False
        while n:
            if n % b not in (0, c): return False
            n //= b
        return True
    def w(m):
        k = 1
        while m % b == 0: m //= b; k += 1
        return k
    S = [s(m) for m in range(2 * NM + 30)]
    def zmat(k, n): return fmpz_mat(n, n, [S[i + j + k] for i in range(n) for j in range(n)])
    def idet(k, n): return int(zmat(k, n).det()) if n else 1
    def rank(k, n): return zmat(k, n).rank() if n else 0
    Hq = lambda k, n: fmpq_mat(n, n, [S[i + j + k] for i in range(n) for j in range(n)])
    Wm = lambda q: fmpq_mat(q, q, [w(i + j + 1) for i in range(q) for j in range(q)])
    W1 = lambda q: fmpq_mat(q, q, [w(i + j + 2) for i in range(q) for j in range(q)])
    col = lambda v: fmpq_mat(len(v), 1, v)
    def alpha(q): return F(Wm(q).solve(col([1] * q))[0, 0])
    def zeta(q):
        x = Wm(q).solve(col([1] + [0] * (q - 1))); return [-F(x[i, 0]) / c for i in range(q)]
    def kern(q):
        if q == 0: return [Fr(1)]
        M = fmpq_mat(q + 1, q + 1, [w(i + j + 1) if j < q else 1 for i in range(q + 1) for j in range(q + 1)])
        x = M.transpose().solve(col([0] * q + [1])); return [F(x[i, 0]) for i in range(q + 1)]
    cache = {}
    def Q(k, n):
        if (k, n) not in cache:
            I = Hq(k, n).inv()
            g = lambda i, j: F(I[i, j])
            r = [sum(g(i, j) for j in range(n)) for i in range(n)]
            cache[(k, n)] = (I, sum(r), r[0], r[1] if n > 1 else None, g(0, 0),
                             g(0, 1) if n > 1 else None, g(1, 1) if n > 1 else None)
        return cache[(k, n)]
    def mbar(N):
        _, _, _, _, x, y, z = Q(1, N); return x * z - y * y
    def theta(n):
        _, f, _, _, _, _, _ = Q(1, n); return 1 / f
    E = lambda n: n >= 0 and any(inD(e) for e in range(n - 2, n + 2))
    cnt = dict(T=0, J=0, A=0, B=0, C=0, D=0, E=0)
    # (T) theorem, corank, sign, conjecture
    def G(m, l):
        r = m % b ** l; return b ** (l - 1) + 2 <= r <= b ** l - b ** (l - 1) - 1
    zero = {}
    for n in range(1, NT + 1):
        d = idet(5, n); zero[n] = (d == 0)
        pred = (not any(inD(e) for e in range(n - 2, n + 6))) or ((n + 2) % b == 0 and any(inD(e) for e in range(n, n + 4)))
        assert zero[n] == pred, ('T', b, n)
        conj = any(G(n, l) and G(n + 5, l) for l in range(1, 6))
        assert zero[n] == conj, ('conj', b, n)
        if any(inD(e) for e in range(n, n + 4)) and (n + 2) % b:
            same = (d > 0) == (idet(1, n + 2) > 0)
            assert same == (n % b in (0, b - 4)), ('sign', b, n)
        cnt['T'] += 1
    nzall = [0] + [m for m in zero if not zero[m]]
    for n in range(1, NT + 1):
        if not any(m >= n for m in nzall): continue
        dist = min(abs(n - m) for m in nzall)
        assert n - rank(5, n) == dist, ('corank', b, n)
    # (J), (D)
    for N in range(3, NM + 1):
        if not E(N): continue
        m = mbar(N)
        assert idet(5, N - 2) == m * idet(1, N), ('J', b, N)
        r = N % b
        assert (m == 0) if r == 0 else ((m < 0) if r in (1, c) else (m > 0)) if r in (1, c, 2, b - 2) else True, ('D', b, N)
        cnt['J'] += 1; cnt['D'] += 1
    # (A), (B)
    for q in range(1, NM // b + 1):
        if not (inD(q) or inD(q - 1)): continue
        N = b * q
        if N + 1 > NM: break
        I, phi, psi, psip, chi, iota, chip = Q(1, N)
        kap = alpha(q) / c; z = zeta(q)
        xp = [Fr(0)] * N; x = [Fr(0)] * N
        for j in range(q):
            xp[b * j + b - 2] = -z[j]; xp[b * j + b - 1] = z[j]; x[b * j + b - 3] = -z[j]; x[b * j + b - 2] = z[j]
        G1 = [sum(F(I[i, j]) for j in range(N)) for i in range(N)]
        assert all(F(I[i, 0]) == xp[i] + kap * G1[i] for i in range(N)), ('A0', b, q)
        assert all(F(I[i, 1]) == x[i] + kap * G1[i] for i in range(N)), ('A1', b, q)
        assert psi == kap * phi and psip == kap * phi and chi == iota == chip == kap ** 2 * phi and phi > 0
        cnt['A'] += 1
        hN = idet(1, N); sp = Fr(idet(1, N + 1), hN); sm = Fr(hN, idet(1, N - 1))
        assert sp < 0 and sm > 0, ('signs', b, q)
        # t for N+1 and N-1
        v = col([w(q + j + 1) for j in range(q)]).transpose()
        tp = -F((v * Wm(q).solve(col([1] + [0] * (q - 1))))[0, 0])
        tm = sm * z[q - 1]
        assert tp != 0 and tm != 0
        assert abs(F(W1(q).det())) > 0 and (q == 1 or abs(F(W1(q - 1).det())) > 0)
        for (M, eps, t) in ((N + 1, 1 / sp, tp), (N - 1, -1 / sm, tm)):
            _, P, ps, psp, ch, io, chp = Q(1, M)
            k1sq = (P - phi) / eps
            # entries of (9.2): psp = kap P, ps = kap P + eps k1 t, chi = kap^2 P + 2 kap eps k1 t + eps t^2
            ek1t = ps - kap * P
            assert psp == kap * P and io == kap ** 2 * P + kap * ek1t and ch == kap ** 2 * P + 2 * kap * ek1t + eps * t * t
            assert chp == kap ** 2 * P and ek1t ** 2 == eps * k1sq * eps * t * t
            assert mbar(M) == eps * phi * kap ** 2 * t * t and mbar(M) < 0
        cnt['B'] += 1
    # (C)
    for q in range(0, NM // b + 1):
        if not inD(q): continue
        a = kern(q)[0]
        for (N, M, qs) in ((b * q + 2, b * q + 1, q), (b * q + b - 2, b * q + b - 1, q + 1)):
            if N == 2 or b * qs > NM: continue
            _, fN, pN, ppN, _, _, _ = Q(1, N)
            assert fN == 0 and pN == -a and ppN == a, ('C0', b, q, N)
            kap = alpha(qs) / c
            _, P, psM, _, _, _, _ = Q(1, M)
            phip = Q(1, b * qs)[1]
            lam = kap * P - psM; De = P - phip; m = mbar(N)
            if q == 0:
                assert m == Fr(1, c) * (Fr(b, 2) - Fr(6, c)) and m > 0, ('C q=0', b)
            else:
                d = -De; L = lam / (kap * P)
                assert d > 0 and lam > 0 and L >= c
                assert m == a * kap ** 2 / d * (a * L * L * P + 4 * a * d * (L - 1) - 2 * kap * L * L * P * (P + d)), ('C form', b, q)
                assert a > Fr(2, 3) * lam and m > 0, ('C ineq', b, q)
            cnt['C'] += 1
    # (E)
    for q in range(0, NM // b + 2):
        if not inD(q): continue
        cases = []
        if q >= 1: cases.append((b * q - 3, b * q - 2, 'c', q))
        cases.append((b * (q + 1) + 1, b * (q + 1), 'c', q + 1))
        if b >= 6 and q >= 1: cases.append((b * q + 2, b * q + 1, 'b', None))
        if b >= 6: cases.append((b * q + b - 4, b * q + b - 3, 'b', None))
        for (n, n1, kind, qq) in cases:
            if n1 + 1 > NM or n < 1: continue
            _, f, p, _, x, _, _ = Q(3, n); _, f1, p1, _, x1, _, _ = Q(3, n1)
            _, fb, pb, _, xb, _, _ = Q(1, n1 + 1)
            assert f1 == fb - pb ** 2 / xb and x1 == mbar(n1 + 1) / xb, ('E b', b, n1)
            assert f == 0 and p < 0 and f1 > 0 and x < 0, ('E d/8', b, n)
            if kind == 'c':
                k = alpha(qq) / c
                assert p1 == k * f1 and x1 == k * p1, ('E c', b, n1)
            cnt['E'] += 1
    print('b=%d (orders up to %d, theorem/corank up to %d):' % (b, NM, NT), ' '.join('%s:%d' % kv for kv in cnt.items()), 'all checks passed')
    sys.stdout.flush()

if __name__ == '__main__':
    for b, NM, NT in ((5, 520, 260), (6, 260, 220), (7, 350, 200), (8, 140, 140), (9, 170, 170)):
        run(b, NM, NT)
