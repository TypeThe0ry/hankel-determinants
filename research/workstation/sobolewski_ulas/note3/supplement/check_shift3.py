#!/usr/bin/env python3
"""Section 7 (shift by three): exact checks of every formula used in the proof.

For b = 3..7 and all orders n up to a bound:
 (T)  det H^(3)_n != 0  iff  one of n-2,...,n+3 lies in D; corank = distance to the nearest such order;
 (S)  chi_n := e_0^T (H^(1)_n)^{-1} e_0 = det H^(3)_{n-1} / det H^(1)_n is positive iff b | n or n = 1,
      and negative otherwise, for all n >= 1 with H^(1)_n nonsingular;
 (R1) the bordering identity (phi_{n+1}-phi_n)(chi_{n+1}-chi_n) = (psi_{n+1}-psi_n)^2;
 (R2) for n = bq: psi_n = (alpha_q/c) phi_n and chi_n = (alpha_q/c) psi_n, and the explicit solution vector;
 (R3) at the orders n in E with 1^T adj(H^(1)_n) 1 = 0: the vector u = (H^(1)_n)^{-1} 1 satisfies
      1^T u = 0, H^(0)_n u = 1, W_n u = 0, and its first entry is -a_p for the p given in the text;
 (R4) for q in D, q >= 1: r_q = -alpha_{q+1}/alpha_q, and
      theta psi-bar at bq+1 = -alpha_q (upsilon_q + (b-2)/c),  theta psi-bar at bq+b-1 = -alpha_q upsilon_q - (b-2) alpha_{q+1}/c,
      with upsilon_q = gamma_q / (c g_q T_q) >= 0, together with the intermediate identities of the proof
      (the parts of the solution on the classes, the kernel vector z, lambda, the sign of h_{q+1}/h_q);
      and phi_{b-1} = 2/b, psi_{b-1} = 2/(bc), chi_{b-1} = (2-bc)/(bc^2).
      These checks are also run for some larger q in D (list 'extra').
Exact rational arithmetic (python-flint).  Usage: python3 check_shift3.py
"""
import sys
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpz_mat

def run(b, NM, extra=()):
    c = b - 1
    def s(m):
        t = 0
        while m > 0: t += m % b; m //= b
        return t
    def w(m):
        t = 1
        while m % b == 0: m //= b; t += 1
        return t
    def inD(n):
        if n < 0: return False
        while n:
            if n % b not in (0, b - 1): return False
            n //= b
        return True
    F = lambda x: Fr(int(x.p), int(x.q))
    def mat(n, f): return fmpq_mat(n, n, [f(i, j) for i in range(n) for j in range(n)])
    H = lambda k, n: mat(n, lambda i, j: s(i + j + k))
    Wm = lambda n: mat(n, lambda i, j: w(i + j + 1))
    def zdet(k, n):
        return int(fmpz_mat(n, n, [s(i + j + k) for i in range(n) for j in range(n)]).det()) if n else 1
    fails = []
    # ---- (T) nonvanishing pattern and corank
    Dset = [d for d in range(0, NM + 8) if inD(d)]
    good = lambda n: any(n - 2 <= d <= n + 3 for d in Dset)
    for n in range(0, NM + 1):
        nz = zdet(3, n) != 0
        if nz != good(n): fails.append(('T', n))
        if not nz:
            dist = min(abs(n - m) for m in range(0, NM + 8) if good(m))
            rk = fmpz_mat(n, n, [s(i + j + 3) for i in range(n) for j in range(n)]).rank()
            if n - rk != dist and n + dist <= NM: fails.append(('corank', n))
    # ---- Gram quantities of (H^(1)_n)^{-1} on (1, e_0)
    G1 = {}; inv1 = {}
    for n in range(1, NM + 2):
        M = H(1, n)
        if M.det() == 0: continue
        I = M.inv(); inv1[n] = I
        phi = sum(F(I[i, j]) for i in range(n) for j in range(n)); psi = sum(F(I[0, j]) for j in range(n))
        G1[n] = (phi, psi, F(I[0, 0]))
    WG = {}; Winv = {}
    for n in range(1, NM + 2):
        M = Wm(n)
        if M.det() == 0: continue
        I = M.inv(); Winv[n] = I
        WG[n] = (sum(F(I[i, j]) for i in range(n) for j in range(n)), sum(F(I[0, j]) for j in range(n)), F(I[0, 0]))
    WG[0] = (Fr(0), Fr(0), Fr(0))
    a = {}
    for q in range(0, NM):
        if inD(q) and q + 1 in WG: a[q] = (WG[q + 1][1] - WG[q][1]) / (WG[q + 1][0] - WG[q][0])
    cnt = dict(S=0, R1=0, R2=0, R3=0, R4=0)
    # ---- (S) sign rule, and chi = h3_{n-1}/h1_n
    for n in range(1, NM + 1):
        if n not in G1: continue
        chi = G1[n][2]
        if chi != Fr(zdet(3, n - 1), zdet(1, n)): fails.append(('chi=h3/h1', n))
        pos = (n % b == 0) or n == 1
        if (chi > 0) != pos or chi == 0: fails.append(('S', n))
        cnt['S'] += 1
    # ---- (R1)
    for n in range(1, NM):
        if n in G1 and n + 1 in G1:
            A, B = G1[n], G1[n + 1]
            if (B[0] - A[0]) * (B[2] - A[2]) != (B[1] - A[1]) ** 2: fails.append(('R1', n))
            cnt['R1'] += 1
    # ---- (R2) orders bq
    for q in range(1, NM // b + 1):
        n = b * q
        if n not in G1 or q not in WG: continue
        phi, psi, chi = G1[n]; mu0 = WG[q][1] / c
        if psi != mu0 * phi or chi != mu0 * psi or phi <= 0 or mu0 <= 0: fails.append(('R2', n))
        eta = [-F(Winv[q][j, 0]) / c for j in range(q)]
        x = [Fr(0)] * n
        for j in range(q): x[b * j + b - 2] = -eta[j]; x[b * j + b - 1] = eta[j]
        ok = all(sum(s(i + j + 1) * x[j] for j in range(n)) == (1 if i == 0 else 0) - mu0 for i in range(n))
        if not ok or sum(x) != 0 or x[0] != 0: fails.append(('R2vec', n))
        cnt['R2'] += 1
    # ---- (R3) orders with T = 0
    def a_rule(n):
        # first entry of u, following the text: reduce n to m = ceil(n/b) while m carries the property
        m = n
        while True:
            q, rho = divmod(m, b)
            if inD(q) and 2 <= rho <= b - 1: return -a[q]      # explicit vector (P for rho<=b-2, P^- for rho=b-1)
            m = -(-m // b)
            if m < 2: return None
    for n in range(2, NM + 1):
        if n not in G1 or G1[n][0] != 0: continue
        I = inv1[n]; u = [sum(F(I[i, j]) for j in range(n)) for i in range(n)]
        if sum(u) != 0: fails.append(('R3sum', n))
        if any(sum(s(i + j) * u[j] for j in range(n)) != 1 for i in range(n)): fails.append(('R3H0', n))
        if any(sum(w(i + j + 1) * u[j] for j in range(n)) != 0 for i in range(n)): fails.append(('R3W', n))
        if u[0] != a_rule(n) or u[0] >= 0: fails.append(('R3first', n))
        cnt['R3'] += 1
    # ---- (R4) orders bq+1 and bq+b-1 (Lemma 7.4), with every intermediate identity of its proof
    if G1[b - 1][0] != Fr(2, b) or G1[b - 1][1] != Fr(2, b * c) or G1[b - 1][2] != Fr(2 - b * c, b * c * c): fails.append(('base b-1', b - 1))
    def r4(q):
        ones = lambda n: fmpq_mat(n, 1, [1] * n)
        col = lambda v: [F(v[i, 0]) for i in range(v.nrows())]
        H1q = H(1, q); H1q1 = H(1, q + 1); Wq = Wm(q); Wq1 = Wm(q + 1)
        hq, hq1, Dq, Dq1 = F(H1q.det()), F(H1q1.det()), F(Wq.det()), F(Wq1.det())
        k0 = col(Wq.solve(ones(q))) + [Fr(0)]; k1 = col(Wq1.solve(ones(q + 1)))
        sq, sq1, al, al1 = sum(k0), sum(k1), k0[0], k1[0]      # sigma_q, sigma_{q+1}, alpha_q, alpha_{q+1}
        v = col(H1q1.solve(ones(q + 1))); vq = col(H1q.solve(ones(q)))
        Tq, Tq1, gam = sum(vq) * hq, sum(v) * hq1, v[q] * hq1
        Gq = k1[q] * Dq1
        g, dl, Dl = Gq / Dq, Dq1 / Dq, sq1 - sq
        if gam * gam != hq * Tq1 - hq1 * Tq: fails.append(('jac', q))
        if g * g != dl * Dl: fails.append(('g^2=delta*Delta', q))
        z = [(k1[i] - k0[i]) / Dl for i in range(q + 1)]          # normalised kernel vector x^{(q)}
        aq = z[0]
        if sum(z) != 1 or any(sum(w(i + j + 1) * z[j] for j in range(q + 1)) != 0 for i in range(q)): fails.append(('kernel', q))
        zeta = sum(w(q + j + 1) * z[j] for j in range(q + 1))
        if zeta != g / Dl or z[q] != 1 / g or k1[q] != g / dl: fails.append(('zeta', q))
        if 1 - sum(w(q + j + 1) * k0[j] for j in range(q + 1)) != g: fails.append(('kappa*', q))
        r = Dq * Tq1 / (c * Dq1 * Tq)
        if r != -al1 / al or 1 + r != -aq * Dl / al or r >= 0: fails.append(('P1', q))
        # sign of h_{q+1}/h_q for q in D (used with Lemma 7.1)
        if (hq1 / hq > 0) != (q % b != 0): fails.append(('sign h', q))
        ups = gam / (c * g * Tq)
        if ups < 0: fails.append(('ups', q))
        for rho in (1, b - 1):
            n = b * q + rho
            Hn = H(1, n)
            u = col(Hn.solve(ones(n)))
            phi = sum(u)
            if phi <= 0: fails.append(('phi', n)); continue
            uh = [t / phi for t in u]                              # hat u: H uh = theta 1, 1^T uh = 1
            ks, als = (k0, al) if rho == 1 else (k1, al1)
            qs = q if rho == 1 else q + 1
            lam = (Dl * (ups + 1) if rho == 1 else Dl * (ups - r)) / (1 + r)
            # parts of uh on the classes
            x0 = [uh[b * j] for j in range(q + 1)]
            if x0 != [ks[j] / c + lam * z[j] for j in range(q + 1)]: fails.append(('class 0', n))
            for rr in range(1, b - 1):
                if [uh[b * j + rr] for j in range(qs)] != [ks[j] / c for j in range(qs)]: fails.append(('class r', n, rr))
            val = -al * (ups + Fr(b - 2, c)) if rho == 1 else -al * ups - (b - 2) * al1 / c
            if uh[0] != val or uh[0] != als / c + lam * aq or val >= 0: fails.append(('mu', n))
            cnt['R4'] += 1
    for q in range(1, NM // b):
        if inD(q): r4(q)
    for q in extra: r4(q)
    print('b=%d, n<=%d: checks S:%d R1:%d R2:%d R3:%d R4:%d; failures: %s' % (b, NM, cnt['S'], cnt['R1'], cnt['R2'], cnt['R3'], cnt['R4'], fails if fails else 'none'))
    return not fails

if __name__ == '__main__':
    ok = True
    # 'extra': further q in D for the checks (R4), beyond q < NM/b
    for b, NM, extra in ((3, 84, (54, 56, 60, 62)), (4, 70, (48, 51, 60, 63)), (5, 80, (20, 24, 100)), (6, 50, (30, 35)), (7, 60, (42, 48))):
        ok = run(b, NM, extra) and ok
    print('ALL CHECKS PASSED' if ok else 'FAILURES')
