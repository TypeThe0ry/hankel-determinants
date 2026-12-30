"""Check Proposition Wt for b=3..7 (and the remark after it)."""
import sys
from common import *

def run(b, N):
    w = lambda x: 1 + nu(x, b)
    fW = lambda t: (lambda i, j: w(i + j + t + 1))
    Q = N // b + 2
    D = []; S = []; D1 = []; S1 = []; G = []; G1 = []
    for q in range(Q + 1):
        d, s = DS(fW(0), q); D.append(d); S.append(s)
        d, s = DS(fW(1), q); D1.append(d); S1.append(s)
        G.append(bord(fW(0), q)); G1.append(bord(fW(1), q))
    bad = 0; checked = 0
    for t in range(1, b):
        for n in range(0, N + 1):
            q, rho = divmod(n, b)
            Dt, St = DS(fW(t), n)
            # predicted polynomial A + c*B (up to sign)
            if rho == 0:
                A = D[q] ** (b - t - 1) * D1[q] ** (t - 1) * D[q] * D1[q]
                B = D[q] ** (b - t - 1) * D1[q] ** (t - 1) * ((b - t) * S[q] * D1[q] + t * D[q] * S1[q])
            elif rho == b - t:
                A = D[q + 1] ** (b - t - 1) * D1[q] ** (t - 1) * D[q + 1] * D1[q]
                B = D[q + 1] ** (b - t - 1) * D1[q] ** (t - 1) * ((b - t) * S[q + 1] * D1[q] + t * D[q + 1] * S1[q])
            elif t <= b - 2 and rho == 1:
                A = 0; B = D[q] ** (b - 2 - t) * D1[q] ** t * G[q] ** 2
            elif t <= b - 2 and rho == b - t - 1:
                A = 0; B = D[q + 1] ** (b - 2 - t) * D1[q] ** t * G[q] ** 2
            elif t >= 2 and rho == b - t + 1:
                A = 0; B = D[q + 1] ** (b - t) * D1[q] ** (t - 2) * G1[q] ** 2
            elif t >= 2 and rho == b - 1:
                A = 0; B = D[q + 1] ** (b - t) * D1[q + 1] ** (t - 2) * G1[q] ** 2
            else:
                A = 0; B = 0
            # D^{(t)}_n(c) = Dt + (c-1) St = (Dt-St) + c St
            ok = (Dt - St, St) in ((A, B), (-A, -B))
            # check that coinciding residues agree
            alts = []
            if t <= b - 2 and rho == 1: alts.append(D[q] ** (b - 2 - t) * D1[q] ** t * G[q] ** 2)
            if t <= b - 2 and rho == b - t - 1: alts.append(D[q + 1] ** (b - 2 - t) * D1[q] ** t * G[q] ** 2)
            if t >= 2 and rho == b - t + 1: alts.append(D[q + 1] ** (b - t) * D1[q] ** (t - 2) * G1[q] ** 2)
            if t >= 2 and rho == b - 1: alts.append(D[q + 1] ** (b - t) * D1[q + 1] ** (t - 2) * G1[q] ** 2)
            if len(alts) > 1 and abs(alts[0]) != abs(alts[1]): ok = False; print('coincide mismatch', b, t, n)
            # nonvanishing list
            iD = lambda m: inD(m, b)
            pred = ((rho == 0 and (iD(q) or iD(q - 1))) or (rho == b - t and (iD(q) or iD(q + 1)))
                    or (rho in (1, b - t - 1) and t <= b - 2 and iD(q))
                    or (rho in (b - t + 1, b - 1) and t >= 2 and (iD(q) or iD(q + 1))))
            if pred != (Dt != 0): ok = False; print('list mismatch', b, t, n, Dt)
            if Dt != 0:
                sg = Fr(St, Dt)
                if not (0 <= sg <= 1): ok = False; print('sigma out', b, t, n, sg)
            else:
                if St != 0: ok = False; print('S nonzero with D=0', b, t, n)
            # remark: window [n-1,n+t]
            win = any(iD(m) for m in range(n - 1, n + t + 1))
            if t <= 3 and win != (Dt != 0): print('REMARK t<=3 window fails', b, t, n)
            if b == 3 and t == 2 and win != (Dt != 0): ok = False; print('b3t2 window fails', n)
            checked += 1
            if not ok:
                bad += 1; print('FAIL', b, t, n, Dt, St, A, B)
    print('b=%d N=%d checked=%d bad=%d' % (b, N, checked, bad)); sys.stdout.flush()
    return bad

if __name__ == '__main__':
    tot = 0
    for b, N in ((3, 120), (4, 90), (5, 80), (6, 70), (7, 60), (8, 50)):
        tot += run(b, N)
    # the counterexample in the remark
    w5 = lambda i, j: 1 + nu(i + j + 5, 5)
    print('b=5 D^(4)_3 =', DS(w5, 3)[0])
    print('TOTAL BAD', tot)
