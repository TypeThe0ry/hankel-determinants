# Check Lemma W5 (and the W4 facts used) for small q.
import sys
from flint import fmpq
from base import W, inD

Q = int(sys.argv[1]) if len(sys.argv) > 1 else 30
W1, W2, W4, W5 = W(1), W(2), W(4), W(5)
D1, S1, G1 = W1.d, W1.t, W1.g
D2, S2, G2 = W2.d, W2.t, W2.g
D5, S5, G5 = W5.d, W5.t, W5.g
def pm(a, b): return a == b or a == -b
def sg(F, n): return fmpq(F.t(n)) / F.d(n)
errs = []
def chk(c, m):
    if not c: errs.append(m); print("FAIL", m, flush=True)
def inDD(u, sh): return any(inD(u - s) for s in sh)
for q in range(0, Q + 1):
    # D5_{3q}
    if D1(q) != 0 and D2(q) != 0:
        chk(pm(D5(3*q), D1(q) * D2(q)**2 * (1 + sg(W1, q) + 2 * sg(W2, q))), ("D0", q))
    else:
        chk(D5(3*q) == 0, ("D0z", q))
    if D1(q+1) != 0 and D2(q) != 0:
        chk(pm(D5(3*q+1), D1(q+1) * D2(q)**2 * (1 + sg(W1, q+1) + 2 * sg(W2, q))), ("D1", q))
    else:
        chk(D5(3*q+1) == 0, ("D1z", q))
    chk(pm(D5(3*q+2), D1(q+1) * G2(q)**2), ("D2", q))
    chk(pm(G5(3*q), G1(q) * D2(q)**2), ("G0", q))
    chk(pm(G5(3*q+1), D1(q+1) * G2(q) * D2(q)), ("G1", q))
    chk(pm(G5(3*q+2), D1(q+1) * D2(q+1) * G2(q)), ("G2", q))
    for r in range(3):
        n = 3*q + r
        win = any(inD(e) for e in range(n - 1, n + 6))
        chk((D5(n) != 0) == win, ("Dzero", n))
        if D5(n) != 0:
            s = sg(W5, n); chk(0 <= s <= 1, ("sig", n, s))
        else:
            chk(S5(n) == 0, ("S0", n))
    chk((G5(3*q) != 0) == inDD(q, (0, -1)), ("G0z", q))
    chk((G5(3*q+1) != 0) == inDD(q, (0, -1, -2)), ("G1z", q))
    chk((G5(3*q+2) != 0) == inDD(q, (0, -1, -2)), ("G2z", q))
    # W4 facts used later
    for r in range(3):
        n = 3*q + r
        win = any(inD(e) for e in range(n - 1, n + 5))
        chk((W4.d(n) != 0) == win, ("D4zero", n))
        if W4.d(n) == 0: chk(W4.t(n) == 0, ("S4", n))
    print("q", q, flush=True)
print("ERRORS:", errs)
