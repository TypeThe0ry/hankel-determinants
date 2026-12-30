# Check Lemma H5 (a)-(d) exactly for small u.
import sys
from flint import fmpq, fmpz
from base import H, W, inD, c

U = int(sys.argv[1]) if len(sys.argv) > 1 else 20
H5, H2, W1, W2 = H(5), H(2), W(1), W(2)
D1, S1, G1 = W1.d, W1.t, W1.g
D2, S2, G2 = W2.d, W2.t, W2.g
hh, hT, hg = H2.d, H2.t, H2.g
T5, h5, g5 = H5.t, H5.d, H5.g
def Phi(u): return D1(u) * hT(u + 1) + c * D1(u + 1) * hT(u)
def Phat(mu, u, x):
    x = fmpq(x)
    return (D1(u) * hh(u + 1) + c * D1(u + 1) * hh(u)
            + ((x + 2 * mu - 3) * D1(u) - fmpq(mu * mu, c) * S1(u)) * hT(u + 1)
            + c * ((x + 2 * mu - 3) * D1(u + 1) - fmpq(mu * mu, c) * S1(u + 1)) * hT(u)
            - 2 * mu * G1(u) * hg(u))
def pm(a, b):
    return a == b or a == -b
def inDD(u, shifts):
    return any(inD(u - s) for s in shifts)  # u in D+s

errs = []
def chk(cond, msg):
    if not cond:
        errs.append(msg); print("FAIL", msg, flush=True)

for u in range(0, U + 1):
    # (a)
    chk(pm(T5(3*u), c**(2*u) * D2(u) * D1(u) * hT(u)), ("a0", u))
    chk(pm(T5(3*u+1), c**(2*u) * D2(u) * Phi(u)), ("a1", u))
    chk(pm(T5(3*u+2), c**(2*u+1) * D2(u) * D1(u+1) * hT(u+1)), ("a2", u))
    chk(D1(u) * hT(u) * T5(3*u+1) == Phi(u) * T5(3*u), ("rel1", u))
    chk(Phi(u) * T5(3*u+2) == c * D1(u+1) * hT(u+1) * T5(3*u+1), ("rel2", u))
    chk(D2(u) * T5(3*u+3) == -c * D2(u+1) * T5(3*u+2), ("rel3", u))
    s = W1.sig(u) if D1(u) != 0 else None
    sp = W1.sig(u+1) if D1(u+1) != 0 else None
    t = W2.sig(u) if D2(u) != 0 else None
    # (b)
    if T5(3*u) != 0:
        chk(h5(3*u) / fmpq(T5(3*u)) == H2.ratio(u) + 1 + (t - s) / 2, ("b0", u))
    if T5(3*u+1) != 0:
        chk(h5(3*u+1) / fmpq(T5(3*u+1)) == Phat(1, u, 2 + t / 2) / Phi(u), ("b1", u))
    if T5(3*u+2) != 0:
        chk(h5(3*u+2) / fmpq(T5(3*u+2)) == H2.ratio(u+1) + 1 + (t - sp) / 2, ("b2", u))
    # (c) zero sets
    if u >= 1:
        chk((T5(3*u) != 0) == inDD(u, (0, 1, -1)), ("c0", u))
    chk((T5(3*u+1) != 0) == inDD(u, (0, -1)), ("c1", u))
    chk((T5(3*u+2) != 0) == inDD(u, (0, -1, -2)), ("c2", u))
    for r in range(3):
        n = 3*u + r
        if n >= 1 and T5(n) != 0:
            chk(h5(n) / fmpq(T5(n)) > 0, ("cpos", n))
    # (d)
    if u >= 1 and inDD(u, (0, -1)):
        gu = fmpq(G1(u)) / D1(u); nu = fmpq(G1(u)) / D1(u+1)
        chk(g5(3*u) == T5(3*u) * (fmpq(hg(u)) / hT(u) + gu), ("d0", u, g5(3*u), T5(3*u) * (fmpq(hg(u)) / hT(u) + gu)))
        chk(g5(3*u+1) == T5(3*u+2) * (fmpq(hg(u)) / hT(u+1) - nu / c), ("d1", u, g5(3*u+1), T5(3*u+2) * (fmpq(hg(u)) / hT(u+1) - nu / c)))
    if T5(3*u+2) != 0:
        chk(g5(3*u+2) == -T5(3*u+2) * fmpq(G2(u)) / D2(u), ("d2", u, g5(3*u+2), -T5(3*u+2) * fmpq(G2(u)) / D2(u)))
    print("u", u, "done; T5:", [int(T5(3*u+r)) != 0 for r in range(3)], flush=True)
print("theta5_1, theta5_4:", H5.ratio(1), H5.ratio(4))
print("ERRORS:", errs)
