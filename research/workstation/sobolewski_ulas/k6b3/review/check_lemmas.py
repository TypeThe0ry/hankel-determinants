"""Checks of Lemma tri, Lemma G2, (t3), Lemma last3, Lemma red7, jac3, Props q71, q70, and cases (i)-(iii)."""
import sys
from common import *

NT = int(sys.argv[1]) if len(sys.argv) > 1 else 60   # orders for Lemma tri / red7
UMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 26  # u-range for q71/q70
fails = []


def ok(cond, *msg):
    if not cond:
        fails.append(msg)
        print("FAIL", *msg)


def sizes(n):
    q, r = divmod(n, 3)
    return [q + (1 if i < r else 0) for i in range(3)]


def is_pow2(x):
    x = abs(Fr(x))
    if x == 0:
        return False
    a, b = x.numerator, x.denominator
    return a & (a - 1) == 0 and b & (b - 1) == 0


# ---------------- Lemma tri: explicit F H F^T = X
def check_X(j, n):
    k = 3 * j
    H = [[s3(a + b + k) for b in range(n)] for a in range(n)]
    F = [[(1 if a == b else 0) - (1 if (b == a - 1 and a % 3 != 0) else 0) for b in range(n)] for a in range(n)]
    Fm = flint.fmpz_mat(F)
    X = Fm * flint.fmpz_mat(H) * Fm.transpose()
    for a in range(n):
        for b in range(n):
            r, rp = a % 3, b % 3
            y = a // 3 + b // 3
            Wv = w(y + j + 1)
            Hv = s3(y + j)
            if r == 0 and rp == 0:
                exp = Hv
            elif r == 0 or rp == 0:
                exp = 1
            elif r == 1 and rp == 1:
                exp = 0
            elif r == 2 and rp == 2:
                exp = C * Wv
            else:
                exp = -C * Wv
            ok(int(X[a, b]) == exp, "X entry", j, n, a, b)
    ok(det(Fm) == 1, "detF")


for j in (1, 2):
    for n in (1, 2, 3, 4, 5, 7, 8, 12, 17):
        check_X(j, n)

for j in (1, 2):
    k = 3 * j
    for n in range(1, NT + 1):
        n0, n1, n2 = sizes(n)
        if n1 == n2:
            p = n1
            Dp, Sp = D(j, p), S(j, p)
            hh, TT = h(j, n0), T(j, n0)
            lhs = Fr(h(k, n))
            rhs = (-1) ** p * C ** (2 * p) * (Dp * Dp * hh + Fr(3, C) * Dp * Sp * TT)
            ok(lhs == rhs, "tri(a) det", j, n)
            ok(T(k, n) == (-1) ** p * C ** (2 * p) * Dp * Dp * TT, "tri(a) T", j, n)
        else:
            p = n2
            ok(T(k, n) == 0, "tri(b) T", j, n)
            ok(abs(h(k, n)) == C ** (2 * p) * abs(T(j, p + 1)) * G(j, p) ** 2, "tri(b) det", j, n)
print("Lemma tri done")

# ---------------- Lemma G2
for qq in range(0, 30):
    ok(abs(G(2, 3 * qq)) == abs(G(0, qq) * D(1, qq) ** 2), "G2 3q", qq)
    ok(abs(G(2, 3 * qq + 1)) == abs(D(0, qq + 1) * G(1, qq) * D(1, qq)), "G2 3q+1", qq)
    ok(abs(G(2, 3 * qq + 2)) == abs(D(0, qq + 1) * G(1, qq) * D(1, qq + 1)), "G2 3q+2", qq)
for n in range(0, 90):
    ok((G(2, n) != 0) == (inD(n) or inD(n + 1) or inD(n + 2)), "G2 set", n)
print("Lemma G2 done")

# ---------------- jac3
for n in range(0, 60):
    ok(gam(3, n) ** 2 == h(3, n) * T(3, n + 1) - h(3, n + 1) * T(3, n), "jac3 H", n)
    ok(G(2, n) ** 2 == D(2, n) * S(2, n + 1) - D(2, n + 1) * S(2, n), "jac3 W", n)
print("jac3 done")

# ---------------- (t3)
for u in range(0, 25):
    e = (-1) ** u * C ** (2 * u) * D(1, u) ** 2
    ok(T(3, 3 * u) == e * T(1, u), "t3 3u", u)
    ok(T(3, 3 * u + 1) == e * T(1, u + 1), "t3 3u+1", u)
    ok(T(3, 3 * u + 2) == 0, "t3 3u+2", u)
    if T(3, 3 * u) != 0:
        ok(th(3, 3 * u) == th(1, u) + Fr(3, 2) * sig(1, u), "theta3 3u", u)
        ok(th(3, 3 * u) > 0, "theta3>0", u)
    ok((T(3, 3 * u) != 0) == (u >= 1 and (inD(u) or inD(u - 1))), "T3 3u set", u)
    if T(3, 3 * u + 1) != 0:
        ok(th(3, 3 * u + 1) == th(1, u + 1) + Fr(3, 2) * sig(1, u), "theta3 3u+1", u)
        ok(th(3, 3 * u + 1) > 0, "theta3>0 b", u)
    ok((T(3, 3 * u + 1) != 0) == (inD(u) or inD(u + 1)), "T3 3u+1 set", u)
print("t3 done; T3_0 =", T(3, 0))

# ---------------- Lemma last3
Us = [u for u in range(0, UMAX + 1) if inD(u) or inD(u + 1)]
for u in Us:
    if inD(u) and u >= 1:
        n = 3 * u + 1
        ok(last_entry_inv_one(Hm(3, n)) == Fr(gam(1, u)) / (T(1, u + 1) * th(3, n)), "last3a H", u)
        K = 1 + sig(0, u + 1) + 2 * sig(1, u)
        ok(last_entry_inv_one(Wm(2, n)) == Fr(G(0, u), D(0, u + 1)) / K, "last3a W", u)
    n = 3 * u + 2
    ok(last_entry_inv_one(Hm(3, n)) == Fr(D(1, u), G(1, u)), "last3b H", u)
    ok(last_entry_inv_one(Wm(2, n)) == Fr(D(1, u), G(1, u)), "last3b W", u)
    n = 3 * u + 3
    v = Fr(G(1, u), D(1, u + 1))
    ok(last_entry_inv_one(Hm(3, n)) == v / (2 * th(3, n)), "last3c H", u)
    K2 = 1 + sig(0, u + 1) + 2 * sig(1, u + 1)
    ok(last_entry_inv_one(Wm(2, n)) == v / K2, "last3c W", u)
print("Lemma last3 done")


# ---------------- Lemma red7
def P3(q, x):
    return (D(2, q) * h(3, q + 1) + C * D(2, q + 1) * h(3, q)
            + ((x + 1) * D(2, q) - 2 * S(2, q)) * T(3, q + 1)
            + C * ((x + 1) * D(2, q + 1) - 2 * S(2, q + 1)) * T(3, q)
            - 4 * G(2, q) * gam(3, q))


def Phi3(q):
    return D(2, q) * T(3, q + 1) + C * D(2, q + 1) * T(3, q)


for qq in range(0, 30):
    ok(P3(qq, Fr(5, 3)) - P3(qq, 0) == Fr(5, 3) * Phi3(qq), "P3 linear", qq)
for n in range(1, NT + 1):
    qq, rho = divmod(n, 3)
    d7 = h(7, n)
    if rho == 0 and D(2, qq) != 0:
        f = Fr(D(2, qq)) ** 2 * (h(3, qq) + (2 - Fr(3, 2) * sig(2, qq)) * T(3, qq))
    elif rho == 1 and D(2, qq) != 0:
        f = D(2, qq) * P3(qq, 1 + sig(2, qq) / 2)
    elif rho == 2 and D(2, qq + 1) != 0:
        f = D(2, qq + 1) * P3(qq, 1 + sig(2, qq + 1) / 2)
    else:
        continue
    if f == 0:
        ok(d7 == 0, "red7 zero", n)
    else:
        ok(is_pow2(Fr(d7) / f), "red7 ratio", n, Fr(d7) / f if f else None)
print("Lemma red7 done")

# ---------------- Prop q71
for u in Us:
    for qq, sb in ((3 * u + 1, sig(1, u)), (3 * u + 2, sig(1, u + 1))):
        ph = Phi3(qq)
        ok(ph != 0, "q71 Phi", qq)
        val = Fr(P3(qq, 0)) / ph
        exp = th(1, u + 1) + Fr(1, 2) * (1 + sb - sig(0, u + 1))
        ok(val == exp, "q71 formula", qq, val, exp)
        ok(exp + 1 > 0, "q71 pos", qq)
print("Prop q71 done")

# ---------------- Prop q70
for u in range(1, UMAX + 1):
    if not inD(u):
        continue
    qq = 3 * u
    g = Fr(G(0, u), D(0, u)); dl = Fr(D(0, u + 1), D(0, u)); Dl = sig(0, u + 1) - sig(0, u)
    r = Fr(D(0, u) * T(1, u + 1), C * D(0, u + 1) * T(1, u))
    om = g * gam(1, u) * T(1, u); ww = om / T(1, u) ** 2
    L = 1 + sig(0, u) + 2 * sig(1, u)
    F = 2 * (r + 1) - 2 * ww / dl - ww ** 2 * L / (2 * Dl * dl ** 2)
    E = Dl + (r + 1) * L
    ph = Phi3(qq)
    ok(ph != 0, "q70 Phi", u)
    val = Fr(P3(qq, 0)) / ph
    ok(val == th(3, qq) - 1 + F / E, "q70 formula", u, val, th(3, qq) - 1 + F / E)
    ok(F / E > 0, "q70 F/E>0", u)
    # intermediate quantities
    d3 = Fr(D(2, qq + 1), D(2, qq))
    ok(d3 == dl * (L + Dl) / L, "q70 delta3", u)
    r3 = Fr(T(3, qq + 1)) / (C * d3 * T(3, qq))
    ok(r3 == r * L / (L + Dl), "q70 r3", u)
    b3 = th(3, qq) - th(3, qq + 1)
    ok(b3 == ww ** 2 / (C * dl ** 2 * Dl * r), "q70 beta3", u)
    w3 = Fr(G(2, qq), D(2, qq)) * gam(3, qq) / T(3, qq)
    ok(w3 == ww / L, "q70 w3", u)
    ok(sig(2, qq) == 1 - 1 / L and sig(2, qq + 1) == 1 - 1 / (L + Dl), "q70 sig2", u)
    print("  q70 u=%d F/E=%s r=%s" % (u, float(F / E), float(r)))
print("Prop q70 done")

# ---------------- k=7 cases (i)-(iii): q=3u, u not in D, u in D+-1
for u in range(1, UMAX + 1):
    if inD(u) or not (inD(u - 1) or inD(u + 1)):
        continue
    qq = 3 * u
    ok(G(2, qq) == 0, "G2 zero", u)
    vals = [P3(qq, x) for x in (1, 2, Fr(3, 2))]
    if inD(u - 1) and inD(u + 1):
        ok(Phi3(qq) == 0, "(i) Phi", u)
        exp = D(2, qq) * T(3, qq + 1) * (th(3, qq + 1) - th(3, qq))
        p = (u - 1) // 3
        ok(th(3, qq + 1) - th(3, qq) == (sig(0, p + 1) - sig(0, p)) / 2, "(i) diff", u)
        tag = "(i)"
    elif inD(u - 1):
        exp = D(2, qq) * h(3, qq + 1); tag = "(ii)"
        ok(D(2, qq + 1) == 0 and S(2, qq + 1) == 0 and T(3, qq + 1) == 0, "(ii) zeros", u)
    else:
        exp = C * D(2, qq + 1) * h(3, qq); tag = "(iii)"
        ok(D(2, qq) == 0 and S(2, qq) == 0 and T(3, qq) == 0, "(iii) zeros", u)
    for vv in vals:
        ok(vv == exp and exp != 0, tag, u, vv, exp)
print("cases (i)-(iii) done")

# ---------------- k=6 closed forms (proof of Theorem for k=6)
for n in range(1, NT + 1):
    qq, rho = divmod(n, 3)
    if rho == 0 and D(2, qq) != 0:
        f = Fr(D(2, qq)) ** 2 * (h(2, qq) + Fr(3, 2) * sig(2, qq) * T(2, qq))
    elif rho == 1 and D(2, qq) != 0:
        f = Fr(D(2, qq)) ** 2 * (h(2, qq + 1) + Fr(3, 2) * sig(2, qq) * T(2, qq + 1))
    elif rho == 2:
        f = T(2, qq + 1) * G(2, qq) ** 2
    else:
        continue
    if f == 0:
        ok(h(6, n) == 0, "k6 zero", n)
    else:
        ok(is_pow2(Fr(h(6, n)) / f), "k6 ratio", n)
print("k=6 closed forms done")
print("TOTAL FAILS:", len(fails))
