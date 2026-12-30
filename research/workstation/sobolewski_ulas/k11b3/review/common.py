"""Independent referee computations for Sec. 8 (shifts 11, 12), base 3.
Exact integer determinants via python-flint; rationals via fractions.Fraction."""
from functools import lru_cache
from fractions import Fraction as Fr
import flint

B = 3
C = 2  # c = b-1


def s3(m):
    s = 0
    while m:
        s += m % 3
        m //= 3
    return s


def nu3(m):
    assert m >= 1
    v = 0
    while m % 3 == 0:
        m //= 3
        v += 1
    return v


def w(m):
    return 1 + nu3(m)


def inD(m):
    if m < 0:
        return False
    while m:
        if m % 3 == 1:
            return False
        m //= 3
    return True


def det_int(rows):
    if len(rows) == 0:
        return 1
    return int(flint.fmpz_mat(rows).det())


# H^(k)_n = [s3(i+j+k)], W^(t)_n = [w(i+j+t+1)]
def f_H(k):
    return lambda m: s3(m + k)


def f_W(t):
    return lambda m: w(m + t + 1)


@lru_cache(maxsize=None)
def quad(kind, k, n):
    """returns (det A_n, 1^T adj(A_n) 1, det[A_{(n+1)x n} | 1]) for A = H^(k) or W^(k)"""
    f = f_H(k) if kind == 'H' else f_W(k)
    A = [[f(i + j) for j in range(n)] for i in range(n)]
    d = det_int(A)
    dU = det_int([[x + 1 for x in row] for row in A])
    S = dU - d
    R = [[f(i + j) for j in range(n)] + [1] for i in range(n + 1)]
    g = det_int(R)
    return d, S, g


def h(k, n):
    return quad('H', k, n)[0]


def T(k, n):
    return quad('H', k, n)[1]


def gam(k, n):
    return quad('H', k, n)[2]


def D(t, n):
    return quad('W', t, n)[0]


def S(t, n):
    return quad('W', t, n)[1]


def G(t, n):
    return quad('W', t, n)[2]


def sig(t, n):
    d = D(t, n)
    return Fr(S(t, n), d) if d != 0 else None


def theta(k, n):
    t = T(k, n)
    return Fr(h(k, n), t) if t != 0 else None


def P_mu(kW, kH, mu, p, x):
    """P^{(kH,mu)}_p(x) of Lemma red8 with W-superscript kW and H-superscript kH:
    D_p h_{p+1} + c D_{p+1} h_p + ((x+2mu-3)D_p - mu^2/c S_p) T_{p+1}
    + c((x+2mu-3) D_{p+1} - mu^2/c S_{p+1}) T_p - 2 mu G_p gamma_p"""
    x = Fr(x)
    Dp, Dp1 = D(kW, p), D(kW, p + 1)
    Sp, Sp1 = S(kW, p), S(kW, p + 1)
    return (Dp * h(kH, p + 1) + C * Dp1 * h(kH, p)
            + ((x + 2 * mu - 3) * Dp - Fr(mu * mu, C) * Sp) * T(kH, p + 1)
            + C * ((x + 2 * mu - 3) * Dp1 - Fr(mu * mu, C) * Sp1) * T(kH, p)
            - 2 * mu * G(kW, p) * gam(kH, p))


def Phi(kW, kH, p):
    return D(kW, p) * T(kH, p + 1) + C * D(kW, p + 1) * T(kH, p)


def pow2_ratio(a, b):
    """if a/b = +-2^m return (sign, m) else None"""
    if a == 0 or b == 0:
        return None
    r = Fr(a) / Fr(b)
    sg = 1 if r > 0 else -1
    r = abs(r)
    num, den = r.numerator, r.denominator
    if num & (num - 1) == 0 and den & (den - 1) == 0:
        return sg, num.bit_length() - den.bit_length()
    return None


def meets(lo, hi):
    return any(inD(m) for m in range(max(lo, 0), hi + 1))
