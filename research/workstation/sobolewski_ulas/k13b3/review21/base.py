# Independent base routines for review21 (b=3, c=2).
import flint
from fractions import Fraction as Fr
from functools import lru_cache

C = 2

def s3(m):
    s = 0
    while m:
        s += m % 3; m //= 3
    return s

def nu3(m):
    k = 0
    while m % 3 == 0:
        m //= 3; k += 1
    return k

def w(m):
    return 1 + nu3(m)

def det(rows):
    n = len(rows)
    if n == 0:
        return 1
    return int(flint.fmpz_mat(rows).det())

def hank(f, off, n, m=None):
    # rows i<n, cols j<m, entry f(i+j+off)
    if m is None: m = n
    return [[f(i + j + off) for j in range(m)] for i in range(n)]

@lru_cache(maxsize=None)
def Hdata(k, n):
    """h, T for H^{(k)}_n."""
    if n == 0:
        return (1, 0)
    A = hank(s3, k, n)
    h = det(A)
    T = det([[a + 1 for a in r] for r in A]) - h
    return (h, T)

def h(k, n): return Hdata(k, n)[0]
def T(k, n): return Hdata(k, n)[1]

@lru_cache(maxsize=None)
def gam(k, n):
    """gamma^{(k)}_n = det[H^{(k)}_{(n+1) x n} | 1]."""
    A = hank(s3, k, n + 1, n)
    return det([r + [1] for r in A])

@lru_cache(maxsize=None)
def Wdata(t, n):
    """D, S for W^{(t)}_n = [w(i+j+t+1)]."""
    if n == 0:
        return (1, 0)
    A = hank(w, t + 1, n)
    D = det(A)
    S = det([[a + 1 for a in r] for r in A]) - D
    return (D, S)

def D(t, n): return Wdata(t, n)[0]
def S(t, n): return Wdata(t, n)[1]

@lru_cache(maxsize=None)
def G(t, n):
    A = hank(w, t + 1, n + 1, n)
    return det([r + [1] for r in A])

def sig(t, n):
    d = D(t, n)
    return Fr(S(t, n), d)

def theta(k, n):
    return Fr(h(k, n), T(k, n))

def P(kH, tW, q, mu, x):
    """P^{(kH,mu)}_q(x) for (H^{(kH)}, W^{(tW)}) per Lemma red8 pattern."""
    x = Fr(x)
    Dq, Dq1 = D(tW, q), D(tW, q + 1)
    Sq, Sq1 = S(tW, q), S(tW, q + 1)
    return (Dq * h(kH, q + 1) + C * Dq1 * h(kH, q)
            + ((x + 2 * mu - 3) * Dq - Fr(mu * mu, C) * Sq) * T(kH, q + 1)
            + C * ((x + 2 * mu - 3) * Dq1 - Fr(mu * mu, C) * Sq1) * T(kH, q)
            - 2 * mu * G(tW, q) * gam(kH, q))

def Phi(kH, tW, q):
    return D(tW, q) * T(kH, q + 1) + C * D(tW, q + 1) * T(kH, q)

# the set D (digits 0,2 in base 3)
def inD(m):
    if m < 0: return False
    while m:
        if m % 3 == 1: return False
        m //= 3
    return True

def is_pow2_signed(fr):
    fr = Fr(fr)
    if fr == 0: return False
    a, b = abs(fr.numerator), fr.denominator
    return (a & (a - 1)) == 0 and (b & (b - 1)) == 0
