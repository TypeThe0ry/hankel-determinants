"""Independent definitions for the referee check of Section 12 (b=3, k=6,7)."""
from functools import lru_cache
from fractions import Fraction as Fr
import flint

B = 3
C = 2


def s3(m):
    s = 0
    while m:
        s += m % 3
        m //= 3
    return s


def nu(m):
    assert m >= 1
    v = 0
    while m % 3 == 0:
        m //= 3
        v += 1
    return v


def w(m):
    return 1 + nu(m)


def inD(m):
    if m < 0:
        return False
    while m:
        if m % 3 == 1:
            return False
        m //= 3
    return True


def mat(rows, cols, f):
    return flint.fmpz_mat([[f(i, j) for j in range(cols)] for i in range(rows)])


def det(M):
    if M.nrows() == 0:
        return 0 + 1
    return int(M.det())


# ---- Hankel matrices of s_3(m+k) and shifted valuations w(m+t+1)
def Hm(k, r, c=None):
    c = r if c is None else c
    return mat(r, c, lambda i, j: s3(i + j + k))


def Wm(t, r, c=None):  # W^{(t)}: [w(i+j+t+1)]; t=0 is W
    c = r if c is None else c
    return mat(r, c, lambda i, j: w(i + j + t + 1))


def plusU(M, a=1):
    n = M.nrows()
    return flint.fmpz_mat([[int(M[i, j]) + a for j in range(n)] for i in range(n)])


@lru_cache(None)
def h(k, n):
    return det(Hm(k, n))


@lru_cache(None)
def T(k, n):  # 1^T adj(H) 1 = det(H+U)-det(H)
    if n == 0:
        return 0
    return det(plusU(Hm(k, n))) - h(k, n)


@lru_cache(None)
def gam(k, n):  # det[H_{(n+1)xn} | 1]
    M = Hm(k, n + 1, n)
    A = flint.fmpz_mat([[int(M[i, j]) for j in range(n)] + [1] for i in range(n + 1)])
    return det(A)


@lru_cache(None)
def D(t, n):
    return det(Wm(t, n))


@lru_cache(None)
def S(t, n):
    if n == 0:
        return 0
    return det(plusU(Wm(t, n))) - D(t, n)


@lru_cache(None)
def G(t, n):
    M = Wm(t, n + 1, n)
    A = flint.fmpz_mat([[int(M[i, j]) for j in range(n)] + [1] for i in range(n + 1)])
    return det(A)


def sig(t, n):
    return Fr(S(t, n), D(t, n))


def th(k, n):
    return Fr(h(k, n), T(k, n))


def last_entry_inv_one(M):
    """last entry of M^{-1} 1 (exact)."""
    n = M.nrows()
    Q = flint.fmpq_mat(M)
    one = flint.fmpq_mat([[1] for _ in range(n)])
    x = Q.solve(one)
    v = x[n - 1, 0]
    return Fr(int(v.p), int(v.q))


def rank(M):
    return M.rank()
