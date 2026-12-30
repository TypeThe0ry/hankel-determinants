"""Independent base quantities for the k=10, b=3 review. Definitions only."""
from functools import lru_cache
from flint import fmpz_mat, fmpq

B = 3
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

def inD(m):
    if m < 0: return False
    while m:
        if m % 3 == 1: return False
        m //= 3
    return True

def det_of(f, rows, cols, border=False):
    """det of [f(i+j)]_{i<rows,j<cols} (optionally with a column of ones appended)."""
    if rows == 0: return 1
    M = fmpz_mat(rows, rows)
    for i in range(rows):
        for j in range(cols):
            M[i, j] = f(i + j)
        if border:
            M[i, cols] = 1
    return int(M.det())

def detU(f, n, add=0):
    """det([f(i+j)] + add*U) of order n"""
    if n == 0: return 1
    M = fmpz_mat(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = f(i + j) + add
    return int(M.det())

class Fam:
    """Hankel family A_n=[f(i+j)]: det h_n, T_n=1^T adj 1, gamma_n=det[A_{(n+1)xn}|1]."""
    def __init__(self, f):
        self.f = f
        self._h = {}; self._T = {}; self._g = {}
    def h(self, n):
        if n not in self._h: self._h[n] = detU(self.f, n)
        return self._h[n]
    def T(self, n):
        if n not in self._T:
            self._T[n] = 0 if n == 0 else detU(self.f, n, 1) - self.h(n)
        return self._T[n]
    def gam(self, n):
        if n not in self._g: self._g[n] = det_of(self.f, n + 1, n, border=True)
        return self._g[n]
    def sig(self, n):
        return fmpq(self.T(n), self.h(n))
    def th(self, n):
        return fmpq(self.h(n), self.T(n))

def Hk(k):
    return Fam(lambda m, k=k: s3(m + k))

def Wt(t):
    return Fam(lambda m, t=t: w(m + t + 1))

H1 = Hk(1); H2 = Hk(2); H3 = Hk(3); H4 = Hk(4); H10 = Hk(10)
W0 = Wt(0); W1 = Wt(1); W3 = Wt(3)
