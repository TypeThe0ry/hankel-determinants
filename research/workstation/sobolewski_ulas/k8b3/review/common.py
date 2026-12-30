"""Independent definitions for the k=8,9 (b=3) review. Built from scratch."""
from flint import fmpz_mat, fmpq
from functools import lru_cache

def s3(m):
    s = 0
    while m:
        s += m % 3; m //= 3
    return s

def nu3(m):
    v = 0
    while m % 3 == 0:
        m //= 3; v += 1
    return v

def w(m):
    return 1 + nu3(m)

def inD(m):
    if m < 0: return False
    while m:
        if m % 3 == 1: return False
        m //= 3
    return True

def inG(m, l):
    r = m % 3**l
    return 3**(l-1) + 2 <= r <= 3**l - 3**(l-1) - 1

def rule_singular(n, k):
    """Conjecture rule: det H^(k)_n = 0 iff exists l with n, n+k in G_l."""
    l = 1
    while 3**(l-1) + 2 <= n + k:
        if inG(n, l) and inG(n + k, l):
            return True
        l += 1
    return False

def det_of(f, rows, cols=None, border=False):
    """det of [f(i,j)]_{i<rows, j<cols} (| 1 if border)."""
    if cols is None: cols = rows
    if border:
        assert rows == cols + 1
        M = fmpz_mat(rows, rows, [f(i, j) if j < cols else 1 for i in range(rows) for j in range(rows)])
    else:
        assert rows == cols
        if rows == 0: return 1
        M = fmpz_mat(rows, rows, [f(i, j) for i in range(rows) for j in range(rows)])
    return int(M.det())

def H(k):
    return lambda i, j: s3(i + j + k)

def Wt(t):
    return lambda i, j: w(i + j + t + 1)

class Fam:
    """det, 1^T adj 1, bordered det of a Hankel family f."""
    def __init__(self, f):
        self.f = f
        self._d = {}; self._T = {}; self._g = {}
    def det(self, n):
        if n not in self._d: self._d[n] = det_of(self.f, n)
        return self._d[n]
    def T(self, n):  # 1^T adj 1 = det(A+U) - det(A)
        if n == 0: return 0
        if n not in self._T:
            g = self.f
            self._T[n] = det_of(lambda i, j: g(i, j) + 1, n) - self.det(n)
        return self._T[n]
    def bord(self, n):  # det[A_{(n+1)xn} | 1]
        if n not in self._g: self._g[n] = det_of(self.f, n + 1, n, border=True)
        return self._g[n]
    def ratio(self, n):  # T/det  (sigma or 1/theta)
        return fmpq(self.T(n), self.det(n))
