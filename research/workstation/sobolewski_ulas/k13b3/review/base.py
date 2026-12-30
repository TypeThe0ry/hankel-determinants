# Independent referee computations: basic exact quantities (b=3, c=2).
from flint import fmpz_mat, fmpq, fmpz, nmod_mat
from functools import lru_cache

c = 2

def s3(x):
    s = 0
    while x:
        s += x % 3; x //= 3
    return s

def nu3(x):
    v = 0
    while x % 3 == 0:
        x //= 3; v += 1
    return v

def w(x):
    return 1 + nu3(x)

def inD(n):
    if n < 0: return False
    while n:
        if n % 3 == 1: return False
        n //= 3
    return True

def det_of(f, n):
    if n == 0: return fmpz(1)
    return fmpz_mat([[f(i + j) for j in range(n)] for i in range(n)]).det()

def T_of(f, n):
    # 1^T adj(X) 1 = det(X+J) - det(X)
    if n == 0: return fmpz(0)
    return fmpz_mat([[f(i + j) + 1 for j in range(n)] for i in range(n)]).det() - det_of(f, n)

def bord_of(f, n):
    # det [ X_{(n+1) x n} | 1 ]
    return fmpz_mat([[f(i + j) for j in range(n)] + [1] for i in range(n + 1)]).det()

class Fam:
    """Hankel family X_n=[f(i+j)]: det, T (=1^T adj 1), bordered."""
    def __init__(self, f):
        self.f = f
        self._d = {}; self._t = {}; self._g = {}
    def d(self, n):
        if n not in self._d: self._d[n] = det_of(self.f, n)
        return self._d[n]
    def t(self, n):
        if n not in self._t: self._t[n] = T_of(self.f, n)
        return self._t[n]
    def g(self, n):
        if n not in self._g: self._g[n] = bord_of(self.f, n)
        return self._g[n]
    def ratio(self, n):  # d/t  (theta for H) ; for W families sigma = t/d
        return fmpq(self.d(n)) / self.t(n)
    def sig(self, n):
        return fmpq(self.t(n)) / self.d(n)

def H(k): return Fam(lambda x, k=k: s3(x + k))
def W(t): return Fam(lambda x, t=t: w(x + t + 1))

def detmod(f, n, p):
    if n == 0: return 1
    return int(nmod_mat([[f(i + j) % p for j in range(n)] for i in range(n)], p).det())
