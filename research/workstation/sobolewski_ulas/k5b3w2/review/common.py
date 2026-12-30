"""Referee's own helpers (independent of the author's checker).
Definitions straight from the note:
  s_b digit sum, nu_b valuation, w(x)=1+nu_b(x),
  W^{(t)}_{r x s} = [w(i+j+t+1)], H^{(k)}_n = [s_b(i+j+k)],
  D = det, S = 1^T adj 1 = det(A+U)-det(A), bordered G = det[A_{(n+1)xn} | 1].
"""
import flint
from fractions import Fraction as Fr
from functools import lru_cache

def sdig(n, b):
    s = 0
    while n:
        s += n % b; n //= b
    return s

def nu(n, b):
    k = 0
    while n % b == 0:
        n //= b; k += 1
    return k

def inD(n, b):
    if n < 0: return False
    while n:
        if n % b not in (0, b - 1): return False
        n //= b
    return True

def mat(f, r, s):
    return flint.fmpz_mat(r, s, [f(i, j) for i in range(r) for j in range(s)])

def det(M):
    if M.nrows() == 0: return 1
    return int(M.det())

def addU(M, c=1):
    r, s = M.nrows(), M.ncols()
    return flint.fmpz_mat(r, s, [int(M[i, j]) + c for i in range(r) for j in range(s)])

def DS(f, n):
    """(det A, 1^T adj(A) 1) for A=[f(i,j)]_{i,j<n}."""
    if n == 0: return 1, 0
    A = mat(f, n, n)
    d = det(A)
    return d, det(addU(A)) - d

def bord(f, n):
    """det[ [f(i,j)]_{i<=n, j<n} | 1 ]"""
    M = flint.fmpz_mat(n + 1, n + 1, [ (f(i, j) if j < n else 1) for i in range(n + 1) for j in range(n + 1)])
    return det(M)

class Seq:
    """all the sequences for base b up to order N"""
    def __init__(self, b, N, need=('W', 'W1', 'W2', 'H1', 'H2')):
        self.b = b; self.N = N
        w = lambda x: 1 + nu(x, b)
        self.fW = {t: (lambda t: (lambda i, j: w(i + j + t + 1)))(t) for t in range(0, b)}
        self.fH = {k: (lambda k: (lambda i, j: sdig(i + j + k, b)))(k) for k in range(0, 8)}
        self.D = {}; self.S = {}; self.G = {}
        for t in range(0, b):
            key = 'W%d' % t
            if t >= 3 and key not in need: continue
            self.D[key] = []; self.S[key] = []; self.G[key] = []
            for n in range(N + 2):
                d, s = DS(self.fW[t], n)
                self.D[key].append(d); self.S[key].append(s)
                self.G[key].append(bord(self.fW[t], n) if t <= 1 else None)
        for k in (1, 2):
            key = 'H%d' % k
            if key not in need: continue
            self.D[key] = []; self.S[key] = []; self.G[key] = []
            for n in range(N + 2):
                d, s = DS(self.fH[k], n)
                self.D[key].append(d); self.S[key].append(s)
                self.G[key].append(bord(self.fH[k], n))
