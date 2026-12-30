"""Independent referee code (fresh). b=3, c=2.
W^{(t)}_{ij}=w(i+j+t+1), w(z)=1+nu_3(z); H^{(k)}_{ij}=s_3(i+j+k).
D=det W_n, S=1^T adj W_n 1 = det(W_n+U)-det(W_n), G=det[W_{(n+1)xn}|1],
h=det H_n, T=det(H_n+U)-det(H_n), gamma=det[H_{(n+1)xn}|1].
"""
from flint import fmpz_mat, nmod_mat

C = 2


def nu3(z):
    v = 0
    while z % 3 == 0:
        z //= 3
        v += 1
    return v


def w(z):
    return 1 + nu3(z)


def s3(z):
    s = 0
    while z:
        s += z % 3
        z //= 3
    return s


def _det(rows, mod):
    n = len(rows)
    if n == 0:
        return 1
    flat = [x for r in rows for x in r]
    if mod is None:
        return int(fmpz_mat(n, n, flat).det())
    return int(nmod_mat(n, n, flat, mod).det())


def quantities(f, n, mod=None):
    """f(z) gives entry at index sum z=i+j. returns (det, adjsum, bordered)."""
    A = [[f(i + j) for j in range(n)] for i in range(n)]
    d = _det(A, mod)
    d1 = _det([[x + 1 for x in r] for r in A], mod)
    S = d1 - d
    if mod is not None:
        S %= mod
    B = [[f(i + j) for j in range(n)] + [1] for i in range(n + 1)]
    g = _det(B, mod)
    return d, S, g


def Wq(t, n, mod=None):
    return quantities(lambda z: w(z + t + 1), n, mod)


def Hq(k, n, mod=None):
    return quantities(lambda z: s3(z + k), n, mod)


def inI(x, l, kind):
    L = 3 ** (l - 1)
    r = x % (3 ** l)
    if kind == 'D':
        return L + 1 <= r <= 2 * L - 1
    if kind == 'G':
        return L <= r <= 2 * L - 1
    if kind == 'T':
        return L + 1 <= r <= 2 * L
    raise ValueError


def pred(kind, n, t):
    if n <= 0:
        return False
    l = 1
    while 3 ** (l - 1) <= max(n, n + t) * 3 + 3:
        if inI(n, l, kind) and inI(n + t, l, kind):
            return True
        l += 1
    return False
