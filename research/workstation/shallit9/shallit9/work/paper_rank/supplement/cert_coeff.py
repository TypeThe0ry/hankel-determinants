#!/usr/bin/env python3
"""Template certificate, coefficient method.

Usage: cert_coeff.py b e t0
Checks whether the L=(e+1)(e+2)/2 monomials D^a N^c M^d (a+c+d=e) built from the
tile polynomials of sigma^j (b=2^j) are linearly independent in F_p[x]/(x^b - t0),
p = 2^61-1.  Full rank at one specialisation t0 implies independence over Q(x^b).
Prints "b e t0 L rank ok|DEFICIENT".
"""
import sys
from flint import nmod_poly, nmod_mat
P = (1 << 61) - 1
def sig(w):
    m = {1: [1, 2], 2: [2, 3], 3: [1, 4], 4: [3, 2]}
    return [c for y in w for c in m[y]]
def run(b, e, t0):
    j = b.bit_length() - 1
    assert 1 << j == b
    tiles = {}
    for i in (1, 2, 3, 4):
        w = [i]
        for _ in range(j):
            w = sig(w)
        tiles[i] = w
    def g(i):  # first letter at exponent b-1
        return nmod_poly(list(reversed(tiles[i])), P)
    g1, g2, g3, g4 = g(1), g(2), g(3), g(4)
    D = g2 - g1; N = g3 - g1 - 2 * D; M = g4 - g1 - 3 * D
    mod = nmod_poly([(P - t0) % P] + [0] * (b - 1) + [1], P)
    D, N, M = D % mod, N % mod, M % mod
    layer = {(0, 0, 0): nmod_poly([1], P)}
    for _ in range(e):
        new = {}
        for (a, c, d), f in layer.items():
            for h, key in ((D, (a + 1, c, d)), (N, (a, c + 1, d)), (M, (a, c, d + 1))):
                if key not in new:
                    new[key] = (f * h) % mod
        layer = new
    L = len(layer)
    rows = []
    for key in sorted(layer):
        co = [int(x) for x in layer[key].coeffs()] + [0] * b
        rows.extend(co[:b])
    return L, nmod_mat(L, b, rows, P).rank()
if __name__ == "__main__":
    b, e, t0 = map(int, sys.argv[1:4])
    L, r = run(b, e, t0)
    print(b, e, t0, "L", L, "rank", r, "ok" if r == L else "DEFICIENT", flush=True)
