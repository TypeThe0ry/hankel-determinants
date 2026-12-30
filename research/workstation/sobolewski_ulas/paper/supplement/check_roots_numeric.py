# Non-rigorous illustration: largest |t| among roots of H(n,t), n <= NMAX (default 1024), versus (3+sqrt 5)/2.
import sys, numpy as np
from flint import fmpz_poly
from roots import numer
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
best = (0, 0)
for n in range(2, NMAX + 1):
    P, rs = numer(n)
    co = [int(c) for c in P.coeffs()]
    while co and co[0] == 0: co = co[1:]
    if len(co) < 2: continue
    m = max(abs(np.roots(co[::-1])))
    if m > best[0]: best = (m, n)
print('max |t| =', 2 * best[0], 'at n =', best[1], ';  (3+sqrt5)/2 =', (3 + 5**.5) / 2)
