"""Theorem sixseven: det H^(k)_n != 0 iff some element of D lies in [n-2,n+k]; corank = distance."""
import sys
from common import *

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
RMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 120
for k in (6, 7):
    good = [n for n in range(0, NMAX + 1) if n == 0 or any(inD(m) for m in range(n - 2, n + k + 1))]
    bad = 0
    nz = []
    for n in range(1, NMAX + 1):
        d = h(k, n)
        pred = n in good
        if (d != 0) != pred:
            bad += 1
            print("MISMATCH det", k, n, d, pred)
        if d != 0:
            nz.append(n)
    # corank
    for n in range(1, RMAX + 1):
        dist = min(abs(n - g) for g in good)
        cr = n - rank(Hm(k, n))
        if cr != dist:
            bad += 1
            print("MISMATCH corank", k, n, cr, dist)
    # list nonsingular orders compactly
    runs = []
    for n in [0] + nz:
        if runs and runs[-1][1] == n - 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    print("k=%d nonsingular runs up to %d:" % (k, NMAX), runs, "mismatches:", bad)
print("det H7_1 =", h(7, 1), " det H7_2 =", h(7, 2))
