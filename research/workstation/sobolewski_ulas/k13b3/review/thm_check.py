# Check Theorem thirteen: det H^(k)_n != 0 iff D meets [n-2, n+k], k=13,14,15.
import sys
from base import s3, inD, detmod
P = [2**61 - 1, 1000000007, 998244353]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 400
bad = []
for k in (13, 14, 15):
    f = lambda x, k=k: s3(x + k)
    zeros = []
    for n in range(1, N + 1):
        pred = any(inD(e) for e in range(n - 2, n + k + 1))
        nz = detmod(f, n, P[0]) != 0
        if not nz:
            nz = any(detmod(f, n, p) != 0 for p in P[1:])
        if not nz: zeros.append(n)
        if nz != pred:
            bad.append((k, n, nz, pred))
    print("k=%d n<=%d zeros:" % (k, N), zeros[:60], "... count", len(zeros), flush=True)
print("mismatches:", bad)
