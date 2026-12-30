"""det H^(10)_n != 0  iff  one of n-2..n+10 lies in D, and iff not (n, n+10 in G_l), 1<=n<=N."""
import sys
from base import s3, inD, detU
N = int(sys.argv[1]) if len(sys.argv) > 1 else 400
def inG(m, l):
    r = m % 3**l
    return 3**(l-1) + 2 <= r <= 3**l - 3**(l-1) - 1
bad = 0
for n in range(1, N+1):
    nz = detU(lambda m: s3(m+10), n) != 0
    rule = any(inD(m) for m in range(n-2, n+11))
    conj = not any(inG(n, l) and inG(n+10, l) for l in range(1, 12))
    if nz != rule or rule != conj:
        bad += 1; print("MISMATCH", n, nz, rule, conj)
print("N =", N, "mismatches:", bad)
