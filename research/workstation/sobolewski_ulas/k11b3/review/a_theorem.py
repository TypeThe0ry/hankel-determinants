"""Check Theorem eleventwelve: det H^(k)_n != 0 iff D meets [n-2, n+k], k=11,12.
Determinants modulo two large primes (nonzero mod p proves nonzero).
Also checks the Conjecture-rule form (n, n+k in some G_l) for consistency."""
import sys, time
import flint
from common import s3, meets

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 500
PR = [2**61 - 1, 1000000007]


def inG(m, l):
    r = m % 3**l
    return 3**(l - 1) + 2 <= r <= 3**l - 3**(l - 1) - 1


def rule_singular(n, k):
    l = 1
    while 3**(l - 1) <= n + k + 5:
        if inG(n, l) and inG(n + k, l):
            return True
        l += 1
    return False


t0 = time.time()
bad = []
for k in (11, 12):
    nz_count = 0
    for n in range(1, NMAX + 1):
        M = [[s3(i + j + k) for j in range(n)] for i in range(n)]
        dets = [int(flint.nmod_mat(M, p).det()) for p in PR]
        nonzero = any(d != 0 for d in dets)
        pred = meets(n - 2, n + k)
        if nonzero != pred:
            bad.append((k, n, dets, pred))
        if pred == rule_singular(n, k):
            bad.append(('rule-mismatch', k, n))
        nz_count += nonzero
    print(f"k={k}: n=1..{NMAX}, nonsingular count {nz_count}", flush=True)
    sing = [n for n in range(1, 120) if not meets(n - 2, n + k)]
    print(f"  singular orders below 120: {sing}")
print("mismatches:", bad)
print(f"time {time.time()-t0:.1f}s")
