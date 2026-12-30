"""Theorem fivethree: nonsingularity and corank of H^(5)_n (b=3) via ranks mod primes."""
import sys, flint
from common import sdig, inD
NMAX = int(sys.argv[1]); P = [2**61 - 1, 1000000007]
ns = [n for n in range(0, NMAX + 60) if n == 0 or any(inD(m, 3) for m in range(n - 2, n + 6))]
bad = 0
for n in range(1, NMAX + 1):
    pred = min(abs(n - m) for m in ns)
    rk = []
    for p in P:
        M = flint.nmod_mat(n, n, [sdig(i + j + 5, 3) % p for i in range(n) for j in range(n)], p)
        rk.append(M.rank())
    cor = n - max(rk)
    ok = (cor == pred)
    if not ok: bad += 1
    if not ok or n % 50 == 0 or pred == 0 and (n - 1 not in ns or n + 1 not in ns):
        print(n, 'pred corank', pred, 'ranks', rk, 'OK' if ok else 'MISMATCH'); sys.stdout.flush()
print('NMAX', NMAX, 'mismatches', bad)
