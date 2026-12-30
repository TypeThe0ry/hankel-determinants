"""Theorem smallk at larger n: det H^(k)_n mod two 62-bit primes vs. the predicted
zero set (n,n+k in G_l).  Nonzero mod p proves nonzero; predicted zeros are
proved by Theorem zerohalf, here only confirmed mod p."""
import sys, time
from flint import nmod_mat
P1, P2 = (1 << 61) - 1, 4611686018427387847

def run(b, NMAX):
    def s(x):
        t = 0
        while x:
            t += x % b; x //= b
        return t
    sv = [s(x) for x in range(2 * NMAX + b + 2)]
    def rule_zero(n, k):
        l = 1
        while b ** (l - 1) <= n + k + 1:
            lo, hi = b ** (l - 1) + 2, b ** l - b ** (l - 1) - 1
            if lo <= n % b ** l <= hi and lo <= (n + k) % b ** l <= hi: return True
            l += 1
        return False
    bad = 0; nz = 0; z = 0
    for k in range(3, b):
        for n in range(1, NMAX):
            ent = [sv[i + j + k] for i in range(n) for j in range(n)]
            d1 = nmod_mat(n, n, ent, P1).det()
            zero = (int(d1) == 0) and (int(nmod_mat(n, n, ent, P2).det()) == 0)
            pred = rule_zero(n, k)
            if zero != pred:
                bad += 1; print('MISMATCH b=%d k=%d n=%d zero=%s pred=%s' % (b, k, n, zero, pred))
            if zero: z += 1
            else: nz += 1
    return bad, nz, z

if __name__ == '__main__':
    t0 = time.time()
    for b, N in [(4, 330), (5, 320), (6, 260), (7, 240), (8, 200), (11, 160)]:
        bad, nz, z = run(b, N)
        print('b=%d k=3..%d n<%d: mismatches %d, nonzero %d, zero %d (%.0fs)' % (b, b - 1, N, bad, nz, z, time.time() - t0))
        sys.stdout.flush()
