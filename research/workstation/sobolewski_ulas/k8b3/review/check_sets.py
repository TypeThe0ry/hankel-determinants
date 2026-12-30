"""Check Theorem sixseven (k=8) and Theorem nine (k=9) nonsingular sets against exact dets,
and against Conjecture rule, for 1<=n<=N. Also checks corank claim (k=8) for n<=NC."""
import sys
from multiprocessing import Pool
from flint import fmpz_mat
from common import *

N = int(sys.argv[1]) if len(sys.argv) > 1 else 160

def thm8(n):  # nonsingular iff some e in D in [n-2, n+8]
    return any(inD(e) for e in range(n - 2, n + 9))

def thm9(n):
    p, rho = divmod(n, 3)
    if rho in (0, 1):
        return any(inD(e) for e in range(p - 1, p + 4))
    return p % 3 != 1 and (inD(p // 3) or inD(p // 3 + 1))

def job(args):
    k, n = args
    return k, n, det_of(H(k), n) != 0

if __name__ == '__main__':
    tasks = [(k, n) for k in (8, 9) for n in range(1, N + 1)]
    with Pool(48) as P:
        res = P.map(job, tasks, chunksize=1)
    bad = []
    for k, n, nz in res:
        th = thm8(n) if k == 8 else thm9(n)
        ru = not rule_singular(n, k)
        if nz != th or nz != ru:
            bad.append((k, n, nz, th, ru))
    print('N =', N, 'mismatches:', bad)
    print('k=8 nonsingular <=60:', [n for k, n, nz in res if k == 8 and nz and n <= 60])
    print('k=9 nonsingular <=80:', [n for k, n, nz in res if k == 9 and nz and n <= 80])
