import sys, time
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/k13b3/review21')
from base import s3, inD
import flint

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 450
PR = [2305843009213693951, 4611686018427387847, 9223372036854775783]  # 2^61-1, 2^62-57, 2^63-25

def pred1617(n, k):
    return any(inD(m) for m in range(n - 2, n + k + 1))

def pred18(n):
    p, r = divmod(n, 3)
    if r in (0, 1):
        return any(inD(m) for m in range(p - 1, p + 7))
    q, vr = divmod(p, 3)
    return vr != 1 and (inD(q) or inD(q + 1) or inD(q + 2))

def Gl(m, l):
    r = m % 3**l
    return 3**(l-1) + 2 <= r <= 3**l - 3**(l-1) - 1

def conj(n, k):
    # predicted nonzero iff no l with n, n+k in G_l
    L = 1
    while 3**(L-1) <= n + k + 3: L += 1
    return not any(Gl(n, l) and Gl(n + k, l) for l in range(1, L + 1))

t0 = time.time()
mism = []
seq = [s3(i) for i in range(2 * NMAX + 40)]
for k in (16, 17, 18):
    for n in range(1, NMAX + 1):
        rows = [[seq[i + j + k] for j in range(n)] for i in range(n)]
        nz = [int(flint.nmod_mat(rows, p).det()) != 0 for p in PR]
        pr = pred18(n) if k == 18 else pred1617(n, k)
        cj = conj(n, k)
        if pr != cj:
            mism.append(('pred vs conj', k, n, pr, cj))
        if pr and not any(nz):
            mism.append(('predicted nonzero, zero mod all p', k, n))
        if pr and not all(nz):
            print('note: zero mod some prime', k, n, nz, flush=True)
        if not pr and any(nz):
            mism.append(('predicted zero, nonzero mod some p', k, n, nz))
        if n % 50 == 0:
            print('k', k, 'n', n, 'mismatches', len(mism), round(time.time() - t0, 1), flush=True)
print('MISMATCHES', len(mism))
for m in mism[:40]: print(m)
