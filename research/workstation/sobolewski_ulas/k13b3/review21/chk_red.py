import sys, time
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/k13b3/review21')
from base import *

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 60
bad = []; cnt = {}
def chk(name, cond, info=''):
    cnt[name] = cnt.get(name, 0) + 1
    if not cond:
        bad.append((name, info)); print('FAIL', name, info, flush=True)

def hk(k, n):
    return h(k, n)

t0 = time.time()
for n in range(1, NMAX + 1):
    q, r = divmod(n, 3)
    # k=16
    H = hk(16, n)
    if r == 0 and D(5, q):
        f = D(5, q)**2 * (h(6, q) + (2 - Fr(3, 2)*sig(5, q)) * T(6, q))
        chk('k16 3q', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    if r == 1 and D(5, q):
        f = D(5, q) * P(6, 5, q, 2, 1 + sig(5, q)/2)
        chk('k16 3q+1', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    if r == 2 and D(5, q+1):
        f = D(5, q+1) * P(6, 5, q, 2, 1 + sig(5, q+1)/2)
        chk('k16 3q+2', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    # k=17
    H = hk(17, n)
    if r == 0 and D(6, q) and D(5, q):
        lam = 1 + (sig(6, q) - sig(5, q))/2
        f = D(6, q) * D(5, q) * (h(6, q) + lam * T(6, q))
        chk('k17 3p', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    if r == 2 and D(6, q) and D(5, q+1):
        lam = 1 + (sig(6, q) - sig(5, q+1))/2
        f = D(6, q) * D(5, q+1) * (h(6, q+1) + lam * T(6, q+1))
        chk('k17 3q+2', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    if r == 1 and D(6, q):
        f = D(6, q) * P(6, 5, q, 1, 2 + sig(6, q)/2)
        chk('k17 3q+1', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    # k=18
    H = hk(18, n)
    if r in (0, 1):
        f = D(6, q)**2 * h(6, q + r) + Fr(3, 2) * D(6, q) * S(6, q) * T(6, q + r)
    else:
        f = T(6, q + 1) * G(6, q)**2
    chk('k18', (H == 0 and f == 0) or (f != 0 and is_pow2_signed(Fr(H) / f)), (n, H, f))
    if n % 10 == 0:
        print('n', n, len(bad), round(time.time()-t0, 1), flush=True)
print('counts', cnt)
print('TOTAL FAILS', len(bad))
for b in bad[:40]: print(b)
