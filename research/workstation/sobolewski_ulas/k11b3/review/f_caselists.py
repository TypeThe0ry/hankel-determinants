"""Case lists for k=11, 12 (pure combinatorics with the zero-set criteria of the cited lemmas):
for every n <= NMAX with D meeting [n-2, n+k], check that the hypotheses used in the text hold."""
import sys
from common import inD, meets
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
def DuD1(u): return inD(u) or inD(u + 1)
errs = []
for n in range(1, NMAX + 1):
    if not meets(n - 2, n + 11):
        continue
    q, rho = divmod(n, 3)
    if rho == 0:
        p = q
        if not (meets(p-1, p+4) and meets(p-1, p+3) and meets(p-2, p+4)):  # D4_p, D3_p, fourthm fallback
            errs.append(('11:3p', n))
    elif rho == 2:
        if not (meets(q-1, q+4) and meets(q, q+4) and meets(q-1, q+5)):  # D4_q, D3_{q+1}, fallback at m=q+1
            errs.append(('11:3q+2', n))
    else:
        if not meets(q-1, q+4):
            errs.append(('11:3q+1 D4', n))
        u, rp = divmod(q, 3)
        main = DuD1(u)
        deg1 = rp == 0 and inD(u-1) and not DuD1(u)
        deg2 = rp == 2 and inD(u+2) and not (inD(u) or inD(u+1) or inD(u-1))
        if rp == 1 and not main:
            errs.append(('11:rho1 u', n))
        if not (main or deg1 or deg2):
            errs.append(('11:3q+1 case', n))
        if deg1 and not inD(3*u - 1):   # h4_{3u+1} != 0 via (3u+1)-2 in D
            errs.append(('deg1', n))
        if deg2 and not inD(3*u + 6):
            errs.append(('deg2', n))
# k = 12 combinatorial equivalence
for n in range(1, NMAX + 1):
    p, rho = divmod(n, 3)
    lhs = meets(n - 2, n + 12)
    if rho in (0, 1):
        rhs = meets(p - 1, p + 4)
    else:
        q, vr = divmod(p, 3)
        rhs = DuD1(q) or (vr == 2 and inD(q + 2))
    if lhs != rhs:
        errs.append(('12', n))
print(f"n<={NMAX}: errors {errs[:20]} (total {len(errs)})")
