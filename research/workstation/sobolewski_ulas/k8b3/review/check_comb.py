"""Purely combinatorial checks (no determinants), n < NMAX:
 - Theorem nine's set == complement of {n : n,n+9 in G_l};
 - k=8: 'some e in D in [n-2,n+8]' == not rule_singular(n,8);
 - the case lists of the k=8 proof (needed p/q and u classes) and of Theorem nine case (1)-(3)."""
from common import inD, rule_singular, inG
NMAX = 300000
Dset = set(m for m in range(NMAX + 20) if inD(m))
def D(m): return m in Dset

def thm9(n):
    p, rho = divmod(n, 3)
    if rho in (0, 1):
        return any(D(e) for e in range(p - 1, p + 4))
    return p % 3 != 1 and (D(p // 3) or D(p // 3 + 1))

bad9 = bad8 = badcase = 0
for n in range(1, NMAX):
    r9 = not rule_singular(n, 9)
    if thm9(n) != r9: bad9 += 1
    win8 = any(D(e) for e in range(n - 2, n + 9))
    if win8 != (not rule_singular(n, 8)): bad8 += 1
    if win8:  # k=8 proof case lists
        q, rho = divmod(n, 3)
        if rho == 0:
            ok = D(q) or D(q + 1) or D(q - 1) or D(q + 2)
        elif rho == 2:
            ok = D(q) or D(q + 1) or D(q + 2) or D(q + 3)
        else:
            u, rr = divmod(q, 3)
            ok = (D(q) or D(q - 1) or D(q + 1) or D(q + 2) or D(q + 3))
            if rr in (1, 2): ok = ok and (D(u) or D(u + 1))
            else: ok = ok and (D(u) or D(u - 1) or D(u + 1))
        # D3 window for the relevant D3 index, D2 window
        if not ok: badcase += 1
print('bad9', bad9, 'bad8', bad8, 'badcase', badcase)
