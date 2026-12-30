#!/usr/bin/env python3
"""Independent check of the finite-range constants of the paper, by brute force.

Evaluates rho(n) from its definition (equation (rho) of the paper) at EVERY n with
131072 < n < 2^19, with numpy integer arrays, and reports
  - min rho_shift(n)/n, where rho_shift uses only tau = e-1        (paper: 80560/131135 at n=131135)
  - sup 2n/max(131072, rho(n)) - 1, using both tau                  (paper: 143098/65541 at n=208639)
It shares no code with constants.py.
Usage: constants_check.py
"""
from fractions import Fraction
import numpy as np

BASE = 131072
TEMPLATES = [(16, 4), (32, 6), (64, 9), (128, 14), (256, 21), (512, 30),
             (1024, 43), (2048, 62), (4096, 88), (8192, 126), (16384, 179)]
LO, HI = BASE + 1, (1 << 19) - 1


def ceil_div(x, y):
    return -((-x) // y)


n = np.arange(LO, HI + 1, dtype=np.int64)
rho_all = np.zeros_like(n)
rho_shift = np.zeros_like(n)
for b, e in TEMPLATES:
    L = (e + 1) * (e + 2) // 2
    re = e * (e + 1) // 2
    s = 1
    while b * s <= HI:
        B = b * s
        A = (L - 1) * (e - 1) + 2 * e * (s - 1)
        G = L * (e - 1) + 2 * e * (s - 1)
        U = ceil_div(A, s)
        H = 1 + ceil_div(G, s)
        taus = [0] + ([e - 1] if s >= e else [])
        for tau in taus:
            Hp = H - tau
            over = max(Hp + U + 1, e)
            q = n // B - over
            ok = (q > 0) & (q + Hp <= BASE)
            val = np.where(ok, re * s * q, 0)
            rho_all = np.maximum(rho_all, val)
            if tau == e - 1 and tau > 0:
                rho_shift = np.maximum(rho_shift, val)
        s *= 2

# minimum of rho_shift(n)/n, exact
i = min(range(len(n)), key=lambda j: Fraction(int(rho_shift[j]), int(n[j])))
fmin = Fraction(int(rho_shift[i]), int(n[i]))
print("ratio check: min rho_shift/n = %s = %.6f at n = %d, rho = %d" % (fmin, float(fmin), n[i], rho_shift[i]))

den = np.maximum(BASE, rho_all)
# compare 2n/den exactly via cross-multiplication on the candidates with the largest float value
f = 2 * n / den
cand = np.argsort(-f)[:50]
j = max(cand, key=lambda j: Fraction(2 * int(n[j]), int(den[j])))
sup = Fraction(2 * int(n[j]), int(den[j])) - 1
print("allorders check: sup 2n/max(BASE,rho)-1 = %s = %.6f at n = %d, bound %d" % (sup, float(sup), n[j], den[j]))


# ---- dyadic blocks [2^m, 2^(m+1)): best single option per block, exact worst case in the block ----
def options():
    for b, e in TEMPLATES:
        L = (e + 1) * (e + 2) // 2
        re = e * (e + 1) // 2
        for l in range(0, 100):
            s = 1 << l
            A = (L - 1) * (e - 1) + 2 * e * (s - 1)
            G = L * (e - 1) + 2 * e * (s - 1)
            U, H = ceil_div(A, s), 1 + ceil_div(G, s)
            for tau in [0] + ([e - 1] if s >= e else []):
                Hp = H - tau
                yield b * s, re * s, max(Hp + U + 1, e), Hp, (b, e, s, tau)


OPTS = list(options())


def block_ratio(m):
    """max over options of min over n in the block of r_e s q / n (q = floor(n/B) - over)."""
    lo, hi = 1 << m, (1 << (m + 1)) - 1
    best = (Fraction(0), None)
    for B, rs, over, Hp, tag in OPTS:
        Qlo, Qhi = lo // B, hi // B
        if Qlo - over <= 0 or Qhi - over + Hp > BASE:
            continue
        # q/n on a step Q is smallest at its right end; over >= 1 makes (Q-over)/((Q+1)B-1) increasing in Q
        worst = Fraction(rs * (Qlo - over), min((Qlo + 1) * B - 1, hi))
        if worst > best[0]:
            best = (worst, tag)
    return best


tail = max(2 / block_ratio(m)[0] - 1 for m in range(19, 91))
print("tail check: max over m=19..90 of 2/(block ratio) - 1 = %.5f" % float(tail))
lg = min((block_ratio(m)[0], m) for m in range(48, 109))
print("large check: min over m=48..108 of block ratio = %.5f at m=%d, gap %.5f" % (float(lg[0]), lg[1], float(2 / lg[0] - 1)))
