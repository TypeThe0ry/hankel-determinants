#!/usr/bin/env python3
"""Rank bound rho(n) of the paper and the constants derived from it.

Usage:
  constants.py allorders   -> sup of 2n/max(BASE,rho(n)) - 1 over BASE < n < 2^19 (exact)
  constants.py ratio       -> min of rho_shift(n)/n over BASE < n < 2^19 (shifted variant only, no BASE term)
  constants.py tail        -> rigorous upper bound for 2n/rho(n) - 1 on each block [2^m, 2^(m+1)), m = 19..90
  constants.py large M0 M1 -> rigorous lower bound for rho(n)/n on each block m = M0..M1
Options: --base N (default 131072), --templates 16:4,32:6,... (default: certified list up to 16384).
"""
import argparse
from fractions import Fraction
import numpy as np

DEFAULT_T = "16:4,32:6,64:9,128:14,256:21,512:30,1024:43,2048:62,4096:88,8192:126,16384:179"

def cdiv(x, y):
    return -(-x // y)

def options(templates, smax_log=80):
    """All admissible (B, r_t*s, over, H', shifted, b, e, s)."""
    out = []
    for b, e in templates:
        L = (e + 1) * (e + 2) // 2
        r = e * (e + 1) // 2
        assert L <= b
        for ls in range(smax_log):
            s = 1 << ls
            A = (L - 1) * (e - 1) + 2 * e * (s - 1)
            G = L * (e - 1) + 2 * e * (s - 1)
            U = cdiv(A, s)
            H = 1 + cdiv(G, s)
            for shifted in ([True, False] if s >= e else [False]):
                Hp = H - (e - 1) if shifted else H
                over = max(Hp + U + 1, e)
                out.append((b * s, r * s, over, Hp, shifted, b, e, s))
    return out

def rho_on(cand, opts, base):
    """rho(n) for an array of n (0 where no option applies)."""
    best = np.zeros(len(cand), dtype=object)
    best[:] = 0
    for B, rs, over, Hp, sh, b, e, s in opts:
        q = cand // B - over
        ok = (q > 0) & (q + Hp <= base)
        val = np.where(ok, rs * q, 0)
        best = np.where(val > best, val, best)
    return best

def step_ends(opts, base, hi):
    """rho is constant between consecutive n with n+1 a multiple of some B; the worst n of each piece is its right end."""
    cand = {hi - 1}
    for o in opts:
        B = o[0]
        if B < hi:
            cand.update(range(((base + 1) // B + 1) * B - 1, hi, B))
    return np.array(sorted(c for c in cand if c > base), dtype=object)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode")
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--base", type=int, default=131072)
    ap.add_argument("--templates", default=DEFAULT_T)
    a = ap.parse_args()
    T = [tuple(map(int, t.split(":"))) for t in a.templates.split(",")]
    base = a.base
    opts = options(T)
    if a.mode in ("allorders", "ratio"):
        hi = 1 << 19
        use = opts if a.mode == "allorders" else [o for o in opts if o[4]]
        cand = step_ends(use, base, hi)
        rho = rho_on(cand, use, base)
        if a.mode == "allorders":
            rk = np.array([max(base, int(x)) for x in rho], dtype=object)
            vals = [Fraction(2 * int(n), int(r)) - 1 for n, r in zip(cand, rk)]
            i = max(range(len(vals)), key=lambda t: vals[t])
            print("allorders: sup =", vals[i], "= %.6f" % float(vals[i]), "at n =", cand[i], "rank bound", rk[i])
        else:
            # rho/n is smallest at the right ends of the constancy pieces
            vals = [Fraction(int(r), int(n)) for n, r in zip(cand, rho)]
            i = min(range(len(vals)), key=lambda t: vals[t])
            print("ratio: min rho/n =", vals[i], "= %.6f" % float(vals[i]), "at n =", cand[i])
    elif a.mode == "tail":
        worst = Fraction(0); arg = None
        for m in range(19, 91):
            lo, hi = 1 << m, (1 << (m + 1)) - 1
            best = None
            for B, rs, over, Hp, sh, b, e, s in opts:
                Qlo, Qhi = lo // B, hi // B
                if Qlo - over <= 0 or Qhi - over + Hp > base or Qhi - Qlo > 5000:
                    continue
                mx = max(Fraction(2 * min((Q + 1) * B - 1, hi), rs * (Q - over)) - 1 for Q in range(Qlo, Qhi + 1))
                if best is None or mx < best[0]:
                    best = (mx, (b, e, s, sh))
            if best[0] > worst:
                worst, arg = best[0], (m, best[1])
        print("tail: max over blocks m=19..90 of the block bound = %.5f" % float(worst), "at", arg)
    elif a.mode == "large":
        m0, m1 = int(a.rest[0]), int(a.rest[1])
        overall = None
        for m in range(m0, m1 + 1):
            lo, hi = 1 << m, (1 << (m + 1)) - 1
            best = None
            for B, rs, over, Hp, sh, b, e, s in opts:
                Qlo, Qhi = lo // B, hi // B
                if Qlo - over <= 0 or Qhi - over + Hp > base:
                    continue
                # rs*(Q-over)/n is smallest at n = left end of the block or at n = (Q+1)B-1; it increases in Q
                mn = Fraction(rs * (Qlo - over), min((Qlo + 1) * B - 1, hi))
                if best is None or mn > best[0]:
                    best = (mn, (b, e, s))
            print("block m=%d: rho/n >= %.5f" % (m, float(best[0])), best[1])
            if overall is None or best[0] < overall[0]:
                overall = (best[0], m)
        print("large: min over blocks = %.5f at m=%d" % (float(overall[0]), overall[1]), " gap constant %.5f" % float(2 / overall[0] - 1))
    else:
        raise SystemExit(__doc__)

if __name__ == "__main__":
    main()
