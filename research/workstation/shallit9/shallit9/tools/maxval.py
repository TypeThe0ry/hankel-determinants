"""Largest p-adic valuation of exact H_n(k) over a region (lead for a p^e-adic, zero-free wall).
Usage: python3 maxval.py --nmax 24 --kmax 200 --p 2 3 5 7"""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from seq import prefix
from exact_check import bareiss_det, hankel
ap = argparse.ArgumentParser(); ap.add_argument("--nmax", type=int, default=20); ap.add_argument("--kmax", type=int, default=120)
ap.add_argument("--p", type=int, nargs="+", default=[2,3,5,7]); args = ap.parse_args()
a = prefix(args.kmax + 2*args.nmax + 2)
best = {p: (0, None) for p in args.p}; zeros = 0
per_n = {p: [] for p in args.p}
for n in range(1, args.nmax+1):
    rowmax = {p: 0 for p in args.p}
    for k in range(args.kmax+1):
        d = bareiss_det(hankel(a, n, k))
        if d == 0: zeros += 1; continue
        for p in args.p:
            c, x = 0, d
            while x % p == 0: x //= p; c += 1
            rowmax[p] = max(rowmax[p], c)
            if c > best[p][0]: best[p] = (c, (n, k))
    for p in args.p: per_n[p].append(rowmax[p])
print(f"region 1<=n<={args.nmax}, 0<=k<={args.kmax}; exact zeros: {zeros}")
for p in args.p:
    print(f"p={p}: max v_p = {best[p][0]} at (n,k)={best[p][1]}; per-n max: {per_n[p]}")
