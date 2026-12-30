"""p-adic valuations of exact shifted Hankel determinants.

If for some prime p the valuation v_p(H_n(k)) follows a provable finite rule
(e.g. it is given by a 2-automatic / 2-regular formula), then H_n(k) != 0.
This script tabulates v_p to look for such a rule.

Usage: python3 valuations.py --p 2 --nmax 20 --kmax 64
"""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from seq import prefix
from exact_check import bareiss_det, hankel

def v(x, p):
    if x == 0: return None
    c = 0
    while x % p == 0: x //= p; c += 1
    return c

ap = argparse.ArgumentParser()
ap.add_argument("--p", type=int, default=2)
ap.add_argument("--nmax", type=int, default=16)
ap.add_argument("--kmax", type=int, default=48)
args = ap.parse_args()
a = prefix(args.kmax + 2 * args.nmax + 2)
print(f"v_{args.p}(H_n(k)); rows n=1..{args.nmax}, columns k=0..{args.kmax}")
for n in range(1, args.nmax + 1):
    row = [v(bareiss_det(hankel(a, n, k)), args.p) for k in range(args.kmax + 1)]
    print(f"n={n:2d} max={max(r for r in row if r is not None):3d} | " + " ".join("Z" if r is None else str(r) for r in row))
