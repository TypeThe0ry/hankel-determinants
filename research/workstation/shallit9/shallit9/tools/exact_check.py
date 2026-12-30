"""Exact integer shifted Hankel determinants (Bareiss, fraction-free).

Slow but exact: use it to confirm 'nonzero over Z' in a region, to cross-check
wall.py, and to inspect actual values (e.g. their prime factorisations, which
show which primes can ever divide them).

Usage:
    python3 exact_check.py --nmax 24 --kmax 300
    python3 exact_check.py --n 5 --k 0 --show        # print one determinant
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seq import prefix  # noqa: E402


def bareiss_det(m):
    m = [r[:] for r in m]
    n = len(m)
    sign, prev = 1, 1
    for c in range(n - 1):
        if m[c][c] == 0:
            sw = next((r for r in range(c + 1, n) if m[r][c] != 0), None)
            if sw is None:
                return 0
            m[c], m[sw] = m[sw], m[c]
            sign = -sign
        for r in range(c + 1, n):
            for j in range(c + 1, n):
                m[r][j] = (m[r][j] * m[c][c] - m[r][c] * m[c][j]) // prev
        prev = m[c][c]
    return sign * m[n - 1][n - 1]


def hankel(a, n, k):
    return [[a[k + i + j] for j in range(n)] for i in range(n)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=20)
    ap.add_argument("--kmax", type=int, default=200)
    ap.add_argument("--n", type=int)
    ap.add_argument("--k", type=int)
    ap.add_argument("--show", action="store_true")
    args = ap.parse_args()
    if args.n is not None:
        a = prefix(args.k + 2 * args.n + 2)
        print(bareiss_det(hankel(a, args.n, args.k)))
        return
    a = prefix(args.kmax + 2 * args.nmax + 2)
    zeros = [(n, k) for n in range(1, args.nmax + 1) for k in range(args.kmax + 1)
             if bareiss_det(hankel(a, n, k)) == 0]
    print(f"exact integer zeros for 1<=n<={args.nmax}, 0<=k<={args.kmax}: {len(zeros)} {zeros[:20]}")


if __name__ == "__main__":
    main()
