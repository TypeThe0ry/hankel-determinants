"""Shifted Hankel determinants (number wall) of the OP9 sequence modulo p.

H[n][k] = det( a_{k+i+j} )_{0<=i,j<n},  with H[0][k] = 1 and H[1][k] = a_k.

Computed row by row with the Desnanot-Jacobi (Sylvester) identity
    H[n+1][k] * H[n-1][k+2] = H[n][k] * H[n][k+2] - H[n][k+1]^2,
falling back to direct Gaussian elimination mod p whenever the divisor
H[n-1][k+2] is 0 mod p. Every value is therefore exact mod p.

Usage:
    python3 wall.py --p 7 --nmax 40 --kmax 800          # zero list for one prime
    python3 wall.py --p 2 3 5 7 11 13 --nmax 30 --kmax 600 --common
          # zeros shared by all listed primes (candidates for integer zeros)
    python3 wall.py --p 1000003 --nmax 40 --kmax 800    # big prime: 'probably nonzero over Z'

Output: counts, the first zeros, and (with --out) a CSV of all zeros (p,n,k).
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seq import prefix  # noqa: E402


def det_mod(rows, p):
    m = [r[:] for r in rows]
    n = len(m)
    d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if m[r][c] % p), None)
        if piv is None:
            return 0
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
            d = -d
        d = d * m[c][c] % p
        inv = pow(m[c][c], p - 2, p)
        for r in range(c + 1, n):
            f = m[r][c] * inv % p
            if f:
                rc, rr = m[c], m[r]
                for j in range(c, n):
                    rr[j] = (rr[j] - f * rc[j]) % p
    return d % p


def wall_mod(p, nmax, kmax, a=None):
    """Return H as a list of rows: H[n][k] for 0<=n<=nmax, 0<=k<=kmax (mod p)."""
    width = kmax + 2 * (nmax + 1) + 1
    a = a if a is not None and len(a) >= width else prefix(width)
    H = [[1 % p] * width, [x % p for x in a[:width]]]
    fallbacks = 0
    for n in range(1, nmax):
        prev, cur = H[n - 1], H[n]
        nxt = []
        for k in range(width - 2 * (n + 1)):
            den = prev[k + 2]
            num = (cur[k] * cur[k + 2] - cur[k + 1] * cur[k + 1]) % p
            if den:
                nxt.append(num * pow(den, p - 2, p) % p)
            else:
                fallbacks += 1
                size = n + 1
                nxt.append(det_mod([[a[k + i + j] % p for j in range(size)] for i in range(size)], p))
        H.append(nxt)
    return [row[: kmax + 1] for row in H[: nmax + 1]], fallbacks


def zeros_of(H):
    return {(n, k) for n, row in enumerate(H) for k, v in enumerate(row) if v == 0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, nargs="+", required=True, help="prime(s)")
    ap.add_argument("--nmax", type=int, default=30)
    ap.add_argument("--kmax", type=int, default=600)
    ap.add_argument("--common", action="store_true", help="also print zeros shared by all primes")
    ap.add_argument("--out", help="CSV file for all zeros")
    args = ap.parse_args()

    a = prefix(args.kmax + 2 * args.nmax + 4)
    all_z = {}
    for p in args.p:
        H, fb = wall_mod(p, args.nmax, args.kmax, a)
        z = zeros_of(H)
        all_z[p] = z
        first = sorted(z)[:12]
        print(f"p={p}: {len(z)} zeros for 1<=n<={args.nmax}, 0<=k<={args.kmax} "
              f"(direct-det fallbacks {fb}); first (n,k): {first}")
    if args.common and len(args.p) > 1:
        common = set.intersection(*all_z.values())
        print(f"common zeros of all {args.p}: {len(common)}; first: {sorted(common)[:20]}")
    if args.out:
        with open(args.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["p", "n", "k"])
            for p, z in all_z.items():
                for n, k in sorted(z):
                    w.writerow([p, n, k])
        print("wrote", args.out)


if __name__ == "__main__":
    main()
