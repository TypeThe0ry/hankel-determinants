"""Probe whether the number wall mod p looks 2-dimensionally 2-automatic.

Lunnon (Toeplitz) coordinates: W(n, m) = H_n(m - n + 1), i.e. the n x n
determinant whose window is a_{m-n+1} .. a_{m+n-1} (centred on a_m).
In these coordinates zero regions of a number wall are square 'windows'.

A 2-D sequence is 2-automatic iff its 2-kernel
    { (n, m) -> W(2^e n + r + c1, 2^e m + s + c2) : e >= 0, 0 <= r, s < 2^e }
is finite. We sample each kernel element on a fixed window and count how many
distinct samples appear for e = 0, 1, 2, ... If the count stops growing, that is
EVIDENCE (not proof) of automaticity, and the samples suggest the state count
of a 2-D substitution to look for. The offsets (c1, c2) let you try alignments.

Usage:
    python3 kernel_probe.py --p 2 --emax 3
    python3 kernel_probe.py --p 3 --emax 3 --c1 1 --c2 0
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wall import wall_mod  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--emax", type=int, default=3)
    ap.add_argument("--wn", type=int, default=4, help="window height (rows) per sample")
    ap.add_argument("--wm", type=int, default=12, help="window width (cols) per sample")
    ap.add_argument("--c1", type=int, default=0)
    ap.add_argument("--c2", type=int, default=0)
    args = ap.parse_args()

    q = 2 ** args.emax
    m0 = args.wn + 1  # start columns far enough right that m >= n - 1 always holds
    nmax = q * (args.wn + 1) + abs(args.c1) + 2
    mmax = q * (m0 + args.wm + 1) + abs(args.c2) + 2
    kmax = mmax + 2
    H, fb = wall_mod(args.p, nmax, kmax)

    def W(n, m):
        k = m - n + 1
        return H[n][k] if 0 <= n <= nmax and 0 <= k <= kmax else None

    print(f"p={args.p}, wall computed to n={nmax}, m={mmax} (fallbacks {fb}); offsets c1={args.c1}, c2={args.c2}")
    seen_total = set()
    for e in range(args.emax + 1):
        s = 2 ** e
        samples = set()
        for r in range(s):
            for t in range(s):
                sample = tuple(
                    W(s * n + r + args.c1, s * m + t + args.c2)
                    for n in range(args.wn) for m in range(m0, m0 + args.wm)
                )
                samples.add(sample)
        seen_total |= samples
        print(f"  e={e}: {s*s:5d} kernel elements sampled, {len(samples):5d} distinct; cumulative distinct {len(seen_total)}")
    print("Growth that levels off = evidence of 2-automaticity; steady growth = no evidence (or window too small).")


if __name__ == "__main__":
    main()
