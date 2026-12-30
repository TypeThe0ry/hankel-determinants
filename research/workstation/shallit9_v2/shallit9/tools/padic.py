"""Fast p-adic valuations v_p(H_n(k)) of the shifted Hankel determinants.

Runs the Desnanot-Jacobi recurrence
    H[n+1][k] = (H[n][k] * H[n][k+2] - H[n][k+1]^2) / H[n-1][k+2]
in Z / p^E with explicit precision tracking: each cell stores (r, prec) meaning
"H = r (mod p^prec)". Products and differences lose no precision beyond the
standard bounds; division by p^v * unit loses v digits. Whenever a divisor's
valuation is not determined by the known digits, or a cell would be left with
too little precision, the cell is recomputed exactly (Bareiss) and restarts at
full precision. Every reported valuation is therefore exact.

Usage:
    python3 padic.py --p 2 --nmax 200 --kmax 2000 --out ../data/v2_n200_k2000.csv
    python3 padic.py --p 3 --nmax 100 --kmax 1000 --table 40     # print a table

Summary printed: max v_p overall, per-row maxima, and how many cells needed exact
recomputation. The CSV has one row per n: n, v(H_n(0)), v(H_n(1)), ...
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seq import prefix  # noqa: E402
from exact_check import bareiss_det, hankel  # noqa: E402


def vp(x, p):
    if x == 0:
        return None
    c = 0
    while x % p == 0:
        x //= p
        c += 1
    return c


def lower_v(r, prec, p):
    """Known lower bound on the valuation of a value known as r mod p^prec."""
    return prec if r == 0 else vp(r, p)


def padic_wall(p, nmax, kmax, E=None, min_prec=40, a=None):
    E = E or max(400, 8 * nmax + 200)
    width = kmax + 2 * (nmax + 1) + 1
    a = a if a is not None and len(a) >= width else prefix(width)
    mod_full = p ** E
    rows = [[(1, E)] * width, [(x % mod_full, E) for x in a[:width]]]
    exact_calls = 0

    def exact(n, k):
        nonlocal exact_calls
        exact_calls += 1
        return (bareiss_det(hankel(a, n, k)) % mod_full, E)

    for n in range(1, nmax):
        prev, cur = rows[n - 1], rows[n]
        nxt = []
        for k in range(width - 2 * (n + 1)):
            (rA, pA), (rB, pB), (rC, pC) = cur[k], cur[k + 1], cur[k + 2]
            rD, pD = prev[k + 2]
            if rD == 0:  # divisor's valuation unknown
                nxt.append(exact(n + 1, k))
                continue
            vD = vp(rD, p)
            vA, vB, vC = lower_v(rA, pA, p), lower_v(rB, pB, p), lower_v(rC, pC, p)
            p_ac = min(pA + vC, pC + vA)
            p_bb = pB + vB
            p_num = min(p_ac, p_bb)
            p_q = min(p_num - vD, pD - vD)
            if p_q < min_prec:
                nxt.append(exact(n + 1, k))
                continue
            m_num = p ** p_num
            num = (rA * rC - rB * rB) % m_num
            pv = p ** vD
            if num % pv:
                raise RuntimeError(f"divisibility violated at n={n+1}, k={k}: precision bookkeeping bug")
            m_q = p ** p_q
            unit = (rD // pv) % m_q
            q = (num // pv) * pow(unit, -1, m_q) % m_q
            if q == 0:  # valuation not determined: recompute exactly
                nxt.append(exact(n + 1, k))
            else:
                nxt.append((q, p_q))
        rows.append(nxt)
    V = [[lower_v(r, pr, p) if r else None for (r, pr) in row[: kmax + 1]] for row in rows[: nmax + 1]]
    return V, exact_calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--nmax", type=int, default=100)
    ap.add_argument("--kmax", type=int, default=1000)
    ap.add_argument("--E", type=int, help="starting p-adic precision (digits)")
    ap.add_argument("--out", help="CSV of valuations, one row per n")
    ap.add_argument("--table", type=int, default=0, help="print v_p for k < TABLE")
    args = ap.parse_args()

    V, ex = padic_wall(args.p, args.nmax, args.kmax, args.E)
    zeros = sum(1 for row in V[1:] for x in row if x is None)
    best = max(((x, n, k) for n, row in enumerate(V) if n for k, x in enumerate(row) if x is not None))
    print(f"p={args.p}, 1<=n<={args.nmax}, 0<=k<={args.kmax}: exact recomputations {ex}, integer zeros {zeros}")
    print(f"max v_p = {best[0]} at (n,k)=({best[1]},{best[2]})")
    print("per-n max:", [max(x for x in row if x is not None) for row in V[1:]])
    if args.table:
        for n in range(1, args.nmax + 1):
            print(f"n={n:3d} | " + " ".join("Z" if x is None else str(x) for x in V[n][: args.table]))
    if args.out:
        with open(args.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["n"] + [f"k{k}" for k in range(args.kmax + 1)])
            for n in range(1, args.nmax + 1):
                w.writerow([n] + ["" if x is None else x for x in V[n]])
        print("wrote", args.out)


if __name__ == "__main__":
    main()
