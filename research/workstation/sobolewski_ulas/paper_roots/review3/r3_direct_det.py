# Referee 3: zero sets of H(n,.) along a retained factor f directly from Hankel determinants (no run formula).
# For primes p with a simple root a of f mod p, compute det[S(i+j,a)]_{0<=i,j<n} mod p for 2<=n<=N.
# Nonzero mod p proves f does not divide H(n,.); zero for two primes is strong evidence that f | H(n,.).
# Usage: python r3_direct_det.py N comp1 comp2 ...  (bottom-first compositions of length 8)
import sys, pickle, time
import flint
from sympy import nextprime

def comp_bottom(m):
    b = bin(m)[2:][::-1]; out = []; i = 0
    while i < len(b):
        j = i
        while j < len(b) and b[j] == b[i]: j += 1
        out.append(j - i); i = j
    return tuple(out)

def predicted(n, c):
    w = comp_bottom(n - 1); k = len(c)
    return len(w) % k == 0 and w == c * (len(w) // k)

def primes_with_root(fco, how_many, start):
    out = []; p = start
    while len(out) < how_many:
        p = int(nextprime(p))
        P = flint.nmod_poly(list(fco), p)
        if P.gcd(P.derivative()).degree() == 0:
            rs = P.roots()
            if rs: out.append((p, int(rs[-1][0])))
    return out

N = int(sys.argv[1])
mine = pickle.load(open('/data/projects/math/sobolewski_ulas/paper_roots/review3/mine_len8.pkl', 'rb'))
inv = {c: k for k, v in mine.items() for c in v}
for a in sys.argv[2:]:
    c = tuple(int(x) for x in a.split(','))
    f = inv[c]; t0 = time.time()
    pr = primes_with_root(f, 2, (1 << 62) + 12345)
    zs = []
    for p, root in pr:
        S = []
        for v in range(2 * N):
            s = 0; j = 0; x = v; pw = 1
            while x:
                if x & 1: s = (s + pw) % p
                pw = pw * root % p; x >>= 1
            S.append(s)
        z = set()
        for n in range(2, N + 1):
            M = flint.nmod_mat(n, n, [S[i + j] for i in range(n) for j in range(n)], p)
            if int(M.det()) == 0: z.add(n)
        zs.append(z)
    pred = {n for n in range(2, N + 1) if predicted(n, c)}
    print(c, 'f', f, 'primes', [p for p, _ in pr], 'zeros', sorted(zs[0]), 'agree2primes', zs[0] == zs[1],
          'predicted', sorted(pred), 'MATCH' if zs[0] == zs[1] == pred else 'MISMATCH',
          '%.0fs' % (time.time() - t0), flush=True)
