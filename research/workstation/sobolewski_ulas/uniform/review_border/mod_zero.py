"""Zero sets (Thm zeros) for large ranges: nonzero mod p is a proof of nonzero;
values that are 0 mod p are recomputed exactly. Also stores residues for table checks.
usage: mod_zero.py NMAX t1 t2 ... ; writes modvals_t{t}.json"""
import sys, json
from common import Wq, Hq, pred, _det, w, s3

P = (1 << 61) - 1  # Mersenne prime
NMAX = int(sys.argv[1])
for t in map(int, sys.argv[2:]):
    out = {'t': t, 'D': [], 'S': [], 'G': [], 'h': [], 'T': [], 'gam': [], 'bad': [], 'exact_zero_checks': 0}
    for n in range(NMAX + 2):
        d, s, g = Wq(t, n, P)
        out['D'].append(d); out['S'].append(s); out['G'].append(g)
        if t >= 1:
            hh, tt, gg = Hq(t, n, P)
        else:
            hh = tt = gg = None
        out['h'].append(hh); out['T'].append(tt); out['gam'].append(gg)
        if n == 0 or n > NMAX:
            continue
        # exact confirmation of zeros
        if d == 0:
            d = _det([[w(i + j + t + 1) for j in range(n)] for i in range(n)], None); out['exact_zero_checks'] += 1
        if g == 0:
            g = _det([[w(i + j + t + 1) for j in range(n)] + [1] for i in range(n + 1)], None); out['exact_zero_checks'] += 1
        if (d == 0) != pred('D', n, t):
            out['bad'].append(('D', n))
        if (g == 0) != pred('G', n, t):
            out['bad'].append(('G', n))
        if t >= 1:
            if tt == 0:
                A = [[s3(i + j + t) for j in range(n)] for i in range(n)]
                tt = _det([[x + 1 for x in r] for r in A], None) - _det(A, None); out['exact_zero_checks'] += 1
            if (tt == 0) != pred('T', n, t):
                out['bad'].append(('T', n))
    json.dump(out, open(f'modvals_t{t}.json', 'w'))
    print(t, 'bad', out['bad'], 'exact', out['exact_zero_checks'], flush=True)
