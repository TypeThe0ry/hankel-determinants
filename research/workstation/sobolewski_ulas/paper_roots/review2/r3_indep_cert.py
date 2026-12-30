# Referee 2: independent re-implementation of the Section 6 search for a retained factor f.
# Exact arithmetic in Q[x]/(f) with Fractions (multiplication matrices), embeddings with mpmath at 60 digits.
# Not rigorous in the interval sense (floating point with a relative safety margin 1e-25 on every pruning),
# but written from the paper's description only (no flint, no code from cert.py).
# Usage: python r3_indep_cert.py [Lmax] [maxstates] [R]
import sys, pickle
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 60

def setup(fco, R):
    d = len(fco) - 1
    lc = Fr(fco[-1]); fm = [Fr(c) / lc for c in fco]   # monic version
    def mulx(v):   # v * x mod f
        top = v[-1]; w = [Fr(0)] + v[:-1]
        return [w[i] - top * fm[i] for i in range(d)]
    def matof(v):  # multiplication-by-v matrix (columns = v * x^j)
        cols = []; cur = v[:]
        for j in range(d): cols.append(cur); cur = mulx(cur)
        return [[cols[j][i] for j in range(d)] for i in range(d)]
    def mv(A, v): return [sum(A[i][j] * v[j] for j in range(d)) for i in range(d)]
    def solve(A, b):  # exact Gaussian elimination
        n = d; M = [row[:] + [b[i]] for i, row in enumerate(A)]
        for c in range(n):
            piv = next(r for r in range(c, n) if M[r][c] != 0)
            M[c], M[piv] = M[piv], M[c]
            for r in range(n):
                if r != c and M[r][c] != 0:
                    fac = M[r][c] / M[c][c]
                    M[r] = [M[r][k] - fac * M[c][k] for k in range(n + 1)]
        return [M[i][n] / M[i][i] for i in range(n)]
    one = [Fr(1)] + [Fr(0)] * (d - 1)
    tp = [one]
    for r in range(R): tp.append(mulx(tp[-1]))
    T = [matof(v) for v in tp]
    V = [None]
    for r in range(1, R + 1):
        den = [tp[r][i] - (2**r if i == 0 else 0) for i in range(d)]
        gam = solve(matof(den), [Fr(2**(r-1))] + [Fr(0)] * (d - 1))
        V.append(gam if r == 1 else [a + b for a, b in zip(mv(T[1], V[-1]), gam)])
    return d, T, V

def certify(fco, comp, R=100, maxstates=25000, margin=mp.mpf('1e-25')):
    d, T, V = setup(fco, R)
    roots = mp.polyroots([mp.mpf(c) for c in reversed(fco)], maxsteps=500, extraprec=400)
    ev = lambda v, z: mp.polyval([mp.mpf(c.numerator) / c.denominator for c in reversed(v)], z)
    data = []
    for z in roots:
        az = abs(z)
        if az <= 1 + mp.mpf('1e-20'): continue
        if abs(az - 2) < mp.mpf('1e-6'): return 'near 2'
        W = [None] + [ev(V[r], z) / z**r for r in range(1, R + 1)]
        # tail: sum_{l>R} |z|^-l 2^(l-1) / ||z|^l - 2^l|  (bounded termwise, geometric)
        rho = min(az, 2) / max(az, 2); q = 1 / az if az < 2 else 2 / az**2
        tail = q**(R + 1) / (2 * (1 - rho**(R + 1)) * (1 - q))
        M = max(abs(w) for w in W[1:]) + tail
        C = M / (1 - 1 / az)
        data.append((z, az, W, tail, C * (1 + margin)))
    if not data: return 'no expanding'
    def inB(v): return all(abs(ev(v, z)) <= C for z, az, W, tail, C in data)
    def bigr_ok(v):
        return any((abs(ev(v, z) - W[R]) - tail) * az**(R + 1) > C for z, az, W, tail, C in data)
    zero = tuple([Fr(0)] * d)
    idx = {zero: 0}; st = [list(zero)]; fr = [0]; edges = []; unres = 0
    while fr:
        nf = []
        for i in fr:
            s = st[i]
            if not bigr_ok(s): unres += 1
            for r in range(1, R + 1):
                p = [a - b for a, b in zip([sum(T[r][k][j] * s[j] for j in range(d)) for k in range(d)], V[r])]
                if not inB(p): continue
                k = tuple(p)
                if k not in idx:
                    idx[k] = len(st); st.append(p); nf.append(idx[k])
                    if len(st) > maxstates: return 'too many'
                edges.append((idx[k], r, i))   # forward p --r--> s
        fr = nf
    fw = {}
    for u, r, v in edges: fw.setdefault(u, []).append((r, v))
    reach = {0}; stack = [0]
    while stack:
        u = stack.pop()
        for r, v in fw.get(u, []):
            if v not in reach: reach.add(v); stack.append(v)
    nz = [u for u in reach if u]; indeg = {u: 0 for u in nz}
    for u in nz:
        for r, v in fw.get(u, []):
            if v: indeg[v] += 1
    q = [u for u in nz if indeg[u] == 0]; seen = 0
    while q:
        u = q.pop(); seen += 1
        for r, v in fw.get(u, []):
            if v:
                indeg[v] -= 1
                if indeg[v] == 0: q.append(v)
    acyclic = seen == len(nz)
    paths = []
    def dfs(u, lab):
        for r, v in fw.get(u, []):
            if v == 0: paths.append(tuple(lab + [r]))
            elif v in reach and len(paths) < 60: dfs(v, lab + [r])
    if acyclic: dfs(0, [])
    ok = unres == 0 and acyclic and paths == [tuple(comp)]
    return dict(states=len(st), unres=unres, acyclic=acyclic, paths=paths[:5], ok=ok)

if __name__ == '__main__':
    sys.setrecursionlimit(100000)
    Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    maxst = int(sys.argv[2]) if len(sys.argv) > 2 else 25000
    R = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    m = pickle.load(open('/data/projects/math/sobolewski_ulas/paper_roots/supplement/facmap_9.pkl', 'rb'))
    items = sorted([(k, v[0]) for k, v in m.items() if sum(v[0]) <= Lmax], key=lambda kv: (sum(kv[1]), kv[1]))
    good = 0
    for k, c in items:
        res = certify(k, c, R=R, maxstates=maxst)
        if isinstance(res, dict) and res['ok']: good += 1
        print(c, res, flush=True)
    print('certified', good, 'of', len(items))
