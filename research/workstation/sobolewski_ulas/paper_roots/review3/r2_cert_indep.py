# Referee 3: own implementation of the Section 6 backward search, written from the paper's description.
# Field elements: rational coordinate vectors in the power basis of Q[x]/(f), multiplication by x via the
# companion matrix (fmpq_mat); embeddings in acb ball arithmetic.  Run lengths r <= R handled directly,
# r > R excluded per state with |W_r - W_R| <= tail (a single embedding must exclude all r > R).
# Usage: python r2_cert_indep.py R maxstates comp1 comp2 ...   (compositions bottom-first, e.g. 2,2,1,1,2)
import sys, pickle, functools
import flint
from flint import fmpq_mat, fmpq, fmpz_poly, arb, acb
flint.ctx.prec = 200

def certify(fco, comp, R, maxstates):
    d = len(fco) - 1
    lc = fco[-1]; assert abs(lc) == 1
    fm = [fmpq(c, lc) for c in fco]
    A = fmpq_mat(d, d)
    for i in range(1, d): A[i, i - 1] = 1
    for i in range(d): A[i, d - 1] = -fm[i]
    e1 = fmpq_mat(d, 1); e1[0, 0] = 1
    I = fmpq_mat(d, d)
    for i in range(d): I[i, i] = 1
    def matof(v):  # columns v, xv, x^2 v, ...
        M = fmpq_mat(d, d); cur = v
        for j in range(d):
            for i in range(d): M[i, j] = cur[i, 0]
            cur = A * cur
        return M
    Tp = [I]
    for r in range(R): Tp.append(A * Tp[-1])
    V = [None]
    for r in range(1, R + 1):
        den = Tp[r] * e1 - e1 * (2**r)
        gam = matof(den).solve(e1 * (2**(r - 1)))
        V.append(gam if r == 1 else A * V[-1] + gam)
    roots = [z for z, m in fmpz_poly(list(fco)).complex_roots()]
    data = []
    for z in roots:
        az = abs(z)
        if not (az > 1): continue                   # only places with |t|>1 certain
        if not (abs(az - 2) > arb('1e-8')): return 'near 2'
        zp = [acb(1)]
        for i in range(d - 1): zp.append(zp[-1] * z)
        ev = (lambda zp: (lambda v: sum((zp[i] * acb(v[i, 0]) for i in range(d)), acb(0))))(zp)
        W = [None] + [ev(V[r]) / z**r for r in range(1, R + 1)]
        q = (1 / az) if az < 2 else (arb(2) / az**2)
        rho = (az / 2) if az < 2 else (arb(2) / az)
        tail = q**(R + 1) / ((1 - q) * 2 * (1 - rho**(R + 1)))
        M = functools.reduce(arb.max, [abs(w) for w in W[1:]]) + tail
        C = M / (1 - 1 / az)
        data.append((ev, az, W, tail, C))
    if not data: return 'no expanding place'
    def inB(v):
        for ev, az, W, tail, C in data:
            if abs(ev(v)) > C: return False   # discard only if certainly outside
        return True
    def bigr_excluded(v):
        for ev, az, W, tail, C in data:
            lo = abs(ev(v) - W[R]) - tail
            if lo > 0 and lo * az**(R + 1) > C: return True
        return False
    key = lambda v: tuple(v[i, 0] for i in range(d))
    zero = fmpq_mat(d, 1)
    idx = {key(zero): 0}; st = [zero]; fr = [0]; fwd = {}; unres = 0
    while fr:
        nf = []
        for i in fr:
            s = st[i]
            if not bigr_excluded(s): unres += 1
            for r in range(1, R + 1):
                p = Tp[r] * s - V[r]
                if not inB(p): continue
                k = key(p)
                if k not in idx:
                    idx[k] = len(st); st.append(p); nf.append(idx[k])
                    if len(st) > maxstates: return 'too many states'
                fwd.setdefault(idx[k], []).append((r, i))   # forward edge p --r--> s
        fr = nf
    # nodes on 0 -> ... -> 0 paths: forward-reachable from 0 (all nodes reach 0 by construction)
    reach = {0}; stack = [0]
    while stack:
        u = stack.pop()
        for r, v in fwd.get(u, []):
            if v not in reach: reach.add(v); stack.append(v)
    nz = [u for u in reach if u != 0]
    indeg = {u: 0 for u in nz}
    for u in nz:
        for r, v in fwd.get(u, []):
            if v != 0: indeg[v] += 1
    qq = [u for u in nz if indeg[u] == 0]; seen = 0
    while qq:
        u = qq.pop(); seen += 1
        for r, v in fwd.get(u, []):
            if v != 0:
                indeg[v] -= 1
                if indeg[v] == 0: qq.append(v)
    acyclic = (seen == len(nz))
    paths = []
    def dfs(u, lab):
        for r, v in fwd.get(u, []):
            if v == 0: paths.append(tuple(lab + [r]))
            elif len(paths) < 20: dfs(v, lab + [r])
    if acyclic: dfs(0, [])
    ok = unres == 0 and acyclic and paths == [tuple(comp)]
    return dict(states=len(st), on_paths=len(reach), unres=unres, acyclic=acyclic, paths=paths[:5], ok=ok)

if __name__ == '__main__':
    sys.setrecursionlimit(100000)
    R = int(sys.argv[1]); maxst = int(sys.argv[2])
    mine = pickle.load(open('/data/projects/math/sobolewski_ulas/paper_roots/review3/mine_len8.pkl', 'rb'))
    inv = {}
    for k, v in mine.items():
        for c in v: inv[c] = k
    for a in sys.argv[3:]:
        c = tuple(int(x) for x in a.split(','))
        res = certify(inv[c], c, R, maxst)
        print(c, inv[c], res, flush=True)
