# Referee 3: independent recomputation of the retained factors for primitive compositions of length <= 8.
# Built from binary words m (bit length <= 8) and depths, as in Section 2 of the paper; numerators via SymPy,
# factored by SymPy (length 8) and by flint (all lengths) independently.  Discards cyclotomic factors and
# "twice cyclotomic" factors (f(2x) is a constant times a cyclotomic polynomial), without any bound on l.
import pickle, sys
import sympy as sp
import flint

t = sp.symbols('t')

def comp_bottom(m):
    b = bin(m)[2:][::-1]; out = []; i = 0
    while i < len(b):
        j = i
        while j < len(b) and b[j] == b[i]: j += 1
        out.append(j - i); i = j
    return tuple(out)

def depths(m):
    b = bin(m)[2:][::-1]; K = len(b) - 1; lam = []
    for i in range(K + 1):
        j = i
        while j + 1 <= K and b[j + 1] == b[i]: j += 1
        lam.append(j - i + 1)   # number of j' in [i, j] with equal digits
    return lam

def primitive(c):
    k = len(c)
    return not any(k % d == 0 and c == c[:d] * (k // d) for d in range(1, k))

def U_num(m):
    lam = depths(m)
    D = sp.Integer(1)
    for l in sorted(set(lam)): D *= (t**l - 2**l)
    num = sum(t**i * 2**(l - 1) * sp.cancel(D / (t**l - 2**l)) for i, l in enumerate(lam))
    return sp.Poly(sp.expand(num), t)

# cyclotomic test via list of cyclotomic polys of degree <= 60
CYC = set()
for d in range(1, 4000):
    if sp.totient(d) <= 60:
        CYC.add(tuple(sp.Poly(sp.cyclotomic_poly(d, t), t).all_coeffs()))
def norm(P):
    co = P.all_coeffs()
    if co[0] < 0: co = [-c for c in co]
    return tuple(co)
def is_cyc(P): return norm(P) in CYC
def is_twice_cyc(P):
    Q = sp.Poly(P.as_expr().subs(t, 2 * t), t)
    co = Q.all_coeffs(); g = sp.gcd_list(co)
    return norm(sp.Poly([c / g for c in co], t)) in CYC

res_sp = {}; res_fl = {}
use_sympy_len = int(sys.argv[1]) if len(sys.argv) > 1 else 8
for m in range(1, 256):
    c = comp_bottom(m)
    if sum(c) > 8 or not primitive(c): continue
    assert sum(c) == len(depths(m))
    N = U_num(m)
    # flint factorization
    fz = flint.fmpz_poly([int(x) for x in reversed(N.all_coeffs())])
    _, fl = fz.factor()
    for f, e in fl:
        if f.degree() < 1: continue
        P = sp.Poly(list(reversed([int(x) for x in f.coeffs()])), t)
        if is_cyc(P) or is_twice_cyc(P): continue
        key = tuple(int(x) for x in f.coeffs())
        if key[-1] < 0: key = tuple(-x for x in key)
        res_fl.setdefault(key, []).append(c)
    if sum(c) >= use_sympy_len:
        _, fs = sp.factor_list(N.as_expr(), t)
        for P, e in fs:
            P = sp.Poly(P, t)
            if P.degree() < 1 or is_cyc(P) or is_twice_cyc(P): continue
            key = tuple(int(x) for x in reversed(P.all_coeffs()))
            if key[-1] < 0: key = tuple(-x for x in key)
            res_sp.setdefault(key, []).append(c)

print('flint: retained factors', len(res_fl), 'len8', sum(1 for v in res_fl.values() if sum(v[0]) == 8))
print('flint: shared', [(k, v) for k, v in res_fl.items() if len(v) > 1])
comps_with = {}
for k, v in res_fl.items():
    for c in v: comps_with.setdefault(c, []).append(k)
allprim = [comp_bottom(m) for m in range(1, 256) if primitive(comp_bottom(m))]
print('primitive comps', len(allprim), 'with no retained factor', [c for c in allprim if c not in comps_with],
      'with >1', [c for c in allprim if len(comps_with.get(c, [])) > 1])
s8 = {k: v for k, v in res_fl.items() if sum(v[0]) >= use_sympy_len}
print('sympy agrees with flint on lengths >=', use_sympy_len, ':', res_sp == s8, len(res_sp))

def canon(mp_):
    out = {}
    for k, v in mp_.items():
        if sum(v[0]) > 8: continue
        kk = tuple(int(x) for x in k)
        if kk[-1] < 0: kk = tuple(-x for x in kk)
        out[kk] = sorted(tuple(c) for c in v)
    return out
mine = {k: sorted(v) for k, v in res_fl.items()}
f9 = canon(pickle.load(open('/data/projects/math/sobolewski_ulas/paper_roots/supplement/facmap_9.pkl', 'rb')))
print('facmap_9 (len<=8):', len(f9), 'equal to mine:', f9 == mine)
f16raw = pickle.load(open('/data/projects/math/sobolewski_ulas/sch62/facmap_16.pkl', 'rb'))
f16 = canon(f16raw)
print('facmap_16 (len<=8):', len(f16), 'equal to mine:', f16 == mine)
# any factor in facmap_16 that occurs for a len<=8 comp AND some longer comp?
mixed = [k for k, v in f16raw.items() if any(sum(c) <= 8 for c in v) and any(sum(c) > 8 for c in v)]
print('facmap_16 factors shared between len<=8 and longer comps:', len(mixed))
pickle.dump(mine, open('/data/projects/math/sobolewski_ulas/paper_roots/review3/mine_len8.pkl', 'wb'))
