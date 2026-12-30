# Referee 2: independent recomputation (SymPy) of the retained factors of U_c for primitive compositions c
# of length <= 7 (bottom-first), discarding cyclotomic factors and factors all of whose roots are 2*(root of unity)
# (tested as: f(2x)/2^deg is cyclotomic up to sign, for ANY order, not only l <= 9 or 16). Compared with facmap_9.pkl.
import pickle, itertools
import sympy as sp
t = sp.symbols('t')
def gamma(l): return sp.Integer(2)**(l-1) / (t**l - 2**l)
def V(r): return sum(t**(r-l) * gamma(l) for l in range(1, r+1))
def comps(n):
    if n == 0: yield (); return
    for f in range(1, n+1):
        for rest in comps(n-f): yield (f,) + rest
def primitive(c):
    k = len(c)
    return not any(k % d == 0 and c == c[:d]*(k//d) for d in range(1, k))
def is_cyclo(P):
    return sp.Poly(P, t).is_cyclotomic
def in_E(P):
    d = sp.degree(P, t)
    Q = sp.expand(P.subs(t, 2*t) / 2**d)
    if not all(c.is_integer for c in sp.Poly(Q, t).all_coeffs()): return False
    return sp.Poly(Q, t).is_cyclotomic
mine = {}
for n in range(1, 8):
    for c in comps(n):
        if not primitive(c): continue
        U = 0; q = 0
        for r in c: U += t**q * V(r); q += r
        num, den = sp.fraction(sp.cancel(sp.together(U)))
        for fac, e in sp.factor_list(num, t)[1]:
            if sp.degree(fac, t) < 1: continue
            if is_cyclo(fac) or in_E(fac): continue
            co = sp.Poly(fac, t).all_coeffs()[::-1]
            if co[-1] < 0: co = [-x for x in co]
            mine.setdefault(tuple(int(x) for x in co), []).append(c)
m = pickle.load(open('/data/projects/math/sobolewski_ulas/paper_roots/supplement/facmap_9.pkl', 'rb'))
theirs = {}
for k, v in m.items():
    if sum(v[0]) <= 7:
        co = list(k)
        if co[-1] < 0: co = [-x for x in co]
        theirs[tuple(co)] = v
print('mine', len(mine), 'theirs', len(theirs), 'shared-by-two (mine)', sum(len(v) > 1 for v in mine.values()))
print('equal key sets', set(mine) == set(theirs))
print('same compositions', all(mine[k] == theirs[k] for k in mine if k in theirs))
print('only mine', [(k, mine[k]) for k in mine if k not in theirs][:5])
print('only theirs', [(k, theirs[k]) for k in theirs if k not in mine][:5])
