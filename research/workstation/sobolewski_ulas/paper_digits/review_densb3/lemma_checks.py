# Independent referee checks of Lemma intb3 and the proof of Theorem densb3 (sympy, exact).
import sympy as sp
from fractions import Fraction as F
x, y = sp.symbols('x y'); d0, t0, d1, t1 = sp.symbols('d0 t0 d1 t1')
import importlib.util, os
spec = importlib.util.spec_from_file_location('ad', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'actual_dets.py'))
ad = importlib.util.module_from_spec(spec); spec.loader.exec_module(ad)
paper, logpolys = ad.paper, ad.logpolys
I = {6: (sp.Rational(-1, 2), sp.Rational(1, 6)), 8: (sp.Rational(-1, 10), sp.Rational(1, 10))}
fl = {6: [x**2-x+1, x**2+3*x+3, x**4+9*x**2-2*x-9, x**2+4*x+10, 3*x**2+1],
      8: [x**2+2*x+2, x**4+2*x**2-4*x+2, x**6+16*x**3-2*x**2+8*x-20, 4*x**3+5*x**2-8*x+21, x**3+3*x**2-3*x+1]}
lin = {6: [2-x, 4-x], 8: [2-x, 15-4*x, 1-x, 1+x]}

def roots_in(pol, a, b):
    return [r for r in sp.real_roots(sp.Poly(pol, x)) if a <= r <= b]

for b in (6, 8):
    print('================ b =', b)
    lo, hi = I[b]; P = paper[b]
    # 1. factor list of tau and C vs paper's list
    allowed = set(sp.Poly(f, x).monic().as_expr() for f in fl[b]) | set(sp.Poly(f, x).monic().as_expr() for f in lin[b]) | {sp.Integer(1)}
    for rho in range(b):
        for name, pol in zip(('tau', 'C'), logpolys[b][rho]):
            fac = sp.factor_list(sp.expand(pol))
            bad = []
            for f, e in fac[1]:
                f = sp.expand(f)
                if sp.expand(f - (d1*t0 - d0*t1)) == 0 or sp.expand(f + (d1*t0 - d0*t1)) == 0: continue
                vars_ = f.free_symbols
                if vars_ <= {d0, t0}: dd, tt, side = d0, t0, 0
                elif vars_ <= {d1, t1}: dd, tt, side = d1, t1, 1
                else: bad.append(('mixed', f)); continue
                g = sp.Poly(sp.expand(f.subs({dd: x, tt: 1})), x)
                gm = g.monic().as_expr() if g.degree() > 0 else sp.Integer(1)
                if gm not in allowed: bad.append(('not in list', f))
                exp_side = 0 if (rho <= b/2 or (name == 'C' and rho in (0, 1))) else 1
                if side != exp_side: bad.append(('wrong side', f))
            if bad: print('  rho', rho, name, 'factor issues:', bad)
    print('  factor list check done (tau, C), (d,t) side check done')
    # 2. f's: rational roots, real roots in I, all real roots
    for f in fl[b] + lin[b]:
        rr = sp.real_roots(sp.Poly(f, x))
        rat = [r for r in rr if r.is_rational]
        print('  ', f, ': real roots', [sp.N(r, 4) for r in rr], ' rational:', rat, ' in I:', roots_in(f, lo, hi))
    # 3. maps: poles and critical points in I, images
    maps = [x/b, P['phi1'], P['phi2']] + ([P['phi3']] if b == 8 else [])
    for f in maps:
        num, den = sp.fraction(sp.together(f))
        crit = sp.fraction(sp.together(sp.diff(f, x)))[0]
        poles = roots_in(den, lo, hi) if sp.degree(den, x) > 0 else []
        crits = roots_in(crit, lo, hi) if sp.degree(crit, x) > 0 else []
        va, vb = f.subs(x, lo), f.subs(x, hi)
        im = (min(va, vb), max(va, vb))
        print('   map', f, ' poles in I:', poles, ' crit in I:', crits, ' image [%s, %s] = [%.4f,%.4f] inside I: %s' % (im[0], im[1], float(im[0]), float(im[1]), lo <= im[0] and im[1] <= hi))
    # 4. pair equalities
    eqs = [sp.together(x/b - P['phi1']), sp.together(P['phi1'] - P['phi2'])]
    eqs += [sp.together(P['phi2'] - P['phi3']), sp.together(P['phi3'])] if b == 8 else [sp.together(P['phi2'] - sp.Rational(1, 6))]
    for e in eqs:
        num = sp.fraction(e)[0]
        print('   pair eq numerator:', sp.factor(num), ' roots in I:', roots_in(num, lo, hi) if sp.degree(num, x) > 0 else 'const')
    # 5. one-digit values: x_k from actual determinants are tested in actual_dets.py; here the paper's numbers
    # 6. C at Pi_0 = (1,0,0,1), C_0 at Pi_1 = (0,1,delta_2,tau_2)
    for rho in range(b):
        Cv = logpolys[b][rho][1].subs({d0: 1, t0: 0, d1: 0, t1: 1})
        print('   C_%d(Pi_0) = %s' % (rho, Cv), end=';')
    print()
    print('   C_0 at (d0,t0)=(0,1):', logpolys[b][0][1].subs({d0: 0, t0: 1}))
    # 7. Delta
    if b == 6:
        u = sp.Rational(1, 6); v = P['phi2'].subs(x, u)
        print('   c* =', (u, v))
        D = (P['gA'].subs(x, u) + P['gC'].subs(x, u/6) + P['gC'].subs(x, u)) - (P['gC'].subs(x, u) + P['gC'].subs(x, P['phi2'].subs(x, u)) + P['gC'].subs(x, u))
        print('   Delta(b=6) =', sp.nsimplify(D), ' claimed -22642271/880517924:', D == sp.Rational(-22642271, 880517924), float(D))
    else:
        v = P['phi3'].subs(x, 0); print('   c* =', (0, v))
        D = P['gB'].subs(x, 0) - P['gC'].subs(x, 0)
        print('   Delta(b=8) =', D)
