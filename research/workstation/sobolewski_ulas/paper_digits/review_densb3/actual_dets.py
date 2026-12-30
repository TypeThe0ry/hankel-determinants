# Independent referee check (does not import the supplement).
# Computes delta_n, tau_n, det H_n, S_n directly from the matrices (mod two primes, numpy),
# and compares them with
#  (1) the x-maps and increments as printed in the paper (Section 10, b-3 subsection), evaluated exactly;
#  (2) the polynomials tau_{bq+rho}, C_rho of recursions_dens.log (transcribed), with
#      A_rho := tau * x_new  and  E_rho := -increment * C_rho, checking delta,tau,detH,S identities up to sign.
import sys, numpy as np, sympy as sp
from fractions import Fraction as F

P1, P2 = 2147483629, 2147483587   # primes < 2^31

def detmod(M, p):
    A = np.array(M, dtype=np.int64) % p
    n = A.shape[0]; det = 1
    for c in range(n):
        piv = None
        for r in range(c, n):
            if A[r, c] != 0: piv = r; break
        if piv is None: return 0
        if piv != c: A[[c, piv]] = A[[piv, c]]; det = -det
        det = det * int(A[c, c]) % p
        inv = pow(int(A[c, c]), p - 2, p)
        col = (A[c+1:, c] * inv) % p
        # A[r,:] -= col[r]*A[c,:]   (products < 2^62)
        A[c+1:, c:] = (A[c+1:, c:] - (col[:, None] * A[c, c:][None, :]) % p) % p
    return det % p

def run(b, N):
    a = b - 3
    def c(m):
        t = 0
        while m: t += (m % b == a); m //= b
        return t
    cs = [c(s) for s in range(2 * N + 2)]
    ds = [cs[s+1] - cs[s] for s in range(2 * N)]
    out = {}
    for p in (P1, P2):
        dl, tl, hl, sl = [1], [0], [1], [0]
        for n in range(1, N + 1):
            D = [[ds[i+j] for j in range(n)] for i in range(n)]
            H = [[cs[i+j] for j in range(n)] for i in range(n)]
            DU = [[ds[i+j] + 1 for j in range(n)] for i in range(n)]
            HU = [[cs[i+j] + 1 for j in range(n)] for i in range(n)]
            d = detmod(D, p); du = detmod(DU, p); h = detmod(H, p); hu = detmod(HU, p)
            dl.append(d); tl.append((du - d) % p); hl.append(h); sl.append((hu - h) % p)
        out[p] = (dl, tl, hl, sl)
    return out

x, y = sp.symbols('x y'); d0, t0, d1, t1 = sp.symbols('d0 t0 d1 t1')
Om = d1*t0 - d0*t1
# ---- paper (main.tex) maps and increments ----
paper = {
 6: dict(phi1=(2*x**3-2*x+1)/(x**4+9*x**2-2*x-9), phi2=(2*x-1)/(x**2+4*x+10),
         gA=-(x**4-2*x**2+2*x+1)/((x-2)*(x**2-x+1)*(x**2+3*x+3)), gB=x/(3*x**2+1), gC=1/(4-x)),
 8: dict(phi1=(3*x**4+x**2-4*x+1)/(x**6+16*x**3-2*x**2+8*x-20), phi2=-(x**2-4*x+1)/(4*x**3+5*x**2-8*x+21),
         phi3=-1/(4*x-15),
         gA=-(2*x**5-6*x**2+2*x+1)/((x-2)*(x**2+2*x+2)*(x**4+2*x**2-4*x+2)),
         gB=-x*(2*x-1)/((x+1)*(x**3+3*x**2-3*x+1)), gC=-1/(6*(x-1))),
}
def paper_rule(b, rho):
    """returns (xmap, which, inc, which): which = 0 for x_q, 1 for x_{q+1}; xmap may be a constant"""
    P = paper[b]; X = lambda f: f
    if b == 6:
        xm = {0: (x/6, 0), 1: (P['phi1'], 0), 2: (P['phi2'], 0), 3: (sp.Rational(1, 6), 0), 4: (P['phi2'], 1), 5: (P['phi1'], 1)}[rho]
        ic = {0: (P['gA'], 0), 1: (P['gA'], 0), 2: (P['gB'], 0), 3: (P['gC'], 0), 4: (P['gC'], 1), 5: (P['gB'], 1)}[rho]
    else:
        xm = {0: (x/8, 0), 1: (P['phi1'], 0), 2: (P['phi2'], 0), 3: (P['phi3'], 0), 4: (sp.Integer(0), 0),
              5: (P['phi3'], 1), 6: (P['phi2'], 1), 7: (P['phi1'], 1)}[rho]
        ic = {0: (P['gA'], 0), 1: (P['gA'], 0), 2: (P['gB'], 0), 3: (P['gC'], 0), 4: (sp.Integer(0), 0),
              5: (sp.Integer(0), 0), 6: (P['gC'], 1), 7: (P['gB'], 1)}[rho]
    return xm, ic

# ---- recursions_dens.log polynomials (transcribed by hand) ----
logpolys = {
 6: {0: (6*t0*(-d0+2*t0)*(d0**2-d0*t0+t0**2)*(d0**2+3*d0*t0+3*t0**2), -(-d0+2*t0)*(d0**2-d0*t0+t0**2)*(d0**2+3*d0*t0+3*t0**2)),
     1: (-Om*(-d0**4-9*d0**2*t0**2+2*d0*t0**3+9*t0**4), -(-d0+2*t0)*(d0**2-d0*t0+t0**2)*(d0**2+3*d0*t0+3*t0**2)),
     2: (-Om**2*(d0**2+4*d0*t0+10*t0**2), t0*(3*d0**2+t0**2)*Om),
     3: (-6*Om**3, (-d0+4*t0)*Om**2),
     4: (Om**2*(d1**2+4*d1*t1+10*t1**2), (-d1+4*t1)*Om**2),
     5: (-Om*(-d1**4-9*d1**2*t1**2+2*d1*t1**3+9*t1**4), -t1*(3*d1**2+t1**2)*Om)},
 8: {0: (-8*t0*(-d0+2*t0)*(d0**2+2*d0*t0+2*t0**2)*(d0**4+2*d0**2*t0**2-4*d0*t0**3+2*t0**4),
         (-d0+2*t0)*(d0**2+2*d0*t0+2*t0**2)*(d0**4+2*d0**2*t0**2-4*d0*t0**3+2*t0**4)),
     1: (Om*(-d0**6-16*d0**3*t0**3+2*d0**2*t0**4-8*d0*t0**5+20*t0**6),
         (-d0+2*t0)*(d0**2+2*d0*t0+2*t0**2)*(d0**4+2*d0**2*t0**2-4*d0*t0**3+2*t0**4)),
     2: (t0*Om**2*(4*d0**3+5*d0**2*t0-8*d0*t0**2+21*t0**3), -t0*(d0+t0)*Om*(d0**3+3*d0**2*t0-3*d0*t0**2+t0**3)),
     3: (t0*(-4*d0+15*t0)*Om**3, -6*t0**2*(-d0+t0)*Om**2),
     4: (-Om**4, t0*Om**3),
     5: (-t1*(-4*d1+15*t1)*Om**3, t1*Om**3),
     6: (t1*Om**2*(4*d1**3+5*d1**2*t1-8*d1*t1**2+21*t1**3), 6*t1**2*(-d1+t1)*Om**2),
     7: (-Om*(-d1**6-16*d1**3*t1**3+2*d1**2*t1**4-8*d1*t1**5+20*t1**6), -t1*(d1+t1)*Om*(d1**3+3*d1**2*t1-3*d1*t1**2+t1**3))},
}

def homog(f, which, deg):
    """f(x) rational in x; returns f(d/t) * t^deg for (d,t)=(d0,t0) or (d1,t1)"""
    d, t = (d0, t0) if which == 0 else (d1, t1)
    return sp.cancel(f.subs(x, d/t) * t**deg)

def full_polys(b):
    res = {}
    for rho in range(b):
        tau, C = logpolys[b][rho]
        xm, ic = paper_rule(b, rho)
        # x_new = delta/tau  => A = x_new(d/t)*tau, needs to be polynomial
        d, t = (d0, t0) if xm[1] == 0 else (d1, t1)
        A = sp.factor(sp.cancel(xm[0].subs(x, d/t) * tau))
        E = sp.factor(sp.cancel(-ic[0].subs(x, ((d0/t0) if ic[1] == 0 else (d1/t1))) * C))
        assert sp.fraction(sp.together(A))[1].free_symbols == set(), (b, rho, A)
        assert sp.fraction(sp.together(E))[1].free_symbols == set(), (b, rho, E)
        res[rho] = [sp.lambdify((d0, t0, d1, t1), sp.expand(e), 'math') for e in (A, tau, C, E)] + [(A, tau, C, E)]
    return res

def main(b, N):
    act = run(b, N)
    polys = full_polys(b)
    # (2) identity check mod p, with signs
    bad = 0; signs = {}
    for p in (P1, P2):
        dl, tl, hl, sl = act[p]
        for n in range(2, N + 1):
            q, rho = divmod(n, b)
            if q + 1 > N: continue
            Pi = (dl[q], tl[q], dl[q+1], tl[q+1])
            fA, fB, fC, fE = polys[rho][:4]
            A, B, C, E = (int(f(*Pi)) % p for f in (fA, fB, fC, fE))
            n0 = -(-n // b)
            # find eps with delta = eps*A, tau = eps*B
            okD = [e for e in (1, -1) if (dl[n] - e*A) % p == 0 and (tl[n] - e*B) % p == 0]
            okH = [e for e in (1, -1) if (hl[n] - e*(C*hl[n0] - E*sl[n0])) % p == 0 and (sl[n] - e*C*sl[n0]) % p == 0]
            if not okD or not okH:
                bad += 1; print('MISMATCH b=%d n=%d rho=%d okD=%s okH=%s' % (b, n, rho, okD, okH))
            signs.setdefault(q, set()).add((tuple(okD), tuple(okH)))
    print('b=%d: identity check (log polys, A from x_new, E from increment) vs actual determinants, n<=%d, 2 primes: mismatches=%d' % (b, N, bad))
    # (1) paper maps: exact x_q, compare to delta/tau mod p
    xs = {0: None, 1: F(0)}   # None = infinity
    def ev(f, val):
        if val is None:
            if not f.free_symbols: return F(sp.Rational(f))
            L = sp.limit(f, x, sp.oo)
            return None if L in (sp.oo, -sp.oo) else F(sp.Rational(L))
        if not f.free_symbols: return F(sp.Rational(f))
        num, den = sp.fraction(sp.together(f))
        dv = den.subs(x, sp.Rational(val.numerator, val.denominator))
        if dv == 0: return 'pole'
        return F(sp.Rational(f.subs(x, sp.Rational(val.numerator, val.denominator))))
    lam = {}
    for k in range(2, N + 1):
        q, rho = divmod(k, b)
        (f, wh), _ = paper_rule(b, rho)
        src = q if wh == 0 else q + 1
        if src >= k or xs.get(src, 'unk') in ('unk', 'pole'):
            xs[k] = 'unk'; continue
        xs[k] = ev(f, xs[src])
    cmp_ok = cmp_bad = 0; badlist = []
    for k in range(1, N + 1):
        v = xs[k]
        if v in ('unk', 'pole'): continue
        for p in (P1, P2):
            dl, tl = act[p][0], act[p][1]
            if v is None: good = tl[k] % p == 0 and dl[k] % p != 0
            else: good = tl[k] % p != 0 and (dl[k] * v.denominator - tl[k] * v.numerator) % p == 0
            if good: cmp_ok += 1
            else: cmp_bad += 1; badlist.append(k)
    print('b=%d: paper x-maps applied naively (x_0=inf, x_1=0) vs actual delta/tau, k<=%d: agree %d, disagree %d at k=%s' % (b, N, cmp_ok, cmp_bad, sorted(set(badlist))[:40]))
    # tau==0 list (actual)
    dl, tl = act[P1][0], act[P1][1]
    print('b=%d: k<=%d with tau_k = 0 (mod p1):' % (b, N), [k for k in range(1, N + 1) if tl[k] == 0])
    print('b=%d: k<=%d with delta_k = 0 (mod p1):' % (b, N), [k for k in range(1, N + 1) if dl[k] == 0][:60])
    # (3) theta via the paper increments along m with leading digit >= l, compared with actual detH/S
    l = {6: 2, 8: 4}[b]
    def lead(m):
        while m >= b: m //= b
        return m
    th = {1: F(0)}; thbad = 0; thcnt = 0
    for n in range(2, N + 1):
        if lead(n - 1) < l: continue
        q, rho = divmod(n, b); n0 = -(-n // b)
        if n0 not in th: continue
        _, (g, wh) = paper_rule(b, rho)
        src = q if wh == 0 else q + 1
        val = xs[src]
        th[n] = th[n0] + ev(g, val)
        for p in (P1, P2):
            hl, sl = act[p][2], act[p][3]
            thcnt += 1
            if sl[n] % p == 0 or (hl[n] * th[n].denominator - sl[n] * th[n].numerator) % p != 0: thbad += 1; print('theta mismatch', n)
    print('b=%d: theta_n by paper increments vs actual detH_n/S_n for n<=%d with leading digit of n-1 >= %d: %d comparisons, %d bad' % (b, N, l, thcnt, thbad))
    print('b=%d: singular n-1 (leading>=l, n<=%d, actual):' % (b, N), [n - 1 for n in range(2, N + 1) if lead(n - 1) >= l and act[P1][2][n] == 0 and act[P2][2][n] == 0])
    print('b=%d: S_n==0 for n<=%d (actual):' % (b, N), [n for n in range(1, N + 1) if act[P1][3][n] == 0][:50])
    return act, xs

if __name__ == '__main__':
    b, N = int(sys.argv[1]), int(sys.argv[2])
    main(b, N)
