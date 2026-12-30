import sys, time
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/k13b3/review21')
from base import *

UMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
c = C
bad = []
def chk(name, cond, info=''):
    if not cond:
        bad.append((name, info)); print('FAIL', name, info, flush=True)

t0 = time.time()
for u in range(UMAX + 1):
    D2u, D2u1, G2u = D(2, u), D(2, u + 1), G(2, u)
    sg = (-1) ** u * c ** (2 * u)
    # H6(a)
    chk('H6a T3u', T(6, 3*u) == sg * D2u**2 * T(2, u), u)
    chk('H6a T3u+1', T(6, 3*u+1) == sg * D2u**2 * T(2, u+1), u)
    chk('H6a T3u+2', T(6, 3*u+2) == 0, u)
    for rho in (0, 1):
        n = 3*u + rho
        if T(6, n) != 0:
            th = theta(6, n)
            chk('H6a theta', th == theta(2, u+rho) + Fr(3, 2) * sig(2, u), (u, rho))
            chk('H6a theta>0', th > 0, (u, rho))
    # zero sets
    if u >= 1:
        chk('H6a zs3u', (T(6, 3*u) != 0) == (inD(u) or inD(u-1) or inD(u+1)), u)
    chk('H6a zs3u+1', (T(6, 3*u+1) != 0) == (inD(u) or inD(u+1) or inD(u+2)), u)
    # also full h formula of Lemma tri(a) with exact sign
    chk('tri h3u', h(6, 3*u) * c == sg * (c * D2u**2 * h(2, u) + 3 * D2u * S(2, u) * T(2, u)), u)
    chk('tri h3u+1', h(6, 3*u+1) * c == sg * (c * D2u**2 * h(2, u+1) + 3 * D2u * S(2, u) * T(2, u+1)), u)
    # H6(b)
    chk('H6b 1', D2u**2 * h(6, 3*u+2) == -G2u**2 * T(6, 3*u+1), u)
    chk('H6b 2', c**2 * D2u1**2 * h(6, 3*u+2) == G2u**2 * T(6, 3*u+3), u)
    # H6(c)
    chk('H6c 1', T(2, u+1) * gam(6, 3*u) == T(6, 3*u+1) * gam(2, u), u)
    chk('H6c 2', D2u * gam(6, 3*u+1) == -G2u * T(6, 3*u+1), u)
    chk('H6c 3', c * D2u1 * gam(6, 3*u+2) == G2u * T(6, 3*u+3), u)
    # intermediate claim in proof: G2u*gam6_{3u+1} = D2u*h6_{3u+2}
    chk('H6 proof G gam = D h', G2u * gam(6, 3*u+1) == D2u * h(6, 3*u+2), u)
    # jac identity for H6
    for n in (3*u, 3*u+1, 3*u+2):
        chk('jac6', gam(6, n)**2 == h(6, n) * T(6, n+1) - h(6, n+1) * T(6, n), n)
    print('u', u, 'ok' if not bad else 'bad', round(time.time()-t0, 1), flush=True)

# W6
for q in range(UMAX + 1):
    D2q, S2q, G2q, D2q1 = D(2, q), S(2, q), G(2, q), D(2, q + 1)
    sg = (-1) ** q
    chk('W6 D3q', D(6, 3*q) == sg * (D2q**3 + 3 * S2q * D2q**2), q)
    chk('W6 D3q up to sign', abs(D(6, 3*q)) == abs(D2q**3 + 3 * S2q * D2q**2), q)
    chk('W6 D3q+1=S', D(6, 3*q+1) == S(6, 3*q+1), q)
    chk('W6 D3q+1', abs(D(6, 3*q+1)) == abs(G2q**2 * D2q), q)
    chk('W6 D3q+1 sign', D(6, 3*q+1) == sg * G2q**2 * D2q, q)
    chk('W6 D3q+2=S', D(6, 3*q+2) == S(6, 3*q+2), q)
    chk('W6 D3q+2', abs(D(6, 3*q+2)) == abs(G2q**2 * D2q1), q)
    chk('W6 D3q+2 sign', D(6, 3*q+2) == sg * G2q**2 * D2q1, q)
    chk('W6 G3q', abs(G(6, 3*q)) == abs(G2q * D2q**2), q)
    chk('W6 G3q+1', G(6, 3*q+1) == 0, q)
    chk('W6 G3q+2', abs(G(6, 3*q+2)) == abs(G2q * D2q1**2), q)
    # sigma
    for r in range(3):
        n = 3*q + r
        if D(6, n) != 0:
            s = sig(6, n)
            chk('W6 0<=sig<=1', 0 <= s <= 1, n)
            if r == 0:
                chk('W6 sig3q', s == 1 - 1 / (1 + 3 * sig(2, q)), n)
            else:
                chk('W6 sig=1', s == 1, n)
        else:
            chk('W6 D=0 => S=0', S(6, n) == 0, n)
        chk('W6 zero set', (D(6, n) != 0) == any(inD(m) for m in range(n-1, n+7)), n)
    # W5 formulas used (sigma^{(5)})
    for r in range(3):
        n = 3*q + r
        if D(5, n) != 0:
            s5 = sig(5, n)
            if r == 0:
                M = 1 + sig(1, q) + 2*sig(2, q)
                chk('W5 sig3q', s5 == 1 - 1/M, n)
            elif r == 1:
                Mp = 1 + sig(1, q+1) + 2*sig(2, q)
                chk('W5 sig3q+1', s5 == 1 - 1/Mp, n)
            else:
                chk('W5 sig3q+2', s5 == 1, n)
    print('q', q, 'ok' if not bad else 'bad', round(time.time()-t0, 1), flush=True)

print('TOTAL FAILS', len(bad))
for b in bad[:50]: print(b)
