"""Reduction formula for det H^(10), the case split and the closed forms, numerically."""
import sys
from base import *
from flint import fmpq

Q = int(sys.argv[1]) if len(sys.argv) > 1 else 50
c = 2
D1, S1, G1 = W1.h, W1.T, W1.gam
hh, hT, hg = H2.h, H2.T, H2.gam
h4, T4, g4 = H4.h, H4.T, H4.gam
D3, S3, G3 = W3.h, W3.T, W3.gam
h10 = H10.h
h1, T1 = H1.h, H1.T
D0, S0 = W0.h, W0.T

def sig(F, n): return fmpq(F.T(n), F.h(n))
def P4(q, X):
    return (D3(q)*h4(q+1) + c*D3(q+1)*h4(q) + ((X+1)*D3(q) - 2*S3(q))*T4(q+1)
            + c*((X+1)*D3(q+1) - 2*S3(q+1))*T4(q) - 4*G3(q)*g4(q))
def Phi4(q): return D3(q)*T4(q+1) + c*D3(q+1)*T4(q)
def ispow2(r):
    r = abs(r)
    if r.q != 1 and r.p != 1: return False
    v = r.p if r.q == 1 else r.q
    return v > 0 and (v & (v-1)) == 0

bad = []
def chk(cond, msg):
    if not cond: bad.append(msg); print("FAIL", msg)

def anyD(lo, hi): return any(inD(m) for m in range(lo, hi+1))

# 1. reduction formulas (up to sign and powers of 2) where the factor D3 is nonzero
for q in range(1, Q+1):
    n = 3*q
    if D3(q) != 0:
        val = D3(q)**2 * (h4(q) + (2 - fmpq(3, 2)*sig(W3, q))*T4(q))
        if val != 0: chk(ispow2(fmpq(h10(n)) / val), f"red 3q q={q}")
        else: chk(h10(n) == 0, f"red 3q zero q={q}")
        x = 1 + sig(W3, q)/2
        val = D3(q)*(P4(q, 0) + x*Phi4(q))
        if val != 0: chk(ispow2(fmpq(h10(n+1)) / val), f"red 3q+1 q={q}")
        else: chk(h10(n+1) == 0, f"red 3q+1 zero q={q}")
    if D3(q+1) != 0:
        x = 1 + sig(W3, q+1)/2
        val = D3(q+1)*(P4(q, 0) + x*Phi4(q))
        if val != 0: chk(ispow2(fmpq(h10(n+2)) / val), f"red 3q+2 q={q}")
        else: chk(h10(n+2) == 0, f"red 3q+2 zero q={q}")
    # P4(x) = P4(0) + x Phi4 (linearity) trivially by definition
print("reduction checked up to q =", Q, " failures so far:", len(bad))

# 2. needed q and case lists
for n in range(1, 3*Q+3):
    if not anyD(n-2, n+10): continue
    q, rho = divmod(n, 3)
    if rho == 0:
        chk(anyD(q-1, q+3), f"window 3q n={n}")
        if T4(q) == 0: chk(anyD(q-2, q+4), f"fourthm n={n}")
        continue
    if rho == 1: chk(anyD(q-1, q+3) and D3(q) != 0, f"D3 nonzero n={n}")
    if rho == 2: chk(anyD(q, q+4) and D3(q+1) != 0, f"D3 nonzero n={n}")
    u, rp = divmod(q, 3)
    gen = inD(u) or inD(u+1)
    deg1 = (rho == 1 and rp == 0 and inD(u-1) and not gen)
    deg2 = (rho == 2 and rp == 2 and inD(u+2) and not gen and not inD(u-1))
    chk(gen or deg1 or deg2, f"case list n={n} q={q} u={u}")
print("case lists checked, failures so far:", len(bad))

# 3. closed forms with the hat quantities, and the sign facts used
def hat(u):
    de = fmpq(D1(u+1), D1(u)); gh = fmpq(G1(u), D1(u))
    r = fmpq(hT(u+1), c*de*hT(u))
    Dl = gh**2/de
    om = gh*hg(u)*hT(u)
    be = fmpq(hh(u), hT(u)) - fmpq(hh(u+1), hT(u+1))
    Wh = om/(de*hT(u)**2)
    return de, gh, r, Dl, be, Wh
def sigma(n): return sig(W0, n)
def theta(n): return fmpq(h1(n), T1(n))

U = (Q-2)//3
for u in range(2, U+1):
    if not (inD(u) or inD(u+1)): continue
    de, gh, r, Dl, be, Wh = hat(u)
    s = sig(W1, u); sp = sig(W1, u+1)
    chk(Dl == sp - s, f"Dl u={u}")
    th1 = fmpq(hh(u+1), hT(u+1))
    p, ru = divmod(u, 3)
    # rho'=2, q=3u+2
    q = 3*u+2
    K = 1 + 3*sp
    den = K*(r+1) - Dl*r
    chk((Phi4(q) != 0) == (den != 0), f"r2 Phi u={u}")
    v = fmpq(P4(q, 0), Phi4(q))
    claim = th1 + (3*(r+1)*(1-sp)*(2+3*sp) + 5*Dl*r*(2+3*sp) + 2*K*be - 4*(2+3*sp)*Wh)/(2*den)
    chk(v == claim, f"r2 formula u={u}")
    # rho'=0, q=3u
    q = 3*u
    K0 = 1 + 3*s
    den0 = Dl + K0*(r+1)
    chk(den0 != 0 and Phi4(q) != 0, f"r0 Phi u={u}")
    v0 = fmpq(P4(q, 0), Phi4(q))
    claim0 = th1 + be - ((15*s+10)*Dl + (12*s+8)*Wh + 2*K0*be*r + 3*(r+1)*(3*s+2)*(s-1))/(2*den0)
    chk(v0 == claim0, f"r0 formula u={u}")
    # rho'=1
    q = 3*u+1
    chk(Phi4(q) == 0 and P4(q, 0) == D3(q)*T4(q+1)*(sp-s)/2, f"r1 u={u}")
    # sign facts
    if ru == 0 and inD(p):
        chk(r < fmpq(-9, 2) and be < 0 and Wh > 0 and Dl == 1/(1+2*sigma(p)+sig(W1, p)) and Dl < fmpq(3, 7)
            and sp == 1 and den < 0 and den0 < 0, f"signs u=3p u={u}")
    elif ru == 1 and inD(p):
        tp = 2*sigma(p+1) + sig(W1, p)
        lo = fmpq(-1, 3) if p % 3 else fmpq(-2, 3)
        chk(lo <= r < 0 and be > 0 and Wh < 0 and Dl == -1/(1+tp) and sp == tp/(1+tp) and s == 1
            and den > 0 and den0 > 0 and (p % 3 or tp >= 2), f"signs u=3p+1 u={u}")
    elif ru == 2:
        tau = 2*sigma(p+1) + sig(W1, p); tp = 2*sigma(p+1) + sig(W1, p+1); a = tp - tau
        chk(r == -(1+tau)/(1+tp) and Dl == a/((1+tau)*(1+tp)) and be == -a/2 and Wh == -a/(1+tp)
            and sp == tp/(1+tp) and s == tau/(1+tau), f"q532 values u={u}")
        chk(claim == th1 + (3+12*tp+11*tp**2-4*tp**3)/(4*(1+tp)*(1+2*tp)), f"r2 u=3p+2 u={u}")
        th31 = fmpq(h4(3*u+1), T4(3*u+1))
        chk(th31 == theta(p+1) + 1 + s/2 + fmpq(3, 2) - fmpq(3, 2)*sigma(p+1), f"th31 u={u}")
        chk(claim0 == th31 - (3+6*tau-tau**2)/(4*(1+tau)*(1+2*tau)), f"r0 u=3p+2 u={u}")
    else:
        chk(False, f"unclassified u={u}")
    # final positivity, at the actual x values
    for qq, xx in ((3*u, 1+sig(W3, 3*u)/2), (3*u+2, 1+sig(W3, 3*u+2)/2)):
        if D3(qq): chk(P4(qq, 0) + xx*Phi4(qq) != 0, f"P4 nonzero q={qq}")
print("closed forms checked for 2<=u<=", U, " failures:", len(bad))
