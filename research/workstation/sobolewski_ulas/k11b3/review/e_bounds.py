"""Check the sign/bound claims of the k=11, orders 3q+1 argument, from directly computed
hat quantities (H^(2), W^(1) at u, u+1), for u in the three classes up to UMAX.
For each u and rho' in {0,2}: split N/(2 den) into its four term contributions,
check that the first three have the 'right' sign (>=0 contribution) and the last
is above the claimed bound; also check the auxiliary inequalities used in the text."""
import sys, time
from fractions import Fraction as Fr
from common import *

UMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 250
t0 = time.time()
errs, rows = [], []


def hatq(u):
    d1u, d1u1 = D(1, u), D(1, u+1)
    dl = Fr(d1u1, d1u)
    g = Fr(G(1, u), d1u)
    s, sp = sig(1, u), sig(1, u+1)
    Tu, Tu1 = T(2, u), T(2, u+1)
    r = Fr(Tu1) / (C * dl * Tu)
    beta = theta(2, u) - theta(2, u+1)
    Wh = g * gam(2, u) / (dl * Tu)
    return s, sp, sp - s, r, beta, Wh, theta(2, u), theta(2, u+1)


def need(cond, tag, u):
    if not cond:
        errs.append((tag, u))


Dlist = [m for m in range(UMAX) if inD(m)]
for u in range(2, UMAX + 1):
    p, a = divmod(u, 3)
    if a == 0 and inD(p) and p >= 1:
        cls = '3p'
    elif a == 1 and inD(p) and p >= 1:
        cls = '3p+1'
    elif a == 2 and (inD(p) or inD(p+1)):
        cls = '3p+2'
    else:
        continue
    s, sp, Dl, r, be, W, th, th1 = hatq(u)
    K, K0 = 1 + 3*sp, 1 + 3*s
    den2 = 2*(K*(r+1) - Dl*r)
    den0 = 2*(Dl + K0*(r+1))
    t2 = [(15*sp+7)*Dl*r/den2, -(12*sp+6)*W/den2, (6*sp+2)*be/den2, (r+1)*(2-9*sp*sp)/den2]
    t0_ = [-(15*s+7)*Dl/den0, -(12*s+6)*W/den0, -(6*s+2)*be*r/den0, -(r+1)*(9*s*s-2)/den0]
    rows.append((u, cls, float(sum(t2)), float(t2[3]), float(sum(t0_)), float(t0_[3])))
    if cls in ('3p', '3p+1'):
        need(all(x >= 0 for x in t2[:3]), 'rho2 other terms sign', u)
        need(all(x >= 0 for x in t0_[:3]), 'rho0 other terms sign', u)
    if cls == '3p':
        need(sp == 1 and K == 4, '3p: s\'=1', u)
        need(s == 1 - Dl and Fr(4, 7) < s <= Fr(3, 4), '3p: s range', u)
        need(r < Fr(-9, 2) and 0 < Dl < Fr(3, 7), '3p: r,Dl', u)
        need(1 < r/(r+1) < Fr(9, 7), '3p: r/(r+1)', u)
        need(abs(Dl/(r+1)) < Fr(6, 49), '3p: Dl/|r+1|', u)
        need(t2[3] > Fr(-21, 20), '3p rho2 bound -21/20', u)
        need(t0_[3] > Fr(-1, 2), '3p rho0 bound -1/2', u)
        need(be < 0 and W > 0, '3p: beta<0, W>0', u)
    if cls == '3p+1':
        tau1 = 2*sig(0, p+1) + sig(1, p)
        need(s == 1 and K0 == 4, '3p+1: s=1', u)
        need(Dl == -1/(1+tau1) and sp == tau1/(1+tau1), '3p+1: Dl, s\'', u)
        need(r + 1 > 0, '3p+1: r+1>0', u)
        need(r >= (Fr(-2, 3) if p % 3 == 0 else Fr(-1, 3)), '3p+1: r lower bound', u)
        need(abs(Dl)/(r+1) <= 1, '3p+1: |Dl|/(r+1)<=1', u)
        need(t0_[3] >= Fr(-7, 6), '3p+1 rho0 bound -7/6', u)
        need(K*(r+1) - Dl*r >= (r+1)*(4*tau1-1)/(1+tau1), '3p+1: den lower bound', u)
        need(Fr(4, 3) < tau1 <= 3, '3p+1: tau\' range', u)
        need(t2[3] > Fr(-3, 5), '3p+1 rho2 bound -3/5', u)
        need(be > 0 and W < 0, '3p+1: beta>0, W<0', u)
    if cls == '3p+2':
        for t, tot, thx in ((2*sig(0, p+1) + sig(1, p+1), sum(t2), th1),
                            (2*sig(0, p+1) + sig(1, p), -sum([-x for x in t0_]) , th)):
            pass
        tp = 2*sig(0, p+1) + sig(1, p+1)
        tt = 2*sig(0, p+1) + sig(1, p)
        f = lambda t: t*t*(2*t-1)/(2*(1+t)*(1+2*t))
        need(sum(t2) == -f(tp), '3p+2 rho2 closed form', u)
        need(sum(t0_) == -f(tt), '3p+2 rho0 closed form', u)
        need(f(tp) <= Fr(45, 56) and f(tt) <= Fr(45, 56), '3p+2 bound 45/56', u)
    need(sum(t2) > Fr(-7, 6) and sum(t0_) > Fr(-7, 6), 'overall > -7/6', u)
    need(th > 0 and th1 > 0, 'theta hat > 0', u)
    need(den2 != 0 and den0 != 0, 'den nonzero', u)

print(f"u<= {UMAX}; errors: {errs}")
print("u, class, N2-part, its last term, (-N0)-part, its last term")
for r_ in rows:
    print(r_)
print("min N2 part", min(r_[2] for r_ in rows), "min -N0 part", min(r_[4] for r_ in rows))
print(f"time {time.time()-t0:.1f}s")
