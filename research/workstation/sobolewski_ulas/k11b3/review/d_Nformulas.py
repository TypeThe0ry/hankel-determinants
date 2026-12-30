"""Check the displayed formulas for P^(4,mu)_q / Phi^(4)_q (k=11: mu=1; k=10: mu=2 as control),
q = 3u + rho', against direct exact computation."""
import sys, time
from fractions import Fraction as Fr
from common import *

UMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 62
t0 = time.time()
errs = []
log = []


def hatq(u):
    d1u, d1u1 = D(1, u), D(1, u+1)
    dl = Fr(d1u1, d1u)
    g = Fr(G(1, u), d1u)
    s, sp = sig(1, u), sig(1, u+1)
    Dl = sp - s
    Tu, Tu1 = T(2, u), T(2, u+1)
    r = Fr(Tu1) / (C * dl * Tu)
    beta = theta(2, u) - theta(2, u+1)
    om = g * gam(2, u) * Tu
    Wh = om / (dl * Tu * Tu)
    return dict(dl=dl, g=g, s=s, sp=sp, Dl=Dl, r=r, beta=beta, W=Wh,
                th=theta(2, u), th1=theta(2, u+1))


us = [u for u in range(0, UMAX + 1) if inD(u) or inD(u + 1)]
for u in us:
    H = hatq(u) if (D(1, u) and T(2, u)) else None
    for rho in (0, 1, 2):
        q = 3*u + rho
        x = Fr(7, 3)  # arbitrary x; formulas are linear in x with slope 1
        for mu in (1, 2):
            Pv = P_mu(3, 4, mu, q, x)
            Ph = Phi(3, 4, q)
            if rho == 1:
                # Phi = 0 and P = 1/2 D3_q T4_{q+1} (s'-s)
                pred = Fr(1, 2) * D(3, q) * T(4, q+1) * (sig(1, u+1) - sig(1, u))
                ok = (Ph == 0) and (Pv == pred if mu == 1 else pow2_ratio(Pv, pred) is not None)
                if not ok:
                    errs.append(('rho1', u, mu, Ph, Pv, pred))
                continue
            if H is None:
                log.append((u, rho, 'hat quantities undefined'))
                continue
            if Ph == 0:
                errs.append(('Phi=0', u, rho, mu))
                continue
            val = Pv / Ph
            s, sp, Dl, r, be, W = H['s'], H['sp'], H['Dl'], H['r'], H['beta'], H['W']
            if rho == 2:
                K = 1 + 3*sp
                den = 2*(K*(r+1) - Dl*r)
                if mu == 1:
                    N2 = (15*sp+7)*Dl*r - (12*sp+6)*W + (6*sp+2)*be + (r+1)*(2-9*sp*sp)
                    pred = x + H['th1'] + N2/den
                else:  # k=10 displayed formula
                    num = 3*(r+1)*(1-sp)*(2+3*sp) + 5*Dl*r*(2+3*sp) + 2*K*be - 4*(2+3*sp)*W
                    pred = x + H['th1'] + num/den
            else:
                K0 = 1 + 3*s
                den = 2*(Dl + K0*(r+1))
                if mu == 1:
                    N0 = (15*s+7)*Dl + (12*s+6)*W + (6*s+2)*be*r + (r+1)*(9*s*s-2)
                    pred = x + H['th'] - N0/den
                else:
                    num = (15*s+10)*Dl + (12*s+8)*W + 2*K0*be*r + 3*(r+1)*(3*s+2)*(s-1)
                    pred = x + H['th'] - num/den
            if val != pred:
                errs.append(('formula', u, rho, mu, float(val), float(pred)))
            # closed form for u = 3p+2
            if u % 3 == 2 and mu == 1:
                p = (u - 2)//3
                if rho == 2:
                    t = 2*sig(0, p+1) + sig(1, p+1); th = H['th1']
                else:
                    t = 2*sig(0, p+1) + sig(1, p); th = H['th']
                cf = x + th - t*t*(2*t-1)/(2*(1+t)*(1+2*t))
                if val != cf:
                    errs.append(('closed 3p+2', u, rho, float(val), float(cf)))
            log.append((u, rho, mu, float(val - x)))
print("u tested:", us)
print("errors:", errs)
for l in log:
    print(l)
print(f"time {time.time()-t0:.1f}s")
