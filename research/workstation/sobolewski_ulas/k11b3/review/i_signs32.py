"""Signs of the four terms of N2 and N0 (mu=1) for u = 3p+2 (to test the wording 'only the last term')."""
from fractions import Fraction as Fr
from common import *
for u in [2, 5, 8, 17, 20, 23, 26, 53, 56]:
    d1u, d1u1 = D(1, u), D(1, u+1); dl = Fr(d1u1, d1u); g = Fr(G(1, u), d1u)
    s, sp = sig(1, u), sig(1, u+1); Dl = sp - s
    r = Fr(T(2, u+1)) / (C*dl*T(2, u)); be = theta(2, u) - theta(2, u+1); W = g*gam(2, u)/(dl*T(2, u))
    K, K0 = 1+3*sp, 1+3*s; den2 = 2*(K*(r+1)-Dl*r); den0 = 2*(Dl+K0*(r+1))
    t2 = [(15*sp+7)*Dl*r/den2, -(12*sp+6)*W/den2, (6*sp+2)*be/den2, (r+1)*(2-9*sp*sp)/den2]
    t0 = [-(15*s+7)*Dl/den0, -(12*s+6)*W/den0, -(6*s+2)*be*r/den0, -(r+1)*(9*s*s-2)/den0]
    print(u, 'N2 terms', [round(float(x), 4) for x in t2], ' -N0 terms', [round(float(x), 4) for x in t0])
