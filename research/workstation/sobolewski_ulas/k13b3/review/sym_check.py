# Symbolic re-derivation of the P^(5,mu)/Phi^(5) formulas (rho'=0,1,2), the
# u=3p+2 specialisations f_1, f_2, and the polynomial identities/inequalities.
from sympy import symbols, simplify, together, factor, expand, Rational as R, cancel, Poly, nsolve, S
import itertools

x, mu, th, Th, s, sp, t, tp, Lp, hr, hD, hb, hW, tau, taup = symbols(
    "x mu theta Theta s sp t tp Lp hr hD hb hW tau taup")

def gen(s4, th5q1, beta, Dl, r_, W_):
    return x + 2*mu - 3 - mu**2/2*s4 + th5q1 + (beta - mu**2/2*Dl - mu*W_)/(r_ + 1)

ok = True
def eq(a, b, name):
    global ok
    d = cancel(together(a - b))
    print(name, "OK" if d == 0 else "MISMATCH: %s" % factor(d))
    ok &= (d == 0)

# rho'=2 (Th = hat theta_{u+1})
L1 = 1 + 2*sp + tp; Lp2 = 1 + 2*sp + t
v2 = gen(1 - 1/Lp2, Th + 1 + (tp - sp)/2, -(tp - t)/2, (tp - t)/(Lp2*L1), -Lp2/L1, -(tp - t)/L1)
eq(v2, x + 3*mu - R(5, 2) - mu**2/2 + Th - R(3, 2)*sp, "rho'=2 formula")
eq(-Lp2/L1 + 1, (tp - t)/L1, "rho'=2 r'+1")

# rho'=1 (Th = hat theta_{u+1}, Lp free)
v1 = gen(1, Th + 1 + (t - sp)/2, -1/Lp,  # placeholder order fixed below
         0, 0, 0)
v1 = gen(1, Th + 1 + (t - sp)/2, (hb + hD*hr/2 - hW)/(hr + 1), -1/Lp,
         -hD*hr/(Lp*(hr + 1)), (hW - hD*hr)/(Lp*(hr + 1)))
rhs1 = (x + 2*mu - 2 - mu**2/2 + Th + (t - sp)/2
        + (Lp*hb + (Lp/2 + mu)*hD*hr - (Lp + mu)*hW + mu**2/2*(hr + 1)) / (Lp*(hr + 1) - hD*hr))
eq(v1, rhs1, "rho'=1 formula")

# rho'=0 (th = hat theta_u, hat theta_{u+1} = th - hb), L = 1+2s+t
L = 1 + 2*s + t
th5q1 = 1 + (t - s)/2 + (th - hb) + (hb - hD/2 - hW)/(hr + 1)
v0 = gen(1 - 1/L, th5q1, (hb*hr + hD/2 + hW)/(hr + 1), 1/L, L*(hr + 1)/hD, hW/hD + 1)
N2 = (-(3*s + 5)*hD - (4*s + 2*t + 6)*hW - 2*(2*s + t + 1)*hb*hr
      + (hr + 1)*(4 + t + t**2 - s - 2*s**2 + s*t))
N1 = (-(3*s + 4)*hD - (4*s + 2*t + 4)*hW - 2*(2*s + t + 1)*hb*hr
      + (hr + 1)*(t**2 + s*t - 3*s - 2*s**2))
eq(v0.subs(mu, 2), x + th + N2/(2*(hD + L*(hr + 1))), "rho'=0 mu=2")
eq(v0.subs(mu, 1), x + th + N1/(2*(hD + L*(hr + 1))), "rho'=0 mu=1")

# also check the inner values for rho'=1, rho'=0 from the hat relations
# (beta' etc. are consequences of Lemma H5; verified numerically elsewhere)

# u = 3p+2 specialisation (values of Prop q532): a = taup - tau
a = taup - tau
sub = {hr: -(1 + tau)/(1 + taup), hD: a/((1 + tau)*(1 + taup)), hb: -a/2, hW: -a/(1 + taup)}
f2 = lambda T, tt: tt**2*(1+T)**2 - tt*T**3 + tt*T**2 + 4*tt*T + 2*tt - 3*T**3 + 4*T**2 + 10*T + 4
f1 = lambda T, tt: tt**2*(1+T)**2 - tt*T**3 + 2*tt*T + tt - 3*T**3 - 4*T**2 - 3*T - 1
den = lambda T, tt: 2*(1 + T)*(tt*(1 + T) + 3*T + 2)
# rho'=1: s' = taup/(1+taup), Lp = 1+2s'+t, vartheta = Th
spv = taup/(1 + taup)
for m, fm in ((1, f1), (2, f2)):
    e = rhs1.subs(mu, m).subs(sub).subs({sp: spv}).subs(Lp, 1 + 2*spv + t)
    eq(e, x + Th + fm(taup, t)/den(taup, t), "3p+2 rho'=1 mu=%d" % m)
# rho'=0: s = tau/(1+tau)
sv = tau/(1 + tau)
for m, Nm in ((1, N1), (2, N2)):
    e = (x + th + Nm/(2*(hD + L*(hr + 1)))).subs(sub).subs(s, sv)
    fm = f1 if m == 1 else f2
    eq(e, x + th + fm(tau, t)/den(tau, t), "3p+2 rho'=0 mu=%d" % m)
# denominators
eq((Lp*(hr + 1) - hD*hr).subs(sub), a*(Lp*(1 + taup) + 1)/(1 + taup)**2, "den rho'=1")
eq((hD + L*(hr + 1)).subs(sub).subs(s, sv), a*(1 + L.subs(s, sv)*(1 + tau))/((1 + tau)*(1 + taup)), "den rho'=0")

# polynomial identities
T_, t_ = symbols("T t_")
e2 = expand(f2(T_, t_) + 2*(1 + T_)*(t_*(1 + T_) + 3*T_ + 2))
e2c = expand(t_**2*(1 + T_)**2 + t_*(T_**2*(3 - T_) + 8*T_ + 4) + T_**2*(10 - 3*T_) + 20*T_ + 8)
eq(e2, e2c, "f2 identity")
e1 = expand(f1(T_, t_) + 4*(1 + T_)*(t_*(1 + T_) + 3*T_ + 2))
e1c = expand(t_**2*(1 + T_)**2 + t_*(T_**2*(4 - T_) + 10*T_ + 5) + T_**2*(8 - 3*T_) + 17*T_ + 7)
eq(e1, e1c, "f1 identity")
# numeric minimum on grid of [0,3]x[0,1]
import numpy as np
from sympy import lambdify
g2 = lambdify((T_, t_), e2c); g1 = lambdify((T_, t_), e1c)
TT, tt = np.meshgrid(np.linspace(0, 3, 601), np.linspace(0, 1, 201))
print("min f2+2den/2 on box:", g2(TT, tt).min(), " min f1+4den/2:", g1(TT, tt).min())
print("min tau^2(8-3tau)+17tau+7 on [0,3]:", min(T**2*(8 - 3*T) + 17*T + 7 for T in np.linspace(0, 3, 3001)))
# bounds used for u=3p, rho'=0, mu=1 and k=11 analogue
print("27/8 / (2*99/49) =", R(27, 8)/(2*R(99, 49)), float(R(27, 8)/(2*R(99, 49))))
print("ALL OK" if ok else "SOME MISMATCH")
