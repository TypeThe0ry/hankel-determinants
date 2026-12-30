"""Redo the 'direct computation' of the rho'=2 and rho'=0 closed forms in Theorem ten."""
from sympy import *

x, th1, rr, Dl, be, Wh, s, sp, de, d, Du, Tu, k0, tau, taup = symbols(
    'x th1 rr Dl be Wh s sp de d Du Tu k0 tau taup')
c = 2
# hat level, index u.  Dl = sp - s (tools(iii) for W^(1));  g^2 = de*Dl;  g*hgam = Wh*de*Tu
hTu, hTu1 = Tu, c*de*rr*Tu
hhu1, hhu = th1*hTu1, (th1+be)*hTu
D1u, D1u1 = Du, de*Du
S1u, S1u1 = s*Du, sp*de*Du
G1hg = Du*Wh*de*Tu            # G1_u * hat gamma_u = g*Du*hgam
hPhi = D1u*hTu1 + c*D1u1*hTu
def hP2(X):
    return (D1u*hhu1 + c*D1u1*hhu + ((X+1)*D1u - 2*S1u)*hTu1
            + c*((X+1)*D1u1 - 2*S1u1)*hTu - 4*G1hg)
# check the identity used in H4(c) for mu=2 (needs Dl = sp - s)
ident = x + 1 - 2*s + th1 + (be - 2*Dl - 2*Wh)/(rr+1)
print("Phatpos mu=2 identity:", simplify((hP2(x)/hPhi - ident).subs(sp, s+Dl)))

# H^(4) level (Lemma H4 (a),(b),(d)); k0 = (-1)^u c^{2u}
T30 = k0*D1u**2*hTu
T31 = k0*D1u*hPhi
T32 = -c*k0*D1u1*hPhi
T33 = -c**2*k0*D1u1**2*hTu1
th30 = th1 + be + 2 - Rational(3, 2)*s
th31 = hP2(1 + s/2)/hPhi
th32 = hP2(1 + sp/2)/hPhi
th33 = th1 + 2 - Rational(3, 2)*sp
# exact relations of H4(a)
print("rel1", simplify(D1u*hTu*T31 - hPhi*T30), " rel2", simplify(D1u*T32 + c*D1u1*T31),
      " rel3", simplify(c*D1u1*hTu1*T32 - hPhi*T33))

def P4(X, D3q, S3q, D3q1, S3q1, h4q, h4q1, T4q, T4q1, G3g4):
    return (D3q*h4q1 + c*D3q1*h4q + ((X+1)*D3q - 2*S3q)*T4q1
            + c*((X+1)*D3q1 - 2*S3q1)*T4q - 4*G3g4)

# ---- rho' = 2, q = 3u+2 (W3last(b)); nu^2 = Dl/de;  G3_q*gamma4_q = -d*T33*(Wh/(c*Dl*rr) - 1)
K = 1 + 3*sp
D3q, S3q = d, d
D3q1 = -d*K*de/Dl
S3q1 = D3q1*3*sp/K
G3g4 = -d*T33*(Wh/(c*Dl*rr) - 1)
P = P4(x, D3q, S3q, D3q1, S3q1, th32*T32, th33*T33, T32, T33, G3g4)
Phi = D3q*T33 + c*D3q1*T32
claimPhi = -d*T33*(K*(rr+1) - Dl*rr)/(rr*Dl)
claim = x + th1 + (3*(rr+1)*(1-sp)*(2+3*sp) + 5*Dl*rr*(2+3*sp) + 2*K*be - 4*(2+3*sp)*Wh) / (2*(K*(rr+1) - Dl*rr))
print("rho'=2 Phi formula:", simplify((Phi - claimPhi).subs(sp, s+Dl)))
r2 = simplify((P/Phi - claim).subs(sp, s+Dl))
print("rho'=2 P/Phi formula:", r2)
# rho'=2 with u=3p+2 values (from Prop q532): s = tau/(1+tau)
a = taup - tau
vals = {rr: -(1+tau)/(1+taup), be: -a/2, Wh: -a/(1+taup), sp: taup/(1+taup), s: tau/(1+tau)}
vals_Dl = a/((1+tau)*(1+taup))
print("  check Dl = sp - s for these values:", simplify(vals_Dl - (vals[sp]-vals[s])))
expr = claim.subs(Dl, vals_Dl).subs(vals)
target = x + th1 + (3 + 12*taup + 11*taup**2 - 4*taup**3)/(4*(1+taup)*(1+2*taup))
print("  u=3p+2 closed form:", simplify(expr - target))
print("  denominator K(r+1)-Dl r =", factor((K*(rr+1) - Dl*rr).subs(Dl, vals_Dl).subs(vals)))

# ---- rho' = 0, q = 3u (W3last(a)); g^2/K0 = de*Dl/K0 ; G3_q*gamma4_q = d*T30*(Wh*de + c*de*Dl)/K0
K0 = 1 + 3*s
D3q, S3q = d, d*3*s/K0
D3q1 = d*de*Dl/K0
S3q1 = D3q1
G3g4 = d*T30*(Wh*de + c*de*Dl)/K0
P = P4(x, D3q, S3q, D3q1, S3q1, th30*T30, th31*T31, T30, T31, G3g4)
Phi = D3q*T31 + c*D3q1*T30
claimPhi = c*d*T30*de*(Dl + K0*(rr+1))/K0
claim0 = x + (th1+be) - ((15*s+10)*Dl + (12*s+8)*Wh + 2*K0*be*rr + 3*(rr+1)*(3*s+2)*(s-1)) / (2*(Dl + K0*(rr+1)))
print("rho'=0 Phi formula:", simplify((Phi - claimPhi).subs(sp, s+Dl)))
print("rho'=0 P/Phi formula:", simplify((P/Phi - claim0).subs(sp, s+Dl)))
expr0 = claim0.subs(Dl, vals_Dl).subs(vals)
th31v = (th31.subs(x, 0)).subs(sp, s+Dl)   # hat P^2(1+s/2)/hatPhi
th31v = simplify(th31v.subs(Dl, vals_Dl).subs(vals))
target0 = x + th31v - (3 + 6*tau - tau**2)/(4*(1+tau)*(1+2*tau))
print("  u=3p+2 rho'=0 closed form:", simplify(expr0 - target0))
print("  theta4_{3u+1} at u=3p+2 in terms of th1:", simplify(th31v))
print("  denominator Dl+K0(r+1) =", factor((Dl + K0*(rr+1)).subs(Dl, vals_Dl).subs(vals)))
t = symbols('t')
print("  3/4 - frac =", factor(Rational(3,4) - (3+6*t-t**2)/(4*(1+t)*(1+2*t))))
print("  poly 3+12t+11t^2-4t^3 real roots:", [N(r_) for r_ in real_roots(3+12*t+11*t**2-4*t**3)])
