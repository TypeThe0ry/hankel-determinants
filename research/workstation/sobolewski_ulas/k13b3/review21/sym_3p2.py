import sympy as sp
t, tau, a, th, mu = sp.symbols('t tau a theta mu')
taup = tau + a
s = tau/(1+tau); spr = taup/(1+taup)
rh = -(1+tau)/(1+taup); Dh = a/((1+tau)*(1+taup)); bh = -a/2; Wh = -a/(1+taup)
M = 1 + s + 2*t; Mp = 1 + spr + 2*t
den = sp.simplify(M*rh + Mp)
print('den =', sp.factor(den), ' claim 2a(1+t)/(1+tau\') diff:', sp.simplify(den - 2*a*(1+t)/(1+taup)))
for m, claim in ((2, (6*t**2-2*t*tau-2*tau+3)/(4*(1+t))), (1, (3*t**2-t*tau-t-tau-2)/(2*(1+t)))):
    expr = 2*m - 3 - sp.Rational(m*m, 2)*(1-1/M) + sp.Rational(3, 2)*t - (M*rh*bh + sp.Rational(m*m, 2)/M*Dh + m*Wh)/(M*rh + Mp)
    print('mu', m, 'formula - claim =', sp.simplify(expr - claim), '; simplified =', sp.factor(sp.simplify(expr)))
# bounds over 0<=tau<=3, 0<=t<=1
import itertools
f2 = (6*t**2-2*t*tau-2*tau+3)/(4*(1+t)); f1 = (3*t**2-t*tau-t-tau-2)/(2*(1+t))
mn2 = min(float(f2.subs({t: i/200, tau: j/100})) for i in range(201) for j in range(301))
mn1 = min(float(f1.subs({t: i/200, tau: j/100})) for i in range(201) for j in range(301))
print('grid min f2 =', mn2, '(claim > -1); grid min f1 =', mn1, '(claim >= -5/2)')
print('at t=1 (actual value of t at u=3p+2): f2 =', sp.simplify(f2.subs(t, 1)), ', f1 =', sp.simplify(f1.subs(t, 1)))
