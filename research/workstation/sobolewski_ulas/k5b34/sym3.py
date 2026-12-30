import sympy as sp
P,d,lam,k,g=sp.symbols('P d lam kappa gamma')
D=-d
chi=k**2*P-2*k*lam+lam**2/D; iota=k**2*P-k*lam+g; chip=k**2*P-g
m=sp.expand(sp.simplify((chi*chip-iota**2)*d))
print(sp.collect(m,[g]))
print(sp.factor(sp.expand(m.subs(P,0))))
