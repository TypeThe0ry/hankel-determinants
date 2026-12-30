import sympy as sp
P,D,lam,a,k=sp.symbols('P D lam a kappa')
psi=k*P-lam; psip=k*P
chi=k**2*P-2*k*lam+lam**2/D; iota=k**2*P-k*lam; chip=k**2*P
mM=sp.simplify(chi*chip-iota**2)
d2=-a-psi; d3=a-psip
mN=mM-(d2**2*chip-2*d2*d3*iota+d3**2*chi)/P
print('mM=',sp.factor(mM))
print('mN=',sp.factor(sp.simplify(mN)))
print(sp.collect(sp.expand(sp.simplify(mN*P*D)),[a]))
